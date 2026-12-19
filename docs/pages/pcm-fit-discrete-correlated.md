<div class="nb-md-page-hook" aria-hidden="true"></div>

# Correlated evolution of two binary characters

Do two characters evolve independently, or does the state of one change the rate at which the other evolves? For example, a defence might be gained more often in one habitat than another. Counting present-day species with each combination does not answer this evolutionary question: close relatives share history, and a single ancestral change can leave many descendants with the same combination.

The model introduced by [Pagel (1994)](#references) represents the two characters as a joint, four-state continuous-time Markov chain (CTMC). We compare an **independent** model, in which each character has its own gain and loss rates, with a **dependent** model, in which those rates depend on the other character's current state. Both models account for the supplied phylogeny. Dependence describes an association between transition rates; it does not establish which character causes the other to change.

This page combines three methods:

- `simulate_discrete_correlated_trait` generates paired node states from a specified independent or dependent rate matrix.
- `fit_discrete_correlated_ctmc` estimates the four independent or eight dependent directional rates, with optional fixed constraints.
- `infer_ancestral_states_discrete_correlated_ctmc` calculates joint and per-character node probabilities, reusing a fit when available.

Our main example simulates dependent evolution, draws the observed tip characters, fits both candidates and interprets their rates and ancestral probabilities. Smaller examples show independent evolution, partial missingness and an irreversible constraint. Both characters are **observed** here. If the proposed second component is an unobserved rate regime, use a [hidden-rate model](pcm-fit-discrete-hidden.md) instead. For one observed character, begin with [ordinary discrete CTMC fitting](pcm-fit-discrete.md).

For a step-by-step introduction to generating these data, see [simulate correlated binary characters](pcm-simulate-discrete-correlated.md). That page explains the generating parameters and visualizes simulation truth before analysis.

Related tutorials: [investigate ancestral states](pcm-asr-discrete-correlated.md).


```python
import numpy as np
import pandas as pd
import toyplot
import toytree

```


```python
np.set_printoptions(precision=5, suppress=True)

```

## Specify what the four states mean

We will call the characters `defence` (absent or present) and `habitat` (open or closed). These names make the rate interpretation concrete; the numerical example is illustrative, not a biological estimate. The order of the DataFrame columns fixes component order. The supplied state lists fix the order within each component, so the joint order is:

1. `(absent, open)`
2. `(absent, closed)`
3. `(present, open)`
4. `(present, closed)`

`params[i, j]` is the instantaneous rate from combination i to combination j, measured per unit of branch length. It is not the probability of making that transition over a whole branch. Rows describe origins and columns describe destinations; diagonal entries are ignored and replaced by the negative sum of outgoing rates in the generator Q.

In this example, absent/open and present/closed are persistent combinations. Leaving either has two possible routes at rate 0.15 each. From either mismatched combination, a change towards a persistent combination occurs at rate 1.2 through each of two routes. Thus a defence gain has rate 0.15 in open habitat but 1.2 in closed habitat. Habitat changes also depend on defence. This is a symmetric example of dependence, not a model that assigns a causal direction.

A zero between states 1 and 4, or between 2 and 3, forbids an **instantaneous simultaneous change** in both characters. A lineage can still reach either combination over a positive-length branch through two successive single-character changes. The transition probabilities are entries of \(P(t)=\exp(Qt)\).


```python
tree = toytree.rtree.unittree(48, treeheight=3, seed=701)
state_labels = {'defence': ['absent', 'present'], 'habitat': ['open', 'closed']}
names = tuple(state_labels)
params = np.array([
    [0, 0.15, 0.15, 0],
    [1.2, 0, 0, 1.2],
    [1.2, 0, 0, 1.2],
    [0, 0.15, 0.15, 0],
])
root_prior = np.full(4, 0.25)
truth = tree.pcm.simulate_discrete_correlated_trait(
    model='dependent', params=params, names=names, state_labels=state_labels,
    root_prior=root_prior, seed=702)
observed = truth.iloc[:tree.ntips].copy()
```

## Draw the observations before fitting

The simulation returns internal states as well as tip states by default. We retain the full `truth` table for illustration, but slice out **only the tips** for inference. Passing internal simulation truth to the fitter would treat it as observed evidence and answer a different, much easier question.

Each tip below has two tiles: the row nearest the tree is defence, and the outer row is habitat. Green means absent in the first row and open in the second; orange means present and closed, respectively. Matching colours therefore identify the persistent combinations in this particular generating model. The tree shows why a large block of matching tips may represent inherited history rather than many independent evolutionary associations. Tile annotations follow the approach in [adding tip tiles](anno-add-tip-tiles.md).


```python
colors = ['#66c2a5', '#fc8d62']
canvas, axes, mark = tree.draw(width=860, height=440, layout='d',
    tip_labels=False, scale_bar=True, label='Observed paired characters at tips')
for offset, name in [(12, 'defence'), (36, 'habitat')]:
    tip_colors = [colors[state_labels[name].index(value)] for value in observed[name]]
    tree.annotate.add_tip_tiles(axes, offset=offset, depth=18, color=tip_colors)
    axes.text(0, 0, name, style={
        'fill': 'black', 'text-anchor': 'end', 'baseline-shift': -(offset + 9),
        '-toyplot-anchor-shift': -15});
```


<div class="toyplot" id="t976e2c83714841638d73fa5b52a03d23" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="860.0px" height="440.0px" viewBox="0 0 860.0 440.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tc046d2a3fc724adcaf0fff8714b1a2d7"><g class="toyplot-coordinates-Cartesian" id="t6057a3923b194af188bdf41d9f8cf4bf"><clipPath id="td6f2b9178a8a400dad2eb3b7f0e260b1"><rect x="91.67566158201163" y="50.0" width="760.0" height="340.0"></rect></clipPath><g clip-path="url(#td6f2b9178a8a400dad2eb3b7f0e260b1)"></g><g class="toyplot-coordinates-Axis" id="t64eac61c8b734c2e800f7570fa443dc9" transform="translate(91.67566158201163,390.0)rotate(-90.0)"><line x1="53.808261861253044" y1="0" x2="339.00355070627313" y2="0" style=""></line><g><line x1="53.808261861253044" y1="0" x2="53.808261861253044" y2="5.0" style=""></line><line x1="148.8733581429264" y1="0" x2="148.8733581429264" y2="5.0" style=""></line><line x1="243.93845442459977" y1="0" x2="243.93845442459977" y2="5.0" style=""></line><line x1="339.00355070627313" y1="0" x2="339.00355070627313" y2="5.0" style=""></line></g><g><g transform="translate(53.808261861253044,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(148.8733581429264,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(243.93845442459977,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(339.00355070627313,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t5f38865dfc8a48269c275c56e9c5104e"><clipPath id="t3ac9d349a06e483daf7c8569a73a3944"><rect x="35.0" y="35.0" width="790.0" height="370.0"></rect></clipPath><g clip-path="url(#t3ac9d349a06e483daf7c8569a73a3944)"><g class="toytree-Annotation-TipTiles" id="t7c97b67549474bd4a5d9cee3b2ecd7f7" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 100.28277 348.19174 L 115.06855 348.19174 L 115.06855 366.19174 L 100.28277 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 115.06855 348.19174 L 129.85432 348.19174 L 129.85432 366.19174 L 115.06855 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 129.85432 348.19174 L 144.6401 348.19174 L 144.6401 366.19174 L 129.85432 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 144.6401 348.19174 L 159.42588 348.19174 L 159.42588 366.19174 L 144.6401 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 159.42588 348.19174 L 174.21165 348.19174 L 174.21165 366.19174 L 159.42588 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 174.21165 348.19174 L 188.99743 348.19174 L 188.99743 366.19174 L 174.21165 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 188.99743 348.19174 L 203.7832 348.19174 L 203.7832 366.19174 L 188.99743 366.19174 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 203.7832 348.19174 L 218.56898 348.19174 L 218.56898 366.19174 L 203.7832 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 218.56898 348.19174 L 233.35475 348.19174 L 233.35475 366.19174 L 218.56898 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 233.35475 348.19174 L 248.14053 348.19174 L 248.14053 366.19174 L 233.35475 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 248.14053 348.19174 L 262.9263 348.19174 L 262.9263 366.19174 L 248.14053 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 262.9263 348.19174 L 277.71208 348.19174 L 277.71208 366.19174 L 262.9263 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 277.71208 348.19174 L 292.49786 348.19174 L 292.49786 366.19174 L 277.71208 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 292.49786 348.19174 L 307.28363 348.19174 L 307.28363 366.19174 L 292.49786 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 307.28363 348.19174 L 322.06941 348.19174 L 322.06941 366.19174 L 307.28363 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 322.06941 348.19174 L 336.85518 348.19174 L 336.85518 366.19174 L 322.06941 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 336.85518 348.19174 L 351.64096 348.19174 L 351.64096 366.19174 L 336.85518 366.19174 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 351.64096 348.19174 L 366.42673 348.19174 L 366.42673 366.19174 L 351.64096 366.19174 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 366.42673 348.19174 L 381.21251 348.19174 L 381.21251 366.19174 L 366.42673 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 381.21251 348.19174 L 395.99828 348.19174 L 395.99828 366.19174 L 381.21251 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 395.99828 348.19174 L 410.78406 348.19174 L 410.78406 366.19174 L 395.99828 366.19174 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 410.78406 348.19174 L 425.56984 348.19174 L 425.56984 366.19174 L 410.78406 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 425.56984 348.19174 L 440.35561 348.19174 L 440.35561 366.19174 L 425.56984 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 440.35561 348.19174 L 455.14139 348.19174 L 455.14139 366.19174 L 440.35561 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 455.14139 348.19174 L 469.92716 348.19174 L 469.92716 366.19174 L 455.14139 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 469.92716 348.19174 L 484.71294 348.19174 L 484.71294 366.19174 L 469.92716 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 484.71294 348.19174 L 499.49871 348.19174 L 499.49871 366.19174 L 484.71294 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 499.49871 348.19174 L 514.28449 348.19174 L 514.28449 366.19174 L 499.49871 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 514.28449 348.19174 L 529.07026 348.19174 L 529.07026 366.19174 L 514.28449 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 529.07026 348.19174 L 543.85604 348.19174 L 543.85604 366.19174 L 529.07026 366.19174 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 543.85604 348.19174 L 558.64182 348.19174 L 558.64182 366.19174 L 543.85604 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 558.64182 348.19174 L 573.42759 348.19174 L 573.42759 366.19174 L 558.64182 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-32" d="M 573.42759 348.19174 L 588.21337 348.19174 L 588.21337 366.19174 L 573.42759 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-33" d="M 588.21337 348.19174 L 602.99914 348.19174 L 602.99914 366.19174 L 588.21337 366.19174 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-34" d="M 602.99914 348.19174 L 617.78492 348.19174 L 617.78492 366.19174 L 602.99914 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-35" d="M 617.78492 348.19174 L 632.57069 348.19174 L 632.57069 366.19174 L 617.78492 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-36" d="M 632.57069 348.19174 L 647.35647 348.19174 L 647.35647 366.19174 L 632.57069 366.19174 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-37" d="M 647.35647 348.19174 L 662.14224 348.19174 L 662.14224 366.19174 L 647.35647 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-38" d="M 662.14224 348.19174 L 676.92802 348.19174 L 676.92802 366.19174 L 662.14224 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-39" d="M 676.92802 348.19174 L 691.7138 348.19174 L 691.7138 366.19174 L 676.92802 366.19174 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-40" d="M 691.7138 348.19174 L 706.49957 348.19174 L 706.49957 366.19174 L 691.7138 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-41" d="M 706.49957 348.19174 L 721.28535 348.19174 L 721.28535 366.19174 L 706.49957 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-42" d="M 721.28535 348.19174 L 736.07112 348.19174 L 736.07112 366.19174 L 721.28535 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-43" d="M 736.07112 348.19174 L 750.8569 348.19174 L 750.8569 366.19174 L 736.07112 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-44" d="M 750.8569 348.19174 L 765.64267 348.19174 L 765.64267 366.19174 L 750.8569 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-45" d="M 765.64267 348.19174 L 780.42845 348.19174 L 780.42845 366.19174 L 765.64267 366.19174 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-46" d="M 780.42845 348.19174 L 795.21422 348.19174 L 795.21422 366.19174 L 780.42845 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-47" d="M 795.21422 348.19174 L 810 348.19174 L 810 366.19174 L 795.21422 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-Annotation-TipTiles" id="t45cff3ffae0e48418750eb2ba7c82783" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 100.28277 372.19174 L 115.06855 372.19174 L 115.06855 390.19174 L 100.28277 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 115.06855 372.19174 L 129.85432 372.19174 L 129.85432 390.19174 L 115.06855 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 129.85432 372.19174 L 144.6401 372.19174 L 144.6401 390.19174 L 129.85432 390.19174 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 144.6401 372.19174 L 159.42588 372.19174 L 159.42588 390.19174 L 144.6401 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 159.42588 372.19174 L 174.21165 372.19174 L 174.21165 390.19174 L 159.42588 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 174.21165 372.19174 L 188.99743 372.19174 L 188.99743 390.19174 L 174.21165 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 188.99743 372.19174 L 203.7832 372.19174 L 203.7832 390.19174 L 188.99743 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 203.7832 372.19174 L 218.56898 372.19174 L 218.56898 390.19174 L 203.7832 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 218.56898 372.19174 L 233.35475 372.19174 L 233.35475 390.19174 L 218.56898 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 233.35475 372.19174 L 248.14053 372.19174 L 248.14053 390.19174 L 233.35475 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 248.14053 372.19174 L 262.9263 372.19174 L 262.9263 390.19174 L 248.14053 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 262.9263 372.19174 L 277.71208 372.19174 L 277.71208 390.19174 L 262.9263 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 277.71208 372.19174 L 292.49786 372.19174 L 292.49786 390.19174 L 277.71208 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 292.49786 372.19174 L 307.28363 372.19174 L 307.28363 390.19174 L 292.49786 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 307.28363 372.19174 L 322.06941 372.19174 L 322.06941 390.19174 L 307.28363 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 322.06941 372.19174 L 336.85518 372.19174 L 336.85518 390.19174 L 322.06941 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 336.85518 372.19174 L 351.64096 372.19174 L 351.64096 390.19174 L 336.85518 390.19174 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 351.64096 372.19174 L 366.42673 372.19174 L 366.42673 390.19174 L 351.64096 390.19174 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 366.42673 372.19174 L 381.21251 372.19174 L 381.21251 390.19174 L 366.42673 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 381.21251 372.19174 L 395.99828 372.19174 L 395.99828 390.19174 L 381.21251 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 395.99828 372.19174 L 410.78406 372.19174 L 410.78406 390.19174 L 395.99828 390.19174 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 410.78406 372.19174 L 425.56984 372.19174 L 425.56984 390.19174 L 410.78406 390.19174 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 425.56984 372.19174 L 440.35561 372.19174 L 440.35561 390.19174 L 425.56984 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 440.35561 372.19174 L 455.14139 372.19174 L 455.14139 390.19174 L 440.35561 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 455.14139 372.19174 L 469.92716 372.19174 L 469.92716 390.19174 L 455.14139 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 469.92716 372.19174 L 484.71294 372.19174 L 484.71294 390.19174 L 469.92716 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 484.71294 372.19174 L 499.49871 372.19174 L 499.49871 390.19174 L 484.71294 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 499.49871 372.19174 L 514.28449 372.19174 L 514.28449 390.19174 L 499.49871 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 514.28449 372.19174 L 529.07026 372.19174 L 529.07026 390.19174 L 514.28449 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 529.07026 372.19174 L 543.85604 372.19174 L 543.85604 390.19174 L 529.07026 390.19174 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 543.85604 372.19174 L 558.64182 372.19174 L 558.64182 390.19174 L 543.85604 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 558.64182 372.19174 L 573.42759 372.19174 L 573.42759 390.19174 L 558.64182 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-32" d="M 573.42759 372.19174 L 588.21337 372.19174 L 588.21337 390.19174 L 573.42759 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-33" d="M 588.21337 372.19174 L 602.99914 372.19174 L 602.99914 390.19174 L 588.21337 390.19174 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-34" d="M 602.99914 372.19174 L 617.78492 372.19174 L 617.78492 390.19174 L 602.99914 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-35" d="M 617.78492 372.19174 L 632.57069 372.19174 L 632.57069 390.19174 L 617.78492 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-36" d="M 632.57069 372.19174 L 647.35647 372.19174 L 647.35647 390.19174 L 632.57069 390.19174 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-37" d="M 647.35647 372.19174 L 662.14224 372.19174 L 662.14224 390.19174 L 647.35647 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-38" d="M 662.14224 372.19174 L 676.92802 372.19174 L 676.92802 390.19174 L 662.14224 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-39" d="M 676.92802 372.19174 L 691.7138 372.19174 L 691.7138 390.19174 L 676.92802 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-40" d="M 691.7138 372.19174 L 706.49957 372.19174 L 706.49957 390.19174 L 691.7138 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-41" d="M 706.49957 372.19174 L 721.28535 372.19174 L 721.28535 390.19174 L 706.49957 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-42" d="M 721.28535 372.19174 L 736.07112 372.19174 L 736.07112 390.19174 L 721.28535 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-43" d="M 736.07112 372.19174 L 750.8569 372.19174 L 750.8569 390.19174 L 736.07112 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-44" d="M 750.8569 372.19174 L 765.64267 372.19174 L 765.64267 390.19174 L 750.8569 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-45" d="M 765.64267 372.19174 L 780.42845 372.19174 L 780.42845 390.19174 L 765.64267 390.19174 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-46" d="M 780.42845 372.19174 L 795.21422 372.19174 L 795.21422 390.19174 L 780.42845 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-47" d="M 795.21422 372.19174 L 810 372.19174 L 810 390.19174 L 795.21422 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="t292dfd648459406ba6d69fa89f0178ca"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 124.3 136.6 L 107.7 136.6 L 107.7 336.2" id="50,0" style=""></path><path d="M 129.9 193.6 L 122.5 193.6 L 122.5 336.2" id="48,1" style=""></path><path d="M 129.9 193.6 L 137.2 193.6 L 137.2 336.2" id="48,2" style=""></path><path d="M 140.9 165.1 L 152.0 165.1 L 152.0 336.2" id="49,3" style=""></path><path d="M 174.2 193.6 L 166.8 193.6 L 166.8 336.2" id="51,4" style=""></path><path d="M 174.2 193.6 L 181.6 193.6 L 181.6 336.2" id="51,5" style=""></path><path d="M 185.3 165.1 L 196.4 165.1 L 196.4 336.2" id="52,6" style=""></path><path d="M 222.3 193.6 L 211.2 193.6 L 211.2 336.2" id="54,7" style=""></path><path d="M 233.4 222.1 L 226.0 222.1 L 226.0 336.2" id="53,8" style=""></path><path d="M 233.4 222.1 L 240.7 222.1 L 240.7 336.2" id="53,9" style=""></path><path d="M 262.9 279.2 L 255.5 279.2 L 255.5 336.2" id="55,10" style=""></path><path d="M 262.9 279.2 L 270.3 279.2 L 270.3 336.2" id="55,11" style=""></path><path d="M 274.0 250.6 L 285.1 250.6 L 285.1 336.2" id="56,12" style=""></path><path d="M 287.0 222.1 L 299.9 222.1 L 299.9 336.2" id="57,13" style=""></path><path d="M 322.1 222.1 L 314.7 222.1 L 314.7 336.2" id="58,14" style=""></path><path d="M 322.1 222.1 L 329.5 222.1 L 329.5 336.2" id="58,15" style=""></path><path d="M 351.6 165.1 L 344.2 165.1 L 344.2 336.2" id="63,16" style=""></path><path d="M 351.6 165.1 L 359.0 165.1 L 359.0 336.2" id="63,17" style=""></path><path d="M 381.2 250.6 L 373.8 250.6 L 373.8 336.2" id="64,18" style=""></path><path d="M 381.2 250.6 L 388.6 250.6 L 388.6 336.2" id="64,19" style=""></path><path d="M 392.3 222.1 L 403.4 222.1 L 403.4 336.2" id="65,20" style=""></path><path d="M 405.2 193.6 L 418.2 193.6 L 418.2 336.2" id="66,21" style=""></path><path d="M 464.8 193.6 L 433.0 193.6 L 433.0 336.2" id="72,22" style=""></path><path d="M 455.1 307.7 L 447.7 307.7 L 447.7 336.2" id="67,23" style=""></path><path d="M 455.1 307.7 L 462.5 307.7 L 462.5 336.2" id="67,24" style=""></path><path d="M 466.2 279.2 L 477.3 279.2 L 477.3 336.2" id="68,25" style=""></path><path d="M 479.2 250.6 L 492.1 250.6 L 492.1 336.2" id="69,26" style=""></path><path d="M 514.3 250.6 L 506.9 250.6 L 506.9 336.2" id="70,27" style=""></path><path d="M 514.3 250.6 L 521.7 250.6 L 521.7 336.2" id="70,28" style=""></path><path d="M 566.0 165.1 L 536.5 165.1 L 536.5 336.2" id="80,29" style=""></path><path d="M 558.6 250.6 L 551.2 250.6 L 551.2 336.2" id="75,30" style=""></path><path d="M 558.6 250.6 L 566.0 250.6 L 566.0 336.2" id="75,31" style=""></path><path d="M 588.2 250.6 L 580.8 250.6 L 580.8 336.2" id="76,32" style=""></path><path d="M 588.2 250.6 L 595.6 250.6 L 595.6 336.2" id="76,33" style=""></path><path d="M 617.8 222.1 L 610.4 222.1 L 610.4 336.2" id="78,34" style=""></path><path d="M 617.8 222.1 L 625.2 222.1 L 625.2 336.2" id="78,35" style=""></path><path d="M 603.0 136.6 L 640.0 136.6 L 640.0 336.2" id="81,36" style=""></path><path d="M 665.8 165.1 L 654.7 165.1 L 654.7 336.2" id="85,37" style=""></path><path d="M 676.9 193.6 L 669.5 193.6 L 669.5 336.2" id="84,38" style=""></path><path d="M 676.9 193.6 L 684.3 193.6 L 684.3 336.2" id="84,39" style=""></path><path d="M 682.5 136.6 L 699.1 136.6 L 699.1 336.2" id="86,40" style=""></path><path d="M 698.2 108.0 L 713.9 108.0 L 713.9 336.2" id="87,41" style=""></path><path d="M 754.1 108.0 L 728.7 108.0 L 728.7 336.2" id="92,42" style=""></path><path d="M 756.4 165.1 L 743.5 165.1 L 743.5 336.2" id="90,43" style=""></path><path d="M 769.3 193.6 L 758.2 193.6 L 758.2 336.2" id="89,44" style=""></path><path d="M 780.4 222.1 L 773.0 222.1 L 773.0 336.2" id="88,45" style=""></path><path d="M 780.4 222.1 L 787.8 222.1 L 787.8 336.2" id="88,46" style=""></path><path d="M 779.5 136.6 L 802.6 136.6 L 802.6 336.2" id="91,47" style=""></path><path d="M 140.9 165.1 L 129.9 165.1 L 129.9 193.6" id="49,48" style=""></path><path d="M 124.3 136.6 L 140.9 136.6 L 140.9 165.1" id="50,49" style=""></path><path d="M 174.3 108.0 L 124.3 108.0 L 124.3 136.6" id="62,50" style=""></path><path d="M 185.3 165.1 L 174.2 165.1 L 174.2 193.6" id="52,51" style=""></path><path d="M 224.3 136.6 L 185.3 136.6 L 185.3 165.1" id="61,52" style=""></path><path d="M 222.3 193.6 L 233.4 193.6 L 233.4 222.1" id="54,53" style=""></path><path d="M 263.4 165.1 L 222.3 165.1 L 222.3 193.6" id="60,54" style=""></path><path d="M 274.0 250.6 L 262.9 250.6 L 262.9 279.2" id="56,55" style=""></path><path d="M 287.0 222.1 L 274.0 222.1 L 274.0 250.6" id="57,56" style=""></path><path d="M 304.5 193.6 L 287.0 193.6 L 287.0 222.1" id="59,57" style=""></path><path d="M 304.5 193.6 L 322.1 193.6 L 322.1 222.1" id="59,58" style=""></path><path d="M 263.4 165.1 L 304.5 165.1 L 304.5 193.6" id="60,59" style=""></path><path d="M 224.3 136.6 L 263.4 136.6 L 263.4 165.1" id="61,60" style=""></path><path d="M 174.3 108.0 L 224.3 108.0 L 224.3 136.6" id="62,61" style=""></path><path d="M 336.2 79.5 L 174.3 79.5 L 174.3 108.0" id="83,62" style=""></path><path d="M 393.3 136.6 L 351.6 136.6 L 351.6 165.1" id="74,63" style=""></path><path d="M 392.3 222.1 L 381.2 222.1 L 381.2 250.6" id="65,64" style=""></path><path d="M 405.2 193.6 L 392.3 193.6 L 392.3 222.1" id="66,65" style=""></path><path d="M 435.0 165.1 L 405.2 165.1 L 405.2 193.6" id="73,66" style=""></path><path d="M 466.2 279.2 L 455.1 279.2 L 455.1 307.7" id="68,67" style=""></path><path d="M 479.2 250.6 L 466.2 250.6 L 466.2 279.2" id="69,68" style=""></path><path d="M 496.7 222.1 L 479.2 222.1 L 479.2 250.6" id="71,69" style=""></path><path d="M 496.7 222.1 L 514.3 222.1 L 514.3 250.6" id="71,70" style=""></path><path d="M 464.8 193.6 L 496.7 193.6 L 496.7 222.1" id="72,71" style=""></path><path d="M 435.0 165.1 L 464.8 165.1 L 464.8 193.6" id="73,72" style=""></path><path d="M 393.3 136.6 L 435.0 136.6 L 435.0 165.1" id="74,73" style=""></path><path d="M 498.2 108.0 L 393.3 108.0 L 393.3 136.6" id="82,74" style=""></path><path d="M 573.4 222.1 L 558.6 222.1 L 558.6 250.6" id="77,75" style=""></path><path d="M 573.4 222.1 L 588.2 222.1 L 588.2 250.6" id="77,76" style=""></path><path d="M 595.6 193.6 L 573.4 193.6 L 573.4 222.1" id="79,77" style=""></path><path d="M 595.6 193.6 L 617.8 193.6 L 617.8 222.1" id="79,78" style=""></path><path d="M 566.0 165.1 L 595.6 165.1 L 595.6 193.6" id="80,79" style=""></path><path d="M 603.0 136.6 L 566.0 136.6 L 566.0 165.1" id="81,80" style=""></path><path d="M 498.2 108.0 L 603.0 108.0 L 603.0 136.6" id="82,81" style=""></path><path d="M 336.2 79.5 L 498.2 79.5 L 498.2 108.0" id="83,82" style=""></path><path d="M 531.2 51.0 L 336.2 51.0 L 336.2 79.5" id="94,83" style=""></path><path d="M 665.8 165.1 L 676.9 165.1 L 676.9 193.6" id="85,84" style=""></path><path d="M 682.5 136.6 L 665.8 136.6 L 665.8 165.1" id="86,85" style=""></path><path d="M 698.2 108.0 L 682.5 108.0 L 682.5 136.6" id="87,86" style=""></path><path d="M 726.1 79.5 L 698.2 79.5 L 698.2 108.0" id="93,87" style=""></path><path d="M 769.3 193.6 L 780.4 193.6 L 780.4 222.1" id="89,88" style=""></path><path d="M 756.4 165.1 L 769.3 165.1 L 769.3 193.6" id="90,89" style=""></path><path d="M 779.5 136.6 L 756.4 136.6 L 756.4 165.1" id="91,90" style=""></path><path d="M 754.1 108.0 L 779.5 108.0 L 779.5 136.6" id="92,91" style=""></path><path d="M 726.1 79.5 L 754.1 79.5 L 754.1 108.0" id="93,92" style=""></path><path d="M 531.2 51.0 L 726.1 51.0 L 726.1 79.5" id="94,93" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g></g><g class="toyplot-mark-Text" id="t0fef222b834749cab89a42b282d93773"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(107.67566158201163,336.1917381387469)"><text x="-57.696000000000005" y="24.066" style="fill:rgb(0%,0%,0%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">defence</text></g></g></g><g class="toyplot-mark-Text" id="tf4c52e005f9f41e3bb49a311edf2c36b"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(107.67566158201163,336.1917381387469)"><text x="-51.024" y="48.066" style="fill:rgb(0%,0%,0%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">habitat</text></g></g></g></g><g transform="translate(430.0,42.0)"><text x="-115.157" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Observed paired characters at tips</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tc046d2a3fc724adcaf0fff8714b1a2d7";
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
        })(modules["toyplot.coordinates.Axis"],"t64eac61c8b734c2e800f7570fa443dc9",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.010481757581925, "min": -0.5660149094239775}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 340.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Fit independent and dependent rates

The independent model has four free rates: defence gain and loss, and the two directions of habitat change. Each defence rate is shared across habitats, and each habitat rate across defence states. The dependent model relaxes these equalities to estimate eight rates. It contains the independent model as a special case, so its exact maximum likelihood cannot be lower when bounds and root assumptions match. A lower fitted likelihood indicates an optimization problem, not evidence against a mathematical nesting relationship.

We use the same explicit uniform **joint root prior** for both candidates. This distributes prior mass across combinations before seeing the tip data. It is separate from Q's stationary frequencies and from the posterior root probabilities obtained after conditioning. `root_prior='stationary'` instead derives a unique stationary distribution from Q; a numeric vector supports a specified biological root hypothesis. Match this choice when comparing models or software.

The data can be a two-column DataFrame or a pair of existing tree feature names. Labeled rows align by exact tip or node identity, including when reordered below. Duplicate or ambiguous identities raise an error. Missing components are marginalized, and an observed internal component becomes fixed evidence with a warning. Supply `state_labels` whenever a modeled category is absent in the sample; the order must describe the intended model, not just the categories that happened to appear.


```python
fits = {
    model: tree.pcm.fit_discrete_correlated_ctmc(
        observed.iloc[::-1], model=model, state_labels=state_labels,
        root_prior=root_prior, nstarts=10, seed=703)
    for model in ['independent', 'dependent']
}
comparison = toytree.pcm.aic_table(list(fits.values()), nobs=tree.ntips)
comparison[['model', 'loglik', 'k', 'AIC', 'dAIC', 'weight_AIC', 'converged']]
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
      <th>dAIC</th>
      <th>weight_AIC</th>
      <th>converged</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>dependent</td>
      <td>-35.204081</td>
      <td>8</td>
      <td>86.408161</td>
      <td>0.000000</td>
      <td>0.998634</td>
      <td>True</td>
    </tr>
    <tr>
      <th>1</th>
      <td>independent</td>
      <td>-45.798434</td>
      <td>4</td>
      <td>99.596868</td>
      <td>13.188707</td>
      <td>0.001366</td>
      <td>True</td>
    </tr>
  </tbody>
</table>
</div>



In this seeded realization, the dependent model improves the log likelihood by about 10.59 and has an AIC advantage of about 13.19. Both fits converge. This supports dependence within the comparison, but it does not mean that all eight estimated rates are accurate.

AIC balances likelihood improvement against the extra four rates. A dependent fit needs a log-likelihood improvement greater than four to overcome that penalty. Its AIC weight is relative support within these two candidate models, not the probability that dependence is biologically true. A dependent generating process can yield an independent winner in a finite realization, especially with few changes or rare combinations.

Before interpreting the comparison, inspect convergence and agreement across starts. `nstarts` controls repeated optimization, `max_iter` the iteration limit per start, and `seed` the random starts under the same RNG contract as simulation. The first three initializations are deterministic; later ones use the random source. `bounds_rates=(lower, upper)` sets positive bounds in inverse branch-time units. Defaults scale with mean positive branch duration. Rescaling branch units therefore requires correspondingly rescaled rate bounds and interpretation.

The highest finite likelihood is retained even if its optimizer reports failure; failed fits remain inspectable and receive no normalized AIC weight. A successful convergence flag is still not a guarantee of a unique global optimum. Large differences between starts, rates at a bound, or similar likelihoods at very different rates all warrant caution.


```python
dependent = fits['dependent']
dependent.optimizer_starts[['start', 'log_likelihood', 'converged', 'nit']]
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
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>0</td>
      <td>-35.204156</td>
      <td>True</td>
      <td>51</td>
    </tr>
    <tr>
      <th>1</th>
      <td>1</td>
      <td>-35.204081</td>
      <td>True</td>
      <td>61</td>
    </tr>
    <tr>
      <th>2</th>
      <td>2</td>
      <td>-35.810289</td>
      <td>True</td>
      <td>57</td>
    </tr>
    <tr>
      <th>3</th>
      <td>3</td>
      <td>-35.243046</td>
      <td>True</td>
      <td>106</td>
    </tr>
    <tr>
      <th>4</th>
      <td>4</td>
      <td>-35.204488</td>
      <td>True</td>
      <td>73</td>
    </tr>
    <tr>
      <th>5</th>
      <td>5</td>
      <td>-35.473081</td>
      <td>True</td>
      <td>41</td>
    </tr>
    <tr>
      <th>6</th>
      <td>6</td>
      <td>-35.468983</td>
      <td>True</td>
      <td>39</td>
    </tr>
    <tr>
      <th>7</th>
      <td>7</td>
      <td>-35.810507</td>
      <td>True</td>
      <td>51</td>
    </tr>
    <tr>
      <th>8</th>
      <td>8</td>
      <td>-35.204091</td>
      <td>True</td>
      <td>57</td>
    </tr>
    <tr>
      <th>9</th>
      <td>9</td>
      <td>-35.242715</td>
      <td>True</td>
      <td>65</td>
    </tr>
  </tbody>
</table>
</div>




```python
pd.DataFrame({
    name: {'converged': fit.converged, 'boundary': fit.boundary,
           'message': fit.optimizer_message}
    for name, fit in fits.items()
}).T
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
      <th>converged</th>
      <th>boundary</th>
      <th>message</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>independent</th>
      <td>True</td>
      <td>False</td>
      <td>CONVERGENCE: NORM_OF_PROJECTED_GRADIENT_&lt;=_PGTOL</td>
    </tr>
    <tr>
      <th>dependent</th>
      <td>True</td>
      <td>True</td>
      <td>CONVERGENCE: REL_REDUCTION_OF_F_&lt;=_FACTR*EPSMCH</td>
    </tr>
  </tbody>
</table>
</div>



## Interpret conditional transition rates

`parameter_table` translates each permitted transition back into character names. For example, the row with character defence, absent → present, conditioning habitat closed is the estimated gain rate **while the lineage currently occupies closed habitat**. Compare that row with defence gain in open habitat to describe the fitted dependence. The independent table has eight described transitions too, but tied pairs share four estimated values.

Rates concern waiting times and competing events. If a lineage occupies combination i, its waiting time to the next change in **either** character is exponential with mean \(1/(-Q_{ii})\). Conditional on leaving, the chance that the next event uses route j is \(Q_{ij}/(-Q_{ii})\). The reciprocal of a single conditional defence gain rate is not generally the expected time until defence is gained, because habitat may change first and alter the subsequent gain rate. The mean waiting time is infinite for an absorbing state with no exits.


```python
dependent.parameter_table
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
      <th>character</th>
      <th>from_state</th>
      <th>to_state</th>
      <th>conditioning_character</th>
      <th>conditioning_state</th>
      <th>rate</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>habitat</td>
      <td>open</td>
      <td>closed</td>
      <td>defence</td>
      <td>absent</td>
      <td>2.483958e-09</td>
    </tr>
    <tr>
      <th>1</th>
      <td>defence</td>
      <td>absent</td>
      <td>present</td>
      <td>habitat</td>
      <td>open</td>
      <td>1.382765e-01</td>
    </tr>
    <tr>
      <th>2</th>
      <td>habitat</td>
      <td>closed</td>
      <td>open</td>
      <td>defence</td>
      <td>absent</td>
      <td>2.933000e+00</td>
    </tr>
    <tr>
      <th>3</th>
      <td>defence</td>
      <td>absent</td>
      <td>present</td>
      <td>habitat</td>
      <td>closed</td>
      <td>2.113058e+03</td>
    </tr>
    <tr>
      <th>4</th>
      <td>defence</td>
      <td>present</td>
      <td>absent</td>
      <td>habitat</td>
      <td>open</td>
      <td>5.981765e-01</td>
    </tr>
    <tr>
      <th>5</th>
      <td>habitat</td>
      <td>open</td>
      <td>closed</td>
      <td>defence</td>
      <td>present</td>
      <td>1.727058e+00</td>
    </tr>
    <tr>
      <th>6</th>
      <td>defence</td>
      <td>present</td>
      <td>absent</td>
      <td>habitat</td>
      <td>closed</td>
      <td>6.043899e+02</td>
    </tr>
    <tr>
      <th>7</th>
      <td>habitat</td>
      <td>closed</td>
      <td>open</td>
      <td>defence</td>
      <td>present</td>
      <td>2.483954e-09</td>
    </tr>
  </tbody>
</table>
</div>




```python
# Compare known generating rates with estimates on a logarithmic axis.
rows = [(i, j) for i in range(4) for j in range(4) if params[i, j] > 0]
generating_rates = [params[i, j] for i, j in rows]
fitted_rates = [dependent.qmatrix[i, j] for i, j in rows]
rate_labels = [
    f"{row.character}: {row.from_state} to {row.to_state} | {row.conditioning_state}"
    for row in dependent.parameter_table.itertuples()
]
canvas = toyplot.Canvas(width=900, height=390)
axes = canvas.cartesian(bounds=(335, 860, 45, 325), xscale='log',
    xlabel='Transition rate per branch-time unit (log scale)')
canvas.text(600, 20, 'Generating: black squares; fitted: orange circles',
    style={'font-weight': 'bold', 'font-size': '13px'})
positions = np.arange(8)[::-1]
for y, actual, estimated in zip(positions, generating_rates, fitted_rates):
    axes.plot([actual, estimated], [y, y], color='#bbbbbb', stroke_width=1)
axes.scatterplot(generating_rates, positions, color='#292724', marker='s', size=7)
axes.scatterplot(fitted_rates, positions, color='#fc8d62', size=7)
axes.y.ticks.locator = toyplot.locator.Explicit(positions, rate_labels)
axes.y.ticks.labels.style = {'font-size': '10px'}
axes.y.ticks.labels.angle = -90
axes.x.domain.min = 1e-9
axes.x.domain.max = 1e4
axes.y.domain.min = -0.5
axes.y.domain.max = 7.5
axes.y.spine.show = False;

```


<div class="toyplot" id="tb60fa7a321a04ae8a52920768e3edbad" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="900.0px" height="390.0px" viewBox="0 0 900.0 390.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="te4d1bd5bfc814a6fa96e59e2ad93a4d8"><g class="toyplot-coordinates-Cartesian" id="tf59e697aa41b4b8ab36b3590bb034a55"><clipPath id="t0b98f0a418794f47b03094059ca56d29"><rect x="325.0" y="35.0" width="545.0" height="300.0"></rect></clipPath><g clip-path="url(#t0b98f0a418794f47b03094059ca56d29)"><g class="toyplot-mark-Plot" style="fill:none" id="t2ac29f05c87541fcab8992ab6ca82e2a"><g class="toyplot-Series"><path d="M 665.1883008464794 62.5 L 350.9577498505194 62.5" style="stroke:rgb(73.3%,73.3%,73.3%);stroke-opacity:1.0;stroke-width:1.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t353c5f6440b543328eb3803771753684"><g class="toyplot-Series"><path d="M 665.1883008464794 97.5 L 663.760989438745 97.5" style="stroke:rgb(73.3%,73.3%,73.3%);stroke-opacity:1.0;stroke-width:1.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t17520efa81064b88affe1d2fbf55793c"><g class="toyplot-Series"><path d="M 701.6592426288464 132.5 L 717.3337543297603 132.5" style="stroke:rgb(73.3%,73.3%,73.3%);stroke-opacity:1.0;stroke-width:1.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t00b6cedaa26d4bf4b263d803d8a38b1e"><g class="toyplot-Series"><path d="M 701.6592426288464 167.5 L 832.7368084162795 167.5" style="stroke:rgb(73.3%,73.3%,73.3%);stroke-opacity:1.0;stroke-width:1.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t9d156f4ad2f74fbd885fbf47005d8557"><g class="toyplot-Series"><path d="M 701.6592426288464 202.5 L 689.4488774923552 202.5" style="stroke:rgb(73.3%,73.3%,73.3%);stroke-opacity:1.0;stroke-width:1.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tcea26fdedc6b4ddcab33d519e14108a2"><g class="toyplot-Series"><path d="M 701.6592426288464 237.5 L 708.045091094687 237.5" style="stroke:rgb(73.3%,73.3%,73.3%);stroke-opacity:1.0;stroke-width:1.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t1051c4d040d448c6a98b763eb14d5bc9"><g class="toyplot-Series"><path d="M 665.1883008464794 272.5 L 810.783965168928 272.5" style="stroke:rgb(73.3%,73.3%,73.3%);stroke-opacity:1.0;stroke-width:1.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tc41677bba8c74038bf8e24fa83444e45"><g class="toyplot-Series"><path d="M 665.1883008464794 307.5 L 350.9577228263996 307.5" style="stroke:rgb(73.3%,73.3%,73.3%);stroke-opacity:1.0;stroke-width:1.0"></path></g></g><g class="toyplot-mark-Point" id="t6a24759196404075a33a13a646365940"><g class="toyplot-Series"><g style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(665.1883008464794, 62.5)"><rect x="-3.5" y="-3.5" width="7.0" height="7.0"></rect></g><g style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(665.1883008464794, 97.5)"><rect x="-3.5" y="-3.5" width="7.0" height="7.0"></rect></g><g style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(701.6592426288464, 132.5)"><rect x="-3.5" y="-3.5" width="7.0" height="7.0"></rect></g><g style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(701.6592426288464, 167.5)"><rect x="-3.5" y="-3.5" width="7.0" height="7.0"></rect></g><g style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(701.6592426288464, 202.5)"><rect x="-3.5" y="-3.5" width="7.0" height="7.0"></rect></g><g style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(701.6592426288464, 237.5)"><rect x="-3.5" y="-3.5" width="7.0" height="7.0"></rect></g><g style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(665.1883008464794, 272.5)"><rect x="-3.5" y="-3.5" width="7.0" height="7.0"></rect></g><g style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(665.1883008464794, 307.5)"><rect x="-3.5" y="-3.5" width="7.0" height="7.0"></rect></g></g></g><g class="toyplot-mark-Point" id="t8118ff6445df4fa7b6c8ae00f658f6b5"><g class="toyplot-Series"><g style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(350.9577498505194, 62.5)"><circle r="3.5"></circle></g><g style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(663.760989438745, 97.5)"><circle r="3.5"></circle></g><g style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(717.3337543297603, 132.5)"><circle r="3.5"></circle></g><g style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(832.7368084162795, 167.5)"><circle r="3.5"></circle></g><g style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(689.4488774923552, 202.5)"><circle r="3.5"></circle></g><g style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(708.045091094687, 237.5)"><circle r="3.5"></circle></g><g style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(810.783965168928, 272.5)"><circle r="3.5"></circle></g><g style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(350.9577228263996, 307.5)"><circle r="3.5"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="t6abc0185ccb148e9b979dabf617cebf1" transform="translate(335.0,325.0)translate(0,10.0)"><line x1="15.957722826399644" y1="0" x2="497.7368084162794" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-9.6445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text><text x="1.4754999999999985" y="6.455" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:7.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre"> -9</text></g><g transform="translate(40.38461538461539,6)"><text x="-9.6445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text><text x="1.4754999999999985" y="6.455" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:7.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre"> -8</text></g><g transform="translate(80.76923076923077,6)"><text x="-9.6445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text><text x="1.4754999999999985" y="6.455" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:7.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre"> -7</text></g><g transform="translate(121.15384615384616,6)"><text x="-9.6445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text><text x="1.4754999999999985" y="6.455" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:7.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre"> -6</text></g><g transform="translate(161.53846153846155,6)"><text x="-9.6445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text><text x="1.4754999999999985" y="6.455" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:7.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre"> -5</text></g><g transform="translate(201.92307692307693,6)"><text x="-9.6445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text><text x="1.4754999999999985" y="6.455" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:7.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre"> -4</text></g><g transform="translate(242.30769230769232,6)"><text x="-9.6445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text><text x="1.4754999999999985" y="6.455" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:7.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre"> -3</text></g><g transform="translate(282.6923076923077,6)"><text x="-9.6445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text><text x="1.4754999999999985" y="6.455" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:7.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre"> -2</text></g><g transform="translate(323.0769230769231,6)"><text x="-9.6445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text><text x="1.4754999999999985" y="6.455" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:7.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre"> -1</text></g><g transform="translate(363.46153846153845,6)"><text x="-8.479" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text><text x="2.641" y="6.455" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:7.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre"> 0</text></g><g transform="translate(403.84615384615387,6)"><text x="-8.479" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text><text x="2.641" y="6.455" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:7.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre"> 1</text></g><g transform="translate(444.2307692307692,6)"><text x="-8.479" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text><text x="2.641" y="6.455" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:7.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre"> 2</text></g><g transform="translate(484.61538461538464,6)"><text x="-8.479" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text><text x="2.641" y="6.455" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:7.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre"> 3</text></g><g transform="translate(525.0,6)"><text x="-8.479" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text><text x="2.641" y="6.455" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:7.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre"> 4</text></g></g><g transform="translate(262.5,22)"><text x="-132.696" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Transition rate per branch-time unit (log scale)</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="te9441876aa524027935ab9017d666c31" transform="translate(335.0,325.0)rotate(-90.0)translate(0,-10.0)"><g><g transform="translate(262.5,-6)rotate(90)"><text x="-138.8" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">habitat: open to closed | absent</text></g><g transform="translate(227.5,-6)rotate(90)"><text x="-148.81" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">defence: absent to present | open</text></g><g transform="translate(192.5,-6)rotate(90)"><text x="-138.8" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">habitat: closed to open | absent</text></g><g transform="translate(157.5,-6)rotate(90)"><text x="-155.47" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">defence: absent to present | closed</text></g><g transform="translate(122.5,-6)rotate(90)"><text x="-148.81" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">defence: present to absent | open</text></g><g transform="translate(87.5,-6)rotate(90)"><text x="-142.13000000000002" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">habitat: open to closed | present</text></g><g transform="translate(52.5,-6)rotate(90)"><text x="-155.47" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">defence: present to absent | closed</text></g><g transform="translate(17.5,-6)rotate(90)"><text x="-142.13000000000002" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">habitat: closed to open | present</text></g></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g><g class="toyplot-mark-Text" id="tf2e1c8d1386d4784bad49832f2f19485"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(600.0,20.0)"><text x="-149.5455" y="3.3214999999999995" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:13.0px;font-weight:bold;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Generating: black squares; fitted: orange circles</text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "tb60fa7a321a04ae8a52920768e3edbad";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "te4d1bd5bfc814a6fa96e59e2ad93a4d8";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t2ac29f05c87541fcab8992ab6ca82e2a","data","plot data",["x", "y0"],[[0.15, 2.483958192826994e-09], [7.0, 7.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t353c5f6440b543328eb3803771753684","data","plot data",["x", "y0"],[[0.15, 0.13827647821941114], [6.0, 6.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t17520efa81064b88affe1d2fbf55793c","data","plot data",["x", "y0"],[[1.2, 2.93299965553503], [5.0, 5.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t00b6cedaa26d4bf4b263d803d8a38b1e","data","plot data",["x", "y0"],[[1.2, 2113.058139184097], [4.0, 4.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t9d156f4ad2f74fbd885fbf47005d8557","data","plot data",["x", "y0"],[[1.2, 0.5981765001651915], [3.0, 3.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tcea26fdedc6b4ddcab33d519e14108a2","data","plot data",["x", "y0"],[[1.2, 1.7270583770135406], [2.0, 2.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t1051c4d040d448c6a98b763eb14d5bc9","data","plot data",["x", "y0"],[[0.15, 604.3899480830567], [1.0, 1.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tc41677bba8c74038bf8e24fa83444e45","data","plot data",["x", "y0"],[[0.15, 2.4839543655028772e-09], [0.0, 0.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t6a24759196404075a33a13a646365940","data","point",["x", "y0"],[[0.15, 0.15, 1.2, 1.2, 1.2, 1.2, 0.15, 0.15], [7.0, 6.0, 5.0, 4.0, 3.0, 2.0, 1.0, 0.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t8118ff6445df4fa7b6c8ae00f658f6b5","data","point",["x", "y0"],[[2.483958192826994e-09, 0.13827647821941114, 2.93299965553503, 2113.058139184097, 0.5981765001651915, 1.7270583770135406, 604.3899480830567, 2.4839543655028772e-09], [7.0, 6.0, 5.0, 4.0, 3.0, 2.0, 1.0, 0.0]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t6abc0185ccb148e9b979dabf617cebf1",[{"domain": {"bounds": {"max": 1e-09, "min": -Infinity}, "max": 1e-09, "min": -9999.999999998}, "range": {"bounds": {"max": 0.0, "min": -Infinity}, "max": 0.0, "min": -525.0}, "scale": "linear"}, {"domain": {"bounds": {"max": Infinity, "min": 1e-09}, "max": 10000.0, "min": 1e-09}, "range": {"bounds": {"max": Infinity, "min": 0.0}, "max": 525.0, "min": 0.0}, "scale": ["log", 10]}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"te9441876aa524027935ab9017d666c31",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 7.5, "min": -0.5}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 280.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



```python
joint_labels = [' / '.join(state) for state in dependent.compound_states]
fitted_q = pd.DataFrame(dependent.qmatrix, index=joint_labels, columns=joint_labels)
fitted_q.map('{:.3g}'.format)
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
      <th>absent / open</th>
      <th>absent / closed</th>
      <th>present / open</th>
      <th>present / closed</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>absent / open</th>
      <td>-0.138</td>
      <td>2.48e-09</td>
      <td>0.138</td>
      <td>0</td>
    </tr>
    <tr>
      <th>absent / closed</th>
      <td>2.93</td>
      <td>-2.12e+03</td>
      <td>0</td>
      <td>2.11e+03</td>
    </tr>
    <tr>
      <th>present / open</th>
      <td>0.598</td>
      <td>0</td>
      <td>-2.33</td>
      <td>1.73</td>
    </tr>
    <tr>
      <th>present / closed</th>
      <td>0</td>
      <td>604</td>
      <td>2.48e-09</td>
      <td>-604</td>
    </tr>
  </tbody>
</table>
</div>




```python
exit_rates = -np.diag(dependent.qmatrix)
waiting = np.divide(1.0, exit_rates, out=np.full(4, np.inf), where=exit_rates > 0)
pd.DataFrame({'total exit rate': exit_rates,
              'mean time to next event': waiting}, index=joint_labels)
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
      <th>total exit rate</th>
      <th>mean time to next event</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>absent / open</th>
      <td>0.138276</td>
      <td>7.231888</td>
    </tr>
    <tr>
      <th>absent / closed</th>
      <td>2115.991139</td>
      <td>0.000473</td>
    </tr>
    <tr>
      <th>present / open</th>
      <td>2.325235</td>
      <td>0.430064</td>
    </tr>
    <tr>
      <th>present / closed</th>
      <td>604.389948</td>
      <td>0.001655</td>
    </tr>
  </tbody>
</table>
</div>



The fitted defence gain rate in closed habitat is over 2,000 per time unit, even though its generating rate was 1.2. The corresponding loss rate is also hundreds per unit. The rate plot makes this poor parameter recovery visible despite clear AIC support for dependence. Keeping the original seeds exposes this limitation rather than selecting an unusually well-behaved example.

A very large fitted rate does not imply that we observed many transitions. Node observations omit the histories within branches, and rapidly changing processes can approach similar endpoint probabilities over a wide range of rates. Rare or absent combinations can leave their outgoing rates poorly informed. This first implementation reports optimization and boundary diagnostics, but does not provide transition-rate standard errors or integrate parameter uncertainty. Avoid turning an extreme point estimate into a precise biological timescale.

## Reconstruct from the fitted rates

The [correlated-character reconstruction tutorial](pcm-asr-discrete-correlated.md) explains joint and marginal probabilities with separate trees, a root table, and partially missing observations. Reuse the fitted model to obtain both summaries:


```python
reconstruction = tree.pcm.infer_ancestral_states_discrete_correlated_ctmc(
    observed, model_fit=dependent,
)
reconstruction["joint_posterior"].tail()
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead tr th {
        text-align: left;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr>
      <th>defence</th>
      <th colspan="2" halign="left">absent</th>
      <th colspan="2" halign="left">present</th>
    </tr>
    <tr>
      <th>habitat</th>
      <th>open</th>
      <th>closed</th>
      <th>open</th>
      <th>closed</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>90</th>
      <td>0.581405</td>
      <td>0.081970</td>
      <td>0.049661</td>
      <td>0.286963</td>
    </tr>
    <tr>
      <th>91</th>
      <td>0.553570</td>
      <td>0.087815</td>
      <td>0.051241</td>
      <td>0.307375</td>
    </tr>
    <tr>
      <th>92</th>
      <td>0.487516</td>
      <td>0.098067</td>
      <td>0.071203</td>
      <td>0.343214</td>
    </tr>
    <tr>
      <th>93</th>
      <td>0.378569</td>
      <td>0.110331</td>
      <td>0.125308</td>
      <td>0.385791</td>
    </tr>
    <tr>
      <th>94</th>
      <td>0.100311</td>
      <td>0.302285</td>
      <td>0.295106</td>
      <td>0.302298</td>
    </tr>
  </tbody>
</table>
</div>



## A smaller demonstration: independent evolution

Here defence gain and loss are 0.7 and 0.5 in either habitat; habitat changes are 0.6 and 0.4 regardless of defence. The rate matrix must satisfy these equalities when `model='independent'` is supplied to the simulator. A matrix that violates them raises an error instead of silently choosing one of the conflicting values.

This smaller dataset has 32 tips. We again draw the observations before comparing models. Even under independence, some tip patterns can look associated through shared ancestry and sampling. Model comparison is therefore about evidence from this realization, not a visual guarantee that independent data will always select the simpler model.


```python
null_tree = toytree.rtree.unittree(32, treeheight=3, seed=711)
null_params = np.array([
    [0, 0.6, 0.7, 0],
    [0.4, 0, 0, 0.7],
    [0.5, 0, 0, 0.6],
    [0, 0.5, 0.4, 0],
])
null_data = null_tree.pcm.simulate_discrete_correlated_trait(
    model='independent', params=null_params, names=names, state_labels=state_labels,
    root_prior=root_prior, tips_only=True, seed=712)
canvas, axes, mark = null_tree.draw(width=820, height=390, layout='d',
    tip_labels=False, scale_bar=True, label='A realization of independent evolution')
for offset, name in [(12, 'defence'), (36, 'habitat')]:
    null_tree.annotate.add_tip_tiles(axes, offset=offset, depth=18,
        color=[colors[state_labels[name].index(value)] for value in null_data[name]])
    axes.text(0, 0, name, style={
        'fill': 'black', 'text-anchor': 'end', 'baseline-shift': -(offset + 9),
        '-toyplot-anchor-shift': -15});
```


<div class="toyplot" id="te8d3ff905e084111b00ba845eed9a522" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="390.0px" viewBox="0 0 820.0 390.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tcea43a83468042c58b07914b6b6b2174"><g class="toyplot-coordinates-Cartesian" id="tf9058232430b434c90bc6ad687ca712d"><clipPath id="te09e54209d424514947da13c93fa4526"><rect x="91.67366598031106" y="50.0" width="720.0" height="290.0"></rect></clipPath><g clip-path="url(#te09e54209d424514947da13c93fa4526)"></g><g class="toyplot-coordinates-Axis" id="t541881d9734242be909151f84f969dab" transform="translate(91.67366598031106,340.0)rotate(-90.0)"><line x1="53.701104110785366" y1="0" x2="289.0055351090595" y2="0" style=""></line><g><line x1="53.701104110785366" y1="0" x2="53.701104110785366" y2="5.0" style=""></line><line x1="132.1359144435434" y1="0" x2="132.1359144435434" y2="5.0" style=""></line><line x1="210.5707247763015" y1="0" x2="210.5707247763015" y2="5.0" style=""></line><line x1="289.0055351090595" y1="0" x2="289.0055351090595" y2="5.0" style=""></line></g><g><g transform="translate(53.701104110785366,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(132.1359144435434,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(210.5707247763015,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(289.0055351090595,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t95d0699ad87d47bbaf0f0d7f9363a492"><clipPath id="t8cbf8829aac8421aa9ae7b1368c60855"><rect x="35.0" y="35.0" width="750.0" height="320.0"></rect></clipPath><g clip-path="url(#t8cbf8829aac8421aa9ae7b1368c60855)"><g class="toytree-Annotation-TipTiles" id="t510ef6aef94f4987913d8d5f01684409" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 97.16055 298.2989 L 118.18678 298.2989 L 118.18678 316.2989 L 97.16055 316.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 118.18678 298.2989 L 139.21302 298.2989 L 139.21302 316.2989 L 118.18678 316.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 139.21302 298.2989 L 160.23925 298.2989 L 160.23925 316.2989 L 139.21302 316.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 160.23925 298.2989 L 181.26548 298.2989 L 181.26548 316.2989 L 160.23925 316.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 181.26548 298.2989 L 202.29171 298.2989 L 202.29171 316.2989 L 181.26548 316.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 202.29171 298.2989 L 223.31795 298.2989 L 223.31795 316.2989 L 202.29171 316.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 223.31795 298.2989 L 244.34418 298.2989 L 244.34418 316.2989 L 223.31795 316.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 244.34418 298.2989 L 265.37041 298.2989 L 265.37041 316.2989 L 244.34418 316.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 265.37041 298.2989 L 286.39665 298.2989 L 286.39665 316.2989 L 265.37041 316.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 286.39665 298.2989 L 307.42288 298.2989 L 307.42288 316.2989 L 286.39665 316.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 307.42288 298.2989 L 328.44911 298.2989 L 328.44911 316.2989 L 307.42288 316.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 328.44911 298.2989 L 349.47534 298.2989 L 349.47534 316.2989 L 328.44911 316.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 349.47534 298.2989 L 370.50158 298.2989 L 370.50158 316.2989 L 349.47534 316.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 370.50158 298.2989 L 391.52781 298.2989 L 391.52781 316.2989 L 370.50158 316.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 391.52781 298.2989 L 412.55404 298.2989 L 412.55404 316.2989 L 391.52781 316.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 412.55404 298.2989 L 433.58027 298.2989 L 433.58027 316.2989 L 412.55404 316.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 433.58027 298.2989 L 454.60651 298.2989 L 454.60651 316.2989 L 433.58027 316.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 454.60651 298.2989 L 475.63274 298.2989 L 475.63274 316.2989 L 454.60651 316.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 475.63274 298.2989 L 496.65897 298.2989 L 496.65897 316.2989 L 475.63274 316.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 496.65897 298.2989 L 517.68521 298.2989 L 517.68521 316.2989 L 496.65897 316.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 517.68521 298.2989 L 538.71144 298.2989 L 538.71144 316.2989 L 517.68521 316.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 538.71144 298.2989 L 559.73767 298.2989 L 559.73767 316.2989 L 538.71144 316.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 559.73767 298.2989 L 580.7639 298.2989 L 580.7639 316.2989 L 559.73767 316.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 580.7639 298.2989 L 601.79014 298.2989 L 601.79014 316.2989 L 580.7639 316.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 601.79014 298.2989 L 622.81637 298.2989 L 622.81637 316.2989 L 601.79014 316.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 622.81637 298.2989 L 643.8426 298.2989 L 643.8426 316.2989 L 622.81637 316.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 643.8426 298.2989 L 664.86884 298.2989 L 664.86884 316.2989 L 643.8426 316.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 664.86884 298.2989 L 685.89507 298.2989 L 685.89507 316.2989 L 664.86884 316.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 685.89507 298.2989 L 706.9213 298.2989 L 706.9213 316.2989 L 685.89507 316.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 706.9213 298.2989 L 727.94753 298.2989 L 727.94753 316.2989 L 706.9213 316.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 727.94753 298.2989 L 748.97377 298.2989 L 748.97377 316.2989 L 727.94753 316.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 748.97377 298.2989 L 770 298.2989 L 770 316.2989 L 748.97377 316.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-Annotation-TipTiles" id="t6d248f769a634321b647a8d3965861b2" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 97.16055 322.2989 L 118.18678 322.2989 L 118.18678 340.2989 L 97.16055 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 118.18678 322.2989 L 139.21302 322.2989 L 139.21302 340.2989 L 118.18678 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 139.21302 322.2989 L 160.23925 322.2989 L 160.23925 340.2989 L 139.21302 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 160.23925 322.2989 L 181.26548 322.2989 L 181.26548 340.2989 L 160.23925 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 181.26548 322.2989 L 202.29171 322.2989 L 202.29171 340.2989 L 181.26548 340.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 202.29171 322.2989 L 223.31795 322.2989 L 223.31795 340.2989 L 202.29171 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 223.31795 322.2989 L 244.34418 322.2989 L 244.34418 340.2989 L 223.31795 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 244.34418 322.2989 L 265.37041 322.2989 L 265.37041 340.2989 L 244.34418 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 265.37041 322.2989 L 286.39665 322.2989 L 286.39665 340.2989 L 265.37041 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 286.39665 322.2989 L 307.42288 322.2989 L 307.42288 340.2989 L 286.39665 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 307.42288 322.2989 L 328.44911 322.2989 L 328.44911 340.2989 L 307.42288 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 328.44911 322.2989 L 349.47534 322.2989 L 349.47534 340.2989 L 328.44911 340.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 349.47534 322.2989 L 370.50158 322.2989 L 370.50158 340.2989 L 349.47534 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 370.50158 322.2989 L 391.52781 322.2989 L 391.52781 340.2989 L 370.50158 340.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 391.52781 322.2989 L 412.55404 322.2989 L 412.55404 340.2989 L 391.52781 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 412.55404 322.2989 L 433.58027 322.2989 L 433.58027 340.2989 L 412.55404 340.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 433.58027 322.2989 L 454.60651 322.2989 L 454.60651 340.2989 L 433.58027 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 454.60651 322.2989 L 475.63274 322.2989 L 475.63274 340.2989 L 454.60651 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 475.63274 322.2989 L 496.65897 322.2989 L 496.65897 340.2989 L 475.63274 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 496.65897 322.2989 L 517.68521 322.2989 L 517.68521 340.2989 L 496.65897 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 517.68521 322.2989 L 538.71144 322.2989 L 538.71144 340.2989 L 517.68521 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 538.71144 322.2989 L 559.73767 322.2989 L 559.73767 340.2989 L 538.71144 340.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 559.73767 322.2989 L 580.7639 322.2989 L 580.7639 340.2989 L 559.73767 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 580.7639 322.2989 L 601.79014 322.2989 L 601.79014 340.2989 L 580.7639 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 601.79014 322.2989 L 622.81637 322.2989 L 622.81637 340.2989 L 601.79014 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 622.81637 322.2989 L 643.8426 322.2989 L 643.8426 340.2989 L 622.81637 340.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 643.8426 322.2989 L 664.86884 322.2989 L 664.86884 340.2989 L 643.8426 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 664.86884 322.2989 L 685.89507 322.2989 L 685.89507 340.2989 L 664.86884 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 685.89507 322.2989 L 706.9213 322.2989 L 706.9213 340.2989 L 685.89507 340.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 706.9213 322.2989 L 727.94753 322.2989 L 727.94753 340.2989 L 706.9213 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 727.94753 322.2989 L 748.97377 322.2989 L 748.97377 340.2989 L 727.94753 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 748.97377 322.2989 L 770 322.2989 L 770 340.2989 L 748.97377 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="t57fb7531fdeb4d2697a31f86d20e19ba"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 118.2 155.6 L 107.7 155.6 L 107.7 286.3" id="32,0" style=""></path><path d="M 118.2 155.6 L 128.7 155.6 L 128.7 286.3" id="32,1" style=""></path><path d="M 160.2 155.6 L 149.7 155.6 L 149.7 286.3" id="33,2" style=""></path><path d="M 160.2 155.6 L 170.8 155.6 L 170.8 286.3" id="33,3" style=""></path><path d="M 207.5 207.9 L 191.8 207.9 L 191.8 286.3" id="36,4" style=""></path><path d="M 223.3 234.0 L 212.8 234.0 L 212.8 286.3" id="35,5" style=""></path><path d="M 223.3 234.0 L 233.8 234.0 L 233.8 286.3" id="35,6" style=""></path><path d="M 270.6 207.9 L 254.9 207.9 L 254.9 286.3" id="38,7" style=""></path><path d="M 286.4 234.0 L 275.9 234.0 L 275.9 286.3" id="37,8" style=""></path><path d="M 286.4 234.0 L 296.9 234.0 L 296.9 286.3" id="37,9" style=""></path><path d="M 278.5 155.6 L 317.9 155.6 L 317.9 286.3" id="40,10" style=""></path><path d="M 349.5 181.7 L 339.0 181.7 L 339.0 286.3" id="41,11" style=""></path><path d="M 349.5 181.7 L 360.0 181.7 L 360.0 286.3" id="41,12" style=""></path><path d="M 391.5 181.7 L 381.0 181.7 L 381.0 286.3" id="42,13" style=""></path><path d="M 391.5 181.7 L 402.0 181.7 L 402.0 286.3" id="42,14" style=""></path><path d="M 468.1 103.3 L 423.1 103.3 L 423.1 286.3" id="55,15" style=""></path><path d="M 513.1 129.4 L 444.1 129.4 L 444.1 286.3" id="54,16" style=""></path><path d="M 475.6 260.2 L 465.1 260.2 L 465.1 286.3" id="46,17" style=""></path><path d="M 475.6 260.2 L 486.1 260.2 L 486.1 286.3" id="46,18" style=""></path><path d="M 517.7 260.2 L 507.2 260.2 L 507.2 286.3" id="47,19" style=""></path><path d="M 517.7 260.2 L 528.2 260.2 L 528.2 286.3" id="47,20" style=""></path><path d="M 522.9 207.9 L 549.2 207.9 L 549.2 286.3" id="49,21" style=""></path><path d="M 546.6 181.7 L 570.3 181.7 L 570.3 286.3" id="50,22" style=""></path><path d="M 601.8 207.9 L 591.3 207.9 L 591.3 286.3" id="51,23" style=""></path><path d="M 601.8 207.9 L 612.3 207.9 L 612.3 286.3" id="51,24" style=""></path><path d="M 617.6 181.7 L 633.3 181.7 L 633.3 286.3" id="52,25" style=""></path><path d="M 664.9 129.4 L 654.4 129.4 L 654.4 286.3" id="57,26" style=""></path><path d="M 664.9 129.4 L 675.4 129.4 L 675.4 286.3" id="57,27" style=""></path><path d="M 680.6 103.3 L 696.4 103.3 L 696.4 286.3" id="58,28" style=""></path><path d="M 733.2 103.3 L 717.4 103.3 L 717.4 286.3" id="60,29" style=""></path><path d="M 749.0 129.4 L 738.5 129.4 L 738.5 286.3" id="59,30" style=""></path><path d="M 749.0 129.4 L 759.5 129.4 L 759.5 286.3" id="59,31" style=""></path><path d="M 139.2 129.4 L 118.2 129.4 L 118.2 155.6" id="34,32" style=""></path><path d="M 139.2 129.4 L 160.2 129.4 L 160.2 155.6" id="34,33" style=""></path><path d="M 231.9 103.3 L 139.2 103.3 L 139.2 129.4" id="45,34" style=""></path><path d="M 207.5 207.9 L 223.3 207.9 L 223.3 234.0" id="36,35" style=""></path><path d="M 239.1 181.7 L 207.5 181.7 L 207.5 207.9" id="39,36" style=""></path><path d="M 270.6 207.9 L 286.4 207.9 L 286.4 234.0" id="38,37" style=""></path><path d="M 239.1 181.7 L 270.6 181.7 L 270.6 207.9" id="39,38" style=""></path><path d="M 278.5 155.6 L 239.1 155.6 L 239.1 181.7" id="40,39" style=""></path><path d="M 324.5 129.4 L 278.5 129.4 L 278.5 155.6" id="44,40" style=""></path><path d="M 370.5 155.6 L 349.5 155.6 L 349.5 181.7" id="43,41" style=""></path><path d="M 370.5 155.6 L 391.5 155.6 L 391.5 181.7" id="43,42" style=""></path><path d="M 324.5 129.4 L 370.5 129.4 L 370.5 155.6" id="44,43" style=""></path><path d="M 231.9 103.3 L 324.5 103.3 L 324.5 129.4" id="45,44" style=""></path><path d="M 350.0 77.1 L 231.9 77.1 L 231.9 103.3" id="56,45" style=""></path><path d="M 496.7 234.0 L 475.6 234.0 L 475.6 260.2" id="48,46" style=""></path><path d="M 496.7 234.0 L 517.7 234.0 L 517.7 260.2" id="48,47" style=""></path><path d="M 522.9 207.9 L 496.7 207.9 L 496.7 234.0" id="49,48" style=""></path><path d="M 546.6 181.7 L 522.9 181.7 L 522.9 207.9" id="50,49" style=""></path><path d="M 582.1 155.6 L 546.6 155.6 L 546.6 181.7" id="53,50" style=""></path><path d="M 617.6 181.7 L 601.8 181.7 L 601.8 207.9" id="52,51" style=""></path><path d="M 582.1 155.6 L 617.6 155.6 L 617.6 181.7" id="53,52" style=""></path><path d="M 513.1 129.4 L 582.1 129.4 L 582.1 155.6" id="54,53" style=""></path><path d="M 468.1 103.3 L 513.1 103.3 L 513.1 129.4" id="55,54" style=""></path><path d="M 350.0 77.1 L 468.1 77.1 L 468.1 103.3" id="56,55" style=""></path><path d="M 528.4 51.0 L 350.0 51.0 L 350.0 77.1" id="62,56" style=""></path><path d="M 680.6 103.3 L 664.9 103.3 L 664.9 129.4" id="58,57" style=""></path><path d="M 706.9 77.1 L 680.6 77.1 L 680.6 103.3" id="61,58" style=""></path><path d="M 733.2 103.3 L 749.0 103.3 L 749.0 129.4" id="60,59" style=""></path><path d="M 706.9 77.1 L 733.2 77.1 L 733.2 103.3" id="61,60" style=""></path><path d="M 528.4 51.0 L 706.9 51.0 L 706.9 77.1" id="62,61" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g></g><g class="toyplot-mark-Text" id="t3884f0ac951b47338a0c474593998e5f"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(107.67366598031106,286.29889588921463)"><text x="-57.696000000000005" y="24.066" style="fill:rgb(0%,0%,0%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">defence</text></g></g></g><g class="toyplot-mark-Text" id="ta64b84be563e4bfda4451463ad45bba8"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(107.67366598031106,286.29889588921463)"><text x="-51.024" y="48.066" style="fill:rgb(0%,0%,0%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">habitat</text></g></g></g></g><g transform="translate(410.0,42.0)"><text x="-126.798" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">A realization of independent evolution</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tcea43a83468042c58b07914b6b6b2174";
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
        })(modules["toyplot.coordinates.Axis"],"t541881d9734242be909151f84f969dab",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0126788716224526, "min": -0.6846590676124484}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 290.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



```python
null_fits = [null_tree.pcm.fit_discrete_correlated_ctmc(
    null_data, model=model, state_labels=state_labels, root_prior=root_prior,
    nstarts=10, seed=713) for model in ['independent', 'dependent']]
null_comparison = toytree.pcm.aic_table(null_fits, nobs=null_tree.ntips)
null_comparison[['model', 'loglik', 'k', 'dAIC', 'weight_AIC', 'converged']]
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
      <th>dAIC</th>
      <th>weight_AIC</th>
      <th>converged</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>independent</td>
      <td>-37.729973</td>
      <td>4</td>
      <td>0.000000</td>
      <td>0.971451</td>
      <td>True</td>
    </tr>
    <tr>
      <th>1</th>
      <td>dependent</td>
      <td>-37.257133</td>
      <td>8</td>
      <td>7.054319</td>
      <td>0.028549</td>
      <td>True</td>
    </tr>
  </tbody>
</table>
</div>



Here the independent model has an AIC advantage of about 7.05, and an AIC weight of about 0.971 within the two-model comparison. The dependent model increases the likelihood only slightly, so its four additional rates are not supported by this realization.

An independent Q factors into two separate binary processes **only when the root prior also factors**. Our uniform prior is the product of two uniform component priors. A prior concentrated on absent/open and present/closed would introduce root association even with independent transitions. Such a prior can be appropriate for a specific hypothesis, but then comparison with two separately fitted binary likelihoods must preserve that same root convention.

A likelihood-ratio statistic is another possible comparison, but a routine chi-squared approximation can be unreliable with sparse combinations, rates near zero or weakly identified parameters. The validation study uses a parametric-bootstrap pilot: simulate under the fitted independent model, refit both candidates with the same controls, and compare the observed likelihood ratio to the simulated ratios. The pilot and its limitations are described below. A public bootstrap-testing wrapper is not part of this first release.

The [ancestral tutorial](pcm-asr-discrete-correlated.md) demonstrates a partially missing character while retaining the observed component.

## A smaller demonstration: an irreversible hypothesis

A biological hypothesis may forbid loss of defence once acquired, while permitting habitat change in either direction. Such an exact zero is a structural constraint, not an extremely small estimated rate. `fixed_rates` uses `NaN` for free entries and nonnegative numbers for fixed direct rates; diagonal entries are ignored. In the independent model, fixing one member of an equality group fixes that entire group. Conflicting values for tied rates raise an error.

Below we evaluate the hypothesis against the main observed dataset, which was generated with reversals. The two loss transitions—present/open → absent/open and present/closed → absent/closed—are fixed to zero, leaving six free rates in the dependent model. This is an irreversible transition model. It does **not** impose the stricter Dollo condition of at most one origin of a complex trait across the entire tree: multiple gains remain possible in different lineages.


```python
fixed = np.full((4, 4), np.nan)
fixed[2, 0] = 0.0
fixed[3, 1] = 0.0
irreversible = tree.pcm.fit_discrete_correlated_ctmc(
    observed, model='dependent', state_labels=state_labels, fixed_rates=fixed,
    root_prior=root_prior, nstarts=10, seed=721)
pd.Series({'free rates': irreversible.nparams,
           'log likelihood': irreversible.log_likelihood,
           'loss in open': irreversible.qmatrix[2, 0],
           'loss in closed': irreversible.qmatrix[3, 1],
           'converged': irreversible.converged,
           'boundary': irreversible.boundary})
```

    /home/deren/miniconda3/envs/toytree-dev/lib/python3.12/site-packages/scipy/optimize/_numdiff.py:592: RuntimeWarning: invalid value encountered in subtract
      df = fun(x1) - f0





    free rates                6
    log likelihood   -36.386239
    loss in open            0.0
    loss in closed          0.0
    converged              True
    boundary               True
    dtype: object



Fixed zero rates can make some observations impossible, especially with a fixed root state or zero-length branches. The likelihood then remains negative infinity; it is not repaired by clipping probabilities. Zero-length branches preserve states exactly. Negative or nonfinite branch lengths are rejected. An all-zero tree can be evaluated at fixed rates, but provides no information for estimating transition rates.

## What has been validated?

The implementation is checked at two distinct levels. **Numerical correctness** asks whether a specified model has the right likelihood and conditional probabilities. **Empirical recovery** asks what can be learned from finite datasets after estimating that model. Exact calculations do not establish good rate recovery in every biological setting.

Independent small-tree tests explicitly enumerate ancestral joint states, compare independent-process likelihood factorization, check partial observations and fixed zeros, and exercise balanced, asymmetric, multifurcating and zero-branch trees. Large-polytomy tests protect scaled pruning against likelihood underflow; a log-domain fallback retains positive state contributions that would otherwise underflow. Simulator tests check the allowed transition structure, deterministic random streams, state order and branch rescaling.

Twenty-four stored **phytools 2.4.4** reference cases use `fitPagel` and `ancr.fitMk` ([Revell, 2024](#references)). They span three tree shapes, two branch scales, independent/dependent models and uniform/nonuniform root priors. ToyTree reevaluates the R-fitted Q, rather than claiming that different optimizers always find identical parameter estimates. Likelihoods and separately calculated internal joint probabilities agree within 1e-8 when Q, root treatment and state order match. These comparisons support numerical agreement with R; they do not establish that ToyTree has better estimation accuracy or runtime.

<!-- CORRELATED_STUDY_RESULTS -->

The completed confirmation study contains **256 independently generated datasets with 64 tips**: 64 for each of the four generating processes below. Each condition includes balanced, asymmetric, star and non-ultrametric trees, branch units rescaled by 0.01, 1 or 100, and a fixed pattern in which every eleventh tip lacks the second character. The study fits both candidates with three starts and retries both with ten starts when convergence or the nesting check fails. The same rule applies to observed and bootstrap datasets.

There were **no task errors, and 255 of 256 observed model comparisons converged**. A boundary flag means that at least one candidate reached a numerical search endpoint; it does not establish that the corresponding biological rate is exactly zero. The one unresolved observed comparison remains in the report and is excluded from the denominator of valid AIC comparisons.

| Generating process | Converged pairs | A boundary in either fit | Dependent AIC wins |
| --- | ---: | ---: | ---: |
| Independent | 64/64 | 16/64 | 3/64 |
| Dependent | 63/64 | 28/64 | 42/63 |
| Independent, rare | 64/64 | 33/64 | 3/64 |
| Dependent, rare | 64/64 | 33/64 | 36/64 |


Convergence is not the same as informative rate estimation. The stored recovery results include large errors rather than trimming extreme estimates. For example, in the dependent rare-state condition, the standardized generating rate from joint state `(1, 0)` to `(0, 0)` is 0.8, but its fitted median is 15.39 and RMSE is about 30,784. These are rates after returning to the study's reference branch units. Many tips do not necessarily supply many independent observations of every transition, and a converged local search does not prove a unique global optimum. Inspect starts, endpoints and biologically defensible constraints before interpreting a large conditional rate as a precise mechanism.

### Does the richer model improve ancestral probabilities?

The figure compares the two fitted reconstructions with an **oracle using the known generating Q and root prior**. The oracle is available only because this is a simulation study. It is a reference for what the same observations contain when evolutionary parameters are known, not another model that an empirical analysis could select.

The Brier score sums squared differences between the four joint-state probabilities and the simulated true state; lower values are better. Each plotted value averages over 3,040 internal nodes in one generating condition. These nodes are correlated within trees. The report also gives equally weighted dataset summaries, so the star trees, which contribute only one ancestor each, can receive the same weight as other trees. Neither weighting supplies independent node-level replicates or a confidence interval.



```python
# Recorded confirmation results; this cell does not repeat the study fits.
# Full-precision values and source fingerprints are linked below.
recovery = pd.DataFrame(
    {
        'Known generating Q': [0.158764, 0.082019, 0.074525, 0.086995],
        'Independent fit': [0.316809, 0.237502, 0.200541, 0.213488],
        'Dependent fit': [0.416555, 0.251798, 0.223391, 0.207191],
    },
    index=[
        'Independent', 'Dependent',
        'Independent, rare', 'Dependent, rare',
    ],
)
canvas = toyplot.Canvas(width=680, height=310)
axes = canvas.cartesian(
    bounds=(165, 650, 65, 245),
    xlabel='Mean joint-state Brier score (lower is better)',
)
positions = np.arange(len(recovery))[::-1]
series = [
    ('Known generating Q', '#292724', 0.14, 's', 235),
    ('Independent fit', '#377eb8', 0.0, 'o', 400),
    ('Dependent fit', '#e07b39', -0.14, 'o', 555),
]
for label, color, offset, marker, legend_x in series:
    axes.scatterplot(
        recovery[label], positions + offset,
        color=color, marker=marker, size=7,
    )
    canvas.text(legend_x, 30, label,
        style={'fill': color, 'font-size': '11px', 'font-weight': 'bold'})
axes.y.ticks.locator = toyplot.locator.Explicit(positions, recovery.index)
axes.y.ticks.labels.style = {'font-size': '11px'}
axes.y.ticks.labels.angle = -90
axes.y.spine.show = False
axes.x.domain.min = 0
axes.x.domain.max = 0.5
axes.y.domain.min = -0.45
axes.y.domain.max = 3.45;

```


<div class="toyplot" id="t8d34ebee592f46da9912ec476dc6c7b5" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="680.0px" height="310.0px" viewBox="0 0 680.0 310.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t18f577e4acef4c96a3b5107065723b73"><g class="toyplot-coordinates-Cartesian" id="tad08a7ddcb804b0c9c3f9eaea6bb2cb5"><clipPath id="t03949e9317604869bc9f84b320216a55"><rect x="155.0" y="55.0" width="505.0" height="200.0"></rect></clipPath><g clip-path="url(#t03949e9317604869bc9f84b320216a55)"><g class="toyplot-mark-Point" id="t1b77b7c54bf141c6a7a12a4bcd493b61"><g class="toyplot-Series"><g style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(319.00108, 79.30769230769232)"><rect x="-3.5" y="-3.5" width="7.0" height="7.0"></rect></g><g style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(244.55843, 125.46153846153845)"><rect x="-3.5" y="-3.5" width="7.0" height="7.0"></rect></g><g style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(237.28924999999998, 171.6153846153846)"><rect x="-3.5" y="-3.5" width="7.0" height="7.0"></rect></g><g style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(249.38515, 217.76923076923077)"><rect x="-3.5" y="-3.5" width="7.0" height="7.0"></rect></g></g></g><g class="toyplot-mark-Point" id="t4b591ec2401643bda604d5e763acb2d5"><g class="toyplot-Series"><g style="fill:rgb(21.6%,49.4%,72.2%);fill-opacity:1.0;opacity:1.0;stroke:rgb(21.6%,49.4%,72.2%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(472.30473, 85.76923076923077)"><circle r="3.5"></circle></g><g style="fill:rgb(21.6%,49.4%,72.2%);fill-opacity:1.0;opacity:1.0;stroke:rgb(21.6%,49.4%,72.2%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(395.37694, 131.92307692307693)"><circle r="3.5"></circle></g><g style="fill:rgb(21.6%,49.4%,72.2%);fill-opacity:1.0;opacity:1.0;stroke:rgb(21.6%,49.4%,72.2%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(359.52477, 178.07692307692307)"><circle r="3.5"></circle></g><g style="fill:rgb(21.6%,49.4%,72.2%);fill-opacity:1.0;opacity:1.0;stroke:rgb(21.6%,49.4%,72.2%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(372.08335999999997, 224.23076923076923)"><circle r="3.5"></circle></g></g></g><g class="toyplot-mark-Point" id="td0bc0e9ebd1b40d7b63a82c4471ea791"><g class="toyplot-Series"><g style="fill:rgb(87.8%,48.2%,22.4%);fill-opacity:1.0;opacity:1.0;stroke:rgb(87.8%,48.2%,22.4%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(569.05835, 92.23076923076923)"><circle r="3.5"></circle></g><g style="fill:rgb(87.8%,48.2%,22.4%);fill-opacity:1.0;opacity:1.0;stroke:rgb(87.8%,48.2%,22.4%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(409.24406, 138.3846153846154)"><circle r="3.5"></circle></g><g style="fill:rgb(87.8%,48.2%,22.4%);fill-opacity:1.0;opacity:1.0;stroke:rgb(87.8%,48.2%,22.4%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(381.68926999999996, 184.53846153846158)"><circle r="3.5"></circle></g><g style="fill:rgb(87.8%,48.2%,22.4%);fill-opacity:1.0;opacity:1.0;stroke:rgb(87.8%,48.2%,22.4%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(365.97527, 230.6923076923077)"><circle r="3.5"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="t1dd79a66c6bc4328b6f47982dc5e46b5" transform="translate(165.0,245.0)translate(0,10.0)"><line x1="72.28925" y1="0" x2="404.05835" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.0</text></g><g transform="translate(97.0,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(194.0,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(291.00000000000006,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.3</text></g><g transform="translate(388.0,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.4</text></g><g transform="translate(485.0,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g></g><g transform="translate(242.5,22)"><text x="-125.36400000000002" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Mean joint-state Brier score (lower is better)</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="tc341df8e25944e75a58e648d946cb1af" transform="translate(165.0,245.0)rotate(-90.0)translate(0,-10.0)"><g><g transform="translate(159.23076923076923,-6)rotate(90)"><text x="-61.160000000000004" y="2.8104999999999993" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:11.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">Independent</text></g><g transform="translate(113.07692307692308,-6)rotate(90)"><text x="-53.812000000000005" y="2.8104999999999993" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:11.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">Dependent</text></g><g transform="translate(66.92307692307692,-6)rotate(90)"><text x="-86.834" y="2.8104999999999993" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:11.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">Independent, rare</text></g><g transform="translate(20.769230769230766,-6)rotate(90)"><text x="-79.486" y="2.8104999999999993" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:11.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">Dependent, rare</text></g></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g><g class="toyplot-mark-Text" id="tb827283aac2846c5849894bbc2622691"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(235.0,30.0)"><text x="-53.7845" y="2.8104999999999993" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:11.0px;font-weight:bold;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Known generating Q</text></g></g></g><g class="toyplot-mark-Text" id="t63b206d9b69e46799d440ee5108824ef"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(400.0,30.0)"><text x="-39.4185" y="2.8104999999999993" style="fill:rgb(21.6%,49.4%,72.2%);fill-opacity:1.0;font-family:helvetica;font-size:11.0px;font-weight:bold;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Independent fit</text></g></g></g><g class="toyplot-mark-Text" id="t7d8a9ccbfd794c628b4fbfa90d332e14"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(555.0,30.0)"><text x="-35.139500000000005" y="2.8104999999999993" style="fill:rgb(87.8%,48.2%,22.4%);fill-opacity:1.0;font-family:helvetica;font-size:11.0px;font-weight:bold;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Dependent fit</text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t8d34ebee592f46da9912ec476dc6c7b5";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t18f577e4acef4c96a3b5107065723b73";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t1b77b7c54bf141c6a7a12a4bcd493b61","data","point",["x", "y0"],[[0.158764, 0.082019, 0.074525, 0.086995], [3.14, 2.14, 1.1400000000000001, 0.14]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t4b591ec2401643bda604d5e763acb2d5","data","point",["x", "y0"],[[0.316809, 0.237502, 0.200541, 0.213488], [3.0, 2.0, 1.0, 0.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"td0bc0e9ebd1b40d7b63a82c4471ea791","data","point",["x", "y0"],[[0.416555, 0.251798, 0.223391, 0.207191], [2.86, 1.8599999999999999, 0.86, -0.14]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t1dd79a66c6bc4328b6f47982dc5e46b5",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.5, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 485.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tc341df8e25944e75a58e648d946cb1af",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.45, "min": -0.45}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 180.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The fitted dependent model has a slightly lower node-weighted Brier score only in the dependent rare-state condition: 0.2072 versus 0.2135. Under the other dependent generating process, its Brier score is worse, 0.2518 versus 0.2375, despite frequently winning the AIC comparison. The known-rate reference is substantially better in all four conditions. Thus model support, parameter recovery and ancestral accuracy are separate questions; detecting dependency does not guarantee improved reconstruction after estimating eight rates.

Different scores also emphasize different errors. Under both dependent generating processes, the dependent fit improves joint log loss, which penalizes assigning very little probability to the true state, while its most-probable joint state has a slightly higher misclassification rate. The complete report retains joint and component scores by node depth and tree shape. This study supports neither a universal reconstruction advantage nor a claim of statistical superiority over R. The oracle contrast also does not isolate whether a particular fitting error comes from limited information, model restriction or local optimization.

### How much does the bootstrap pilot establish?

The pilot selected 16 datasets per condition **before fitting** and used 49 bootstrap draws for each, for **3,136 saved comparisons**. Seventy draws remain unresolved after the planned retries. For each dataset the reported lower and upper p-value bounds assign those unresolved draws, respectively, as non-exceedances or exceedances. The finite-simulation correction is `(exceedances + 1) / (49 + 1)`. These bounds express uncertainty from failed fits; **they are not confidence intervals**.

| Generating process | Complete p-values | Unresolved draws | Rejections out of 16 |
| --- | ---: | ---: | ---: |
| Independent | 12/16 | 21/784 | 0–1 |
| Dependent | 11/16 | 9/784 | 11–14 |
| Independent, rare | 5/16 | 33/784 | 2–3 |
| Dependent, rare | 12/16 | 7/784 | 10 |


“Rejections out of 16” uses `p < 0.05` and retains all selected datasets. The lower count includes only cases whose upper p-value bound is below 0.05; the upper count also includes cases whose lower bound is below 0.05. A complete p-value requires every bootstrap comparison to resolve. Consequently a dataset can have an unresolved p-value yet a definite rejection if its whole bound lies below 0.05.

With only 16 datasets per condition and p-values changing in steps of 0.02, this is a limited calibration pilot. In the independent rare-state condition it gives two to three false rejections out of 16. It does **not** establish nominal 5% Type-I error control, precise power, or calibration for arbitrary trees and trait prevalences. The complete-case intervals stored in the report concern only datasets with fully resolved bootstrap fits; they should not replace the all-selected bounds in the table. This is why the page presents the procedure as study evidence rather than offering an unqualified public significance-testing wrapper.

### Reproducing and checking these results

The [confirmation scores](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/results-correlated-confirmation.json), [independent checkpoint audit](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/results-correlated-confirmation-audit.json), and [oracle report](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/results-correlated-confirmation-oracle.json) retain the complete denominators and source fingerprints. The audit checks every task and bootstrap index, null fingerprint, selected optimizer start and probability bound. The separate oracle calculation regenerates every realization, matches saved fitted likelihoods within 8e-14 and reproduces their ancestral probabilities exactly, without refitting.

Confirmation fits were frozen at commit `7e79b68`; the reports retain that provenance. The later subnormal-precision correction was separately checked with independent numerical cases and unchanged final-source quick-study scores. Full integration at `a4c6e07` passed 2,069 tests with six documented skips and no failures. These checks establish the stated numerical and software behavior; they do not remove the statistical limitations above.

The reproducible study stores individual fits, optimizer starts and null-bootstrap checkpoints. Fit and score stages are separate, so scoring saved results does not rerun optimization. See the [validation roadmap and commands](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/README.md) and [correlated study implementation](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/correlated_validation.py). The documented comparisons concern two binary observed characters; more states, more characters, hidden interactions and measurement misclassification require additional models.

## References

- Pagel, M. (1994). Detecting correlated evolution on phylogenies: a general method for the comparative analysis of discrete characters. *Proceedings of the Royal Society B*, **255**, 37–45. [doi:10.1098/rspb.1994.0006](https://doi.org/10.1098/rspb.1994.0006). Origin of the dependent versus independent discrete-character comparison.
- Revell, L. J. (2024). phytools 2.0: an updated R ecosystem for phylogenetic comparative methods (and other things). *PeerJ*, **12**, e16505. [doi:10.7717/peerj.16505](https://doi.org/10.7717/peerj.16505). Software used for the matched reference calculations; see the [`fitPagel` documentation](https://rdrr.io/cran/phytools/man/fitPagel.html) and [`fitMk` documentation](https://rdrr.io/cran/phytools/man/fitMk.html).
- Felsenstein, J. (1981). Evolutionary trees from DNA sequences: a maximum likelihood approach. *Journal of Molecular Evolution*, **17**, 368–376. [doi:10.1007/BF01734359](https://doi.org/10.1007/BF01734359). The pruning principle underlying likelihood calculation over unobserved ancestral states.
