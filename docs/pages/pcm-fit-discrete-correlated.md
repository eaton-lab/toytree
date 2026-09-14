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


```python
import numpy as np
import pandas as pd
import toyplot
import toytree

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
state_names = {'defence': ['absent', 'present'], 'habitat': ['open', 'closed']}
names = tuple(state_names)
params = np.array([
    [0, 0.15, 0.15, 0],
    [1.2, 0, 0, 1.2],
    [1.2, 0, 0, 1.2],
    [0, 0.15, 0.15, 0],
])
root_prior = np.full(4, 0.25)
truth = tree.pcm.simulate_discrete_correlated_trait(
    model='dependent', params=params, names=names, state_names=state_names,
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
    tip_colors = [colors[state_names[name].index(value)] for value in observed[name]]
    tree.annotate.add_tip_tiles(axes, offset=offset, depth=18, color=tip_colors)
    axes.text(0, 0, name, style={
        'fill': 'black', 'text-anchor': 'end', 'baseline-shift': -(offset + 9),
        '-toyplot-anchor-shift': -15});
```


<div class="toyplot" id="t9ab2612e3e0d452b8dc7721c657061e7" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="860.0px" height="440.0px" viewBox="0 0 860.0 440.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t6bf4786e10214483a80579fb303955db"><g class="toyplot-coordinates-Cartesian" id="t8afefb254cd6427fb4971fe8659c6252"><clipPath id="t5dc0f9d50e4a49c49034c9c9d7d85ab2"><rect x="91.67566158201163" y="50.0" width="760.0" height="340.0"></rect></clipPath><g clip-path="url(#t5dc0f9d50e4a49c49034c9c9d7d85ab2)"></g><g class="toyplot-coordinates-Axis" id="t3cbe215608c548b9bf6bfc42a91518bc" transform="translate(91.67566158201163,390.0)rotate(-90.0)"><line x1="53.808261861253044" y1="0" x2="339.00355070627313" y2="0" style=""></line><g><line x1="53.808261861253044" y1="0" x2="53.808261861253044" y2="5.0" style=""></line><line x1="148.8733581429264" y1="0" x2="148.8733581429264" y2="5.0" style=""></line><line x1="243.93845442459977" y1="0" x2="243.93845442459977" y2="5.0" style=""></line><line x1="339.00355070627313" y1="0" x2="339.00355070627313" y2="5.0" style=""></line></g><g><g transform="translate(53.808261861253044,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(148.8733581429264,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(243.93845442459977,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(339.00355070627313,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tf6a1719b58344784814eccb15586de48"><clipPath id="t7acae89ad8684defa32195a635bf4848"><rect x="35.0" y="35.0" width="790.0" height="370.0"></rect></clipPath><g clip-path="url(#t7acae89ad8684defa32195a635bf4848)"><g class="toytree-Annotation-TipTiles" id="tf41879e8c92045f9bb19f7877f8ad3d4" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 100.28277 348.19174 L 115.06855 348.19174 L 115.06855 366.19174 L 100.28277 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 115.06855 348.19174 L 129.85432 348.19174 L 129.85432 366.19174 L 115.06855 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 129.85432 348.19174 L 144.6401 348.19174 L 144.6401 366.19174 L 129.85432 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 144.6401 348.19174 L 159.42588 348.19174 L 159.42588 366.19174 L 144.6401 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 159.42588 348.19174 L 174.21165 348.19174 L 174.21165 366.19174 L 159.42588 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 174.21165 348.19174 L 188.99743 348.19174 L 188.99743 366.19174 L 174.21165 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 188.99743 348.19174 L 203.7832 348.19174 L 203.7832 366.19174 L 188.99743 366.19174 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 203.7832 348.19174 L 218.56898 348.19174 L 218.56898 366.19174 L 203.7832 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 218.56898 348.19174 L 233.35475 348.19174 L 233.35475 366.19174 L 218.56898 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 233.35475 348.19174 L 248.14053 348.19174 L 248.14053 366.19174 L 233.35475 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 248.14053 348.19174 L 262.9263 348.19174 L 262.9263 366.19174 L 248.14053 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 262.9263 348.19174 L 277.71208 348.19174 L 277.71208 366.19174 L 262.9263 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 277.71208 348.19174 L 292.49786 348.19174 L 292.49786 366.19174 L 277.71208 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 292.49786 348.19174 L 307.28363 348.19174 L 307.28363 366.19174 L 292.49786 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 307.28363 348.19174 L 322.06941 348.19174 L 322.06941 366.19174 L 307.28363 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 322.06941 348.19174 L 336.85518 348.19174 L 336.85518 366.19174 L 322.06941 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 336.85518 348.19174 L 351.64096 348.19174 L 351.64096 366.19174 L 336.85518 366.19174 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 351.64096 348.19174 L 366.42673 348.19174 L 366.42673 366.19174 L 351.64096 366.19174 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 366.42673 348.19174 L 381.21251 348.19174 L 381.21251 366.19174 L 366.42673 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 381.21251 348.19174 L 395.99828 348.19174 L 395.99828 366.19174 L 381.21251 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 395.99828 348.19174 L 410.78406 348.19174 L 410.78406 366.19174 L 395.99828 366.19174 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 410.78406 348.19174 L 425.56984 348.19174 L 425.56984 366.19174 L 410.78406 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 425.56984 348.19174 L 440.35561 348.19174 L 440.35561 366.19174 L 425.56984 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 440.35561 348.19174 L 455.14139 348.19174 L 455.14139 366.19174 L 440.35561 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 455.14139 348.19174 L 469.92716 348.19174 L 469.92716 366.19174 L 455.14139 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 469.92716 348.19174 L 484.71294 348.19174 L 484.71294 366.19174 L 469.92716 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 484.71294 348.19174 L 499.49871 348.19174 L 499.49871 366.19174 L 484.71294 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 499.49871 348.19174 L 514.28449 348.19174 L 514.28449 366.19174 L 499.49871 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 514.28449 348.19174 L 529.07026 348.19174 L 529.07026 366.19174 L 514.28449 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 529.07026 348.19174 L 543.85604 348.19174 L 543.85604 366.19174 L 529.07026 366.19174 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 543.85604 348.19174 L 558.64182 348.19174 L 558.64182 366.19174 L 543.85604 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 558.64182 348.19174 L 573.42759 348.19174 L 573.42759 366.19174 L 558.64182 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-32" d="M 573.42759 348.19174 L 588.21337 348.19174 L 588.21337 366.19174 L 573.42759 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-33" d="M 588.21337 348.19174 L 602.99914 348.19174 L 602.99914 366.19174 L 588.21337 366.19174 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-34" d="M 602.99914 348.19174 L 617.78492 348.19174 L 617.78492 366.19174 L 602.99914 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-35" d="M 617.78492 348.19174 L 632.57069 348.19174 L 632.57069 366.19174 L 617.78492 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-36" d="M 632.57069 348.19174 L 647.35647 348.19174 L 647.35647 366.19174 L 632.57069 366.19174 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-37" d="M 647.35647 348.19174 L 662.14224 348.19174 L 662.14224 366.19174 L 647.35647 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-38" d="M 662.14224 348.19174 L 676.92802 348.19174 L 676.92802 366.19174 L 662.14224 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-39" d="M 676.92802 348.19174 L 691.7138 348.19174 L 691.7138 366.19174 L 676.92802 366.19174 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-40" d="M 691.7138 348.19174 L 706.49957 348.19174 L 706.49957 366.19174 L 691.7138 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-41" d="M 706.49957 348.19174 L 721.28535 348.19174 L 721.28535 366.19174 L 706.49957 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-42" d="M 721.28535 348.19174 L 736.07112 348.19174 L 736.07112 366.19174 L 721.28535 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-43" d="M 736.07112 348.19174 L 750.8569 348.19174 L 750.8569 366.19174 L 736.07112 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-44" d="M 750.8569 348.19174 L 765.64267 348.19174 L 765.64267 366.19174 L 750.8569 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-45" d="M 765.64267 348.19174 L 780.42845 348.19174 L 780.42845 366.19174 L 765.64267 366.19174 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-46" d="M 780.42845 348.19174 L 795.21422 348.19174 L 795.21422 366.19174 L 780.42845 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-47" d="M 795.21422 348.19174 L 810 348.19174 L 810 366.19174 L 795.21422 366.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-Annotation-TipTiles" id="teb4b4465f2574f84a244b91a2c7e5777" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 100.28277 372.19174 L 115.06855 372.19174 L 115.06855 390.19174 L 100.28277 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 115.06855 372.19174 L 129.85432 372.19174 L 129.85432 390.19174 L 115.06855 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 129.85432 372.19174 L 144.6401 372.19174 L 144.6401 390.19174 L 129.85432 390.19174 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 144.6401 372.19174 L 159.42588 372.19174 L 159.42588 390.19174 L 144.6401 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 159.42588 372.19174 L 174.21165 372.19174 L 174.21165 390.19174 L 159.42588 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 174.21165 372.19174 L 188.99743 372.19174 L 188.99743 390.19174 L 174.21165 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 188.99743 372.19174 L 203.7832 372.19174 L 203.7832 390.19174 L 188.99743 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 203.7832 372.19174 L 218.56898 372.19174 L 218.56898 390.19174 L 203.7832 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 218.56898 372.19174 L 233.35475 372.19174 L 233.35475 390.19174 L 218.56898 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 233.35475 372.19174 L 248.14053 372.19174 L 248.14053 390.19174 L 233.35475 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 248.14053 372.19174 L 262.9263 372.19174 L 262.9263 390.19174 L 248.14053 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 262.9263 372.19174 L 277.71208 372.19174 L 277.71208 390.19174 L 262.9263 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 277.71208 372.19174 L 292.49786 372.19174 L 292.49786 390.19174 L 277.71208 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 292.49786 372.19174 L 307.28363 372.19174 L 307.28363 390.19174 L 292.49786 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 307.28363 372.19174 L 322.06941 372.19174 L 322.06941 390.19174 L 307.28363 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 322.06941 372.19174 L 336.85518 372.19174 L 336.85518 390.19174 L 322.06941 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 336.85518 372.19174 L 351.64096 372.19174 L 351.64096 390.19174 L 336.85518 390.19174 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 351.64096 372.19174 L 366.42673 372.19174 L 366.42673 390.19174 L 351.64096 390.19174 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 366.42673 372.19174 L 381.21251 372.19174 L 381.21251 390.19174 L 366.42673 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 381.21251 372.19174 L 395.99828 372.19174 L 395.99828 390.19174 L 381.21251 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 395.99828 372.19174 L 410.78406 372.19174 L 410.78406 390.19174 L 395.99828 390.19174 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 410.78406 372.19174 L 425.56984 372.19174 L 425.56984 390.19174 L 410.78406 390.19174 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 425.56984 372.19174 L 440.35561 372.19174 L 440.35561 390.19174 L 425.56984 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 440.35561 372.19174 L 455.14139 372.19174 L 455.14139 390.19174 L 440.35561 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 455.14139 372.19174 L 469.92716 372.19174 L 469.92716 390.19174 L 455.14139 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 469.92716 372.19174 L 484.71294 372.19174 L 484.71294 390.19174 L 469.92716 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 484.71294 372.19174 L 499.49871 372.19174 L 499.49871 390.19174 L 484.71294 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 499.49871 372.19174 L 514.28449 372.19174 L 514.28449 390.19174 L 499.49871 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 514.28449 372.19174 L 529.07026 372.19174 L 529.07026 390.19174 L 514.28449 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 529.07026 372.19174 L 543.85604 372.19174 L 543.85604 390.19174 L 529.07026 390.19174 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 543.85604 372.19174 L 558.64182 372.19174 L 558.64182 390.19174 L 543.85604 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 558.64182 372.19174 L 573.42759 372.19174 L 573.42759 390.19174 L 558.64182 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-32" d="M 573.42759 372.19174 L 588.21337 372.19174 L 588.21337 390.19174 L 573.42759 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-33" d="M 588.21337 372.19174 L 602.99914 372.19174 L 602.99914 390.19174 L 588.21337 390.19174 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-34" d="M 602.99914 372.19174 L 617.78492 372.19174 L 617.78492 390.19174 L 602.99914 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-35" d="M 617.78492 372.19174 L 632.57069 372.19174 L 632.57069 390.19174 L 617.78492 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-36" d="M 632.57069 372.19174 L 647.35647 372.19174 L 647.35647 390.19174 L 632.57069 390.19174 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-37" d="M 647.35647 372.19174 L 662.14224 372.19174 L 662.14224 390.19174 L 647.35647 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-38" d="M 662.14224 372.19174 L 676.92802 372.19174 L 676.92802 390.19174 L 662.14224 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-39" d="M 676.92802 372.19174 L 691.7138 372.19174 L 691.7138 390.19174 L 676.92802 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-40" d="M 691.7138 372.19174 L 706.49957 372.19174 L 706.49957 390.19174 L 691.7138 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-41" d="M 706.49957 372.19174 L 721.28535 372.19174 L 721.28535 390.19174 L 706.49957 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-42" d="M 721.28535 372.19174 L 736.07112 372.19174 L 736.07112 390.19174 L 721.28535 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-43" d="M 736.07112 372.19174 L 750.8569 372.19174 L 750.8569 390.19174 L 736.07112 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-44" d="M 750.8569 372.19174 L 765.64267 372.19174 L 765.64267 390.19174 L 750.8569 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-45" d="M 765.64267 372.19174 L 780.42845 372.19174 L 780.42845 390.19174 L 765.64267 390.19174 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-46" d="M 780.42845 372.19174 L 795.21422 372.19174 L 795.21422 390.19174 L 780.42845 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-47" d="M 795.21422 372.19174 L 810 372.19174 L 810 390.19174 L 795.21422 390.19174 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="t06fa6bd3af424e85a6ba9f5535ead474"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 124.3 136.6 L 107.7 136.6 L 107.7 336.2" id="50,0" style=""></path><path d="M 129.9 193.6 L 122.5 193.6 L 122.5 336.2" id="48,1" style=""></path><path d="M 129.9 193.6 L 137.2 193.6 L 137.2 336.2" id="48,2" style=""></path><path d="M 140.9 165.1 L 152.0 165.1 L 152.0 336.2" id="49,3" style=""></path><path d="M 174.2 193.6 L 166.8 193.6 L 166.8 336.2" id="51,4" style=""></path><path d="M 174.2 193.6 L 181.6 193.6 L 181.6 336.2" id="51,5" style=""></path><path d="M 185.3 165.1 L 196.4 165.1 L 196.4 336.2" id="52,6" style=""></path><path d="M 222.3 193.6 L 211.2 193.6 L 211.2 336.2" id="54,7" style=""></path><path d="M 233.4 222.1 L 226.0 222.1 L 226.0 336.2" id="53,8" style=""></path><path d="M 233.4 222.1 L 240.7 222.1 L 240.7 336.2" id="53,9" style=""></path><path d="M 262.9 279.2 L 255.5 279.2 L 255.5 336.2" id="55,10" style=""></path><path d="M 262.9 279.2 L 270.3 279.2 L 270.3 336.2" id="55,11" style=""></path><path d="M 274.0 250.6 L 285.1 250.6 L 285.1 336.2" id="56,12" style=""></path><path d="M 287.0 222.1 L 299.9 222.1 L 299.9 336.2" id="57,13" style=""></path><path d="M 322.1 222.1 L 314.7 222.1 L 314.7 336.2" id="58,14" style=""></path><path d="M 322.1 222.1 L 329.5 222.1 L 329.5 336.2" id="58,15" style=""></path><path d="M 351.6 165.1 L 344.2 165.1 L 344.2 336.2" id="63,16" style=""></path><path d="M 351.6 165.1 L 359.0 165.1 L 359.0 336.2" id="63,17" style=""></path><path d="M 381.2 250.6 L 373.8 250.6 L 373.8 336.2" id="64,18" style=""></path><path d="M 381.2 250.6 L 388.6 250.6 L 388.6 336.2" id="64,19" style=""></path><path d="M 392.3 222.1 L 403.4 222.1 L 403.4 336.2" id="65,20" style=""></path><path d="M 405.2 193.6 L 418.2 193.6 L 418.2 336.2" id="66,21" style=""></path><path d="M 464.8 193.6 L 433.0 193.6 L 433.0 336.2" id="72,22" style=""></path><path d="M 455.1 307.7 L 447.7 307.7 L 447.7 336.2" id="67,23" style=""></path><path d="M 455.1 307.7 L 462.5 307.7 L 462.5 336.2" id="67,24" style=""></path><path d="M 466.2 279.2 L 477.3 279.2 L 477.3 336.2" id="68,25" style=""></path><path d="M 479.2 250.6 L 492.1 250.6 L 492.1 336.2" id="69,26" style=""></path><path d="M 514.3 250.6 L 506.9 250.6 L 506.9 336.2" id="70,27" style=""></path><path d="M 514.3 250.6 L 521.7 250.6 L 521.7 336.2" id="70,28" style=""></path><path d="M 566.0 165.1 L 536.5 165.1 L 536.5 336.2" id="80,29" style=""></path><path d="M 558.6 250.6 L 551.2 250.6 L 551.2 336.2" id="75,30" style=""></path><path d="M 558.6 250.6 L 566.0 250.6 L 566.0 336.2" id="75,31" style=""></path><path d="M 588.2 250.6 L 580.8 250.6 L 580.8 336.2" id="76,32" style=""></path><path d="M 588.2 250.6 L 595.6 250.6 L 595.6 336.2" id="76,33" style=""></path><path d="M 617.8 222.1 L 610.4 222.1 L 610.4 336.2" id="78,34" style=""></path><path d="M 617.8 222.1 L 625.2 222.1 L 625.2 336.2" id="78,35" style=""></path><path d="M 603.0 136.6 L 640.0 136.6 L 640.0 336.2" id="81,36" style=""></path><path d="M 665.8 165.1 L 654.7 165.1 L 654.7 336.2" id="85,37" style=""></path><path d="M 676.9 193.6 L 669.5 193.6 L 669.5 336.2" id="84,38" style=""></path><path d="M 676.9 193.6 L 684.3 193.6 L 684.3 336.2" id="84,39" style=""></path><path d="M 682.5 136.6 L 699.1 136.6 L 699.1 336.2" id="86,40" style=""></path><path d="M 698.2 108.0 L 713.9 108.0 L 713.9 336.2" id="87,41" style=""></path><path d="M 754.1 108.0 L 728.7 108.0 L 728.7 336.2" id="92,42" style=""></path><path d="M 756.4 165.1 L 743.5 165.1 L 743.5 336.2" id="90,43" style=""></path><path d="M 769.3 193.6 L 758.2 193.6 L 758.2 336.2" id="89,44" style=""></path><path d="M 780.4 222.1 L 773.0 222.1 L 773.0 336.2" id="88,45" style=""></path><path d="M 780.4 222.1 L 787.8 222.1 L 787.8 336.2" id="88,46" style=""></path><path d="M 779.5 136.6 L 802.6 136.6 L 802.6 336.2" id="91,47" style=""></path><path d="M 140.9 165.1 L 129.9 165.1 L 129.9 193.6" id="49,48" style=""></path><path d="M 124.3 136.6 L 140.9 136.6 L 140.9 165.1" id="50,49" style=""></path><path d="M 174.3 108.0 L 124.3 108.0 L 124.3 136.6" id="62,50" style=""></path><path d="M 185.3 165.1 L 174.2 165.1 L 174.2 193.6" id="52,51" style=""></path><path d="M 224.3 136.6 L 185.3 136.6 L 185.3 165.1" id="61,52" style=""></path><path d="M 222.3 193.6 L 233.4 193.6 L 233.4 222.1" id="54,53" style=""></path><path d="M 263.4 165.1 L 222.3 165.1 L 222.3 193.6" id="60,54" style=""></path><path d="M 274.0 250.6 L 262.9 250.6 L 262.9 279.2" id="56,55" style=""></path><path d="M 287.0 222.1 L 274.0 222.1 L 274.0 250.6" id="57,56" style=""></path><path d="M 304.5 193.6 L 287.0 193.6 L 287.0 222.1" id="59,57" style=""></path><path d="M 304.5 193.6 L 322.1 193.6 L 322.1 222.1" id="59,58" style=""></path><path d="M 263.4 165.1 L 304.5 165.1 L 304.5 193.6" id="60,59" style=""></path><path d="M 224.3 136.6 L 263.4 136.6 L 263.4 165.1" id="61,60" style=""></path><path d="M 174.3 108.0 L 224.3 108.0 L 224.3 136.6" id="62,61" style=""></path><path d="M 336.2 79.5 L 174.3 79.5 L 174.3 108.0" id="83,62" style=""></path><path d="M 393.3 136.6 L 351.6 136.6 L 351.6 165.1" id="74,63" style=""></path><path d="M 392.3 222.1 L 381.2 222.1 L 381.2 250.6" id="65,64" style=""></path><path d="M 405.2 193.6 L 392.3 193.6 L 392.3 222.1" id="66,65" style=""></path><path d="M 435.0 165.1 L 405.2 165.1 L 405.2 193.6" id="73,66" style=""></path><path d="M 466.2 279.2 L 455.1 279.2 L 455.1 307.7" id="68,67" style=""></path><path d="M 479.2 250.6 L 466.2 250.6 L 466.2 279.2" id="69,68" style=""></path><path d="M 496.7 222.1 L 479.2 222.1 L 479.2 250.6" id="71,69" style=""></path><path d="M 496.7 222.1 L 514.3 222.1 L 514.3 250.6" id="71,70" style=""></path><path d="M 464.8 193.6 L 496.7 193.6 L 496.7 222.1" id="72,71" style=""></path><path d="M 435.0 165.1 L 464.8 165.1 L 464.8 193.6" id="73,72" style=""></path><path d="M 393.3 136.6 L 435.0 136.6 L 435.0 165.1" id="74,73" style=""></path><path d="M 498.2 108.0 L 393.3 108.0 L 393.3 136.6" id="82,74" style=""></path><path d="M 573.4 222.1 L 558.6 222.1 L 558.6 250.6" id="77,75" style=""></path><path d="M 573.4 222.1 L 588.2 222.1 L 588.2 250.6" id="77,76" style=""></path><path d="M 595.6 193.6 L 573.4 193.6 L 573.4 222.1" id="79,77" style=""></path><path d="M 595.6 193.6 L 617.8 193.6 L 617.8 222.1" id="79,78" style=""></path><path d="M 566.0 165.1 L 595.6 165.1 L 595.6 193.6" id="80,79" style=""></path><path d="M 603.0 136.6 L 566.0 136.6 L 566.0 165.1" id="81,80" style=""></path><path d="M 498.2 108.0 L 603.0 108.0 L 603.0 136.6" id="82,81" style=""></path><path d="M 336.2 79.5 L 498.2 79.5 L 498.2 108.0" id="83,82" style=""></path><path d="M 531.2 51.0 L 336.2 51.0 L 336.2 79.5" id="94,83" style=""></path><path d="M 665.8 165.1 L 676.9 165.1 L 676.9 193.6" id="85,84" style=""></path><path d="M 682.5 136.6 L 665.8 136.6 L 665.8 165.1" id="86,85" style=""></path><path d="M 698.2 108.0 L 682.5 108.0 L 682.5 136.6" id="87,86" style=""></path><path d="M 726.1 79.5 L 698.2 79.5 L 698.2 108.0" id="93,87" style=""></path><path d="M 769.3 193.6 L 780.4 193.6 L 780.4 222.1" id="89,88" style=""></path><path d="M 756.4 165.1 L 769.3 165.1 L 769.3 193.6" id="90,89" style=""></path><path d="M 779.5 136.6 L 756.4 136.6 L 756.4 165.1" id="91,90" style=""></path><path d="M 754.1 108.0 L 779.5 108.0 L 779.5 136.6" id="92,91" style=""></path><path d="M 726.1 79.5 L 754.1 79.5 L 754.1 108.0" id="93,92" style=""></path><path d="M 531.2 51.0 L 726.1 51.0 L 726.1 79.5" id="94,93" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g></g><g class="toyplot-mark-Text" id="t1c79261e138947d2be8bd28b9f7921fc"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(107.67566158201163,336.1917381387469)"><text x="-57.696000000000005" y="24.066" style="fill:rgb(0%,0%,0%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">defence</text></g></g></g><g class="toyplot-mark-Text" id="t7f6815f75423472eb79ca0c433bc2c68"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(107.67566158201163,336.1917381387469)"><text x="-51.024" y="48.066" style="fill:rgb(0%,0%,0%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">habitat</text></g></g></g></g><g transform="translate(430.0,42.0)"><text x="-115.157" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Observed paired characters at tips</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t6bf4786e10214483a80579fb303955db";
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
        })(modules["toyplot.coordinates.Axis"],"t3cbe215608c548b9bf6bfc42a91518bc",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.010481757581925, "min": -0.5660149094239775}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 340.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Fit independent and dependent rates

The independent model has four free rates: defence gain and loss, and the two directions of habitat change. Each defence rate is shared across habitats, and each habitat rate across defence states. The dependent model relaxes these equalities to estimate eight rates. It contains the independent model as a special case, so its exact maximum likelihood cannot be lower when bounds and root assumptions match. A lower fitted likelihood indicates an optimization problem, not evidence against a mathematical nesting relationship.

We use the same explicit uniform **joint root prior** for both candidates. This distributes prior mass across combinations before seeing the tip data. It is separate from Q's stationary frequencies and from the posterior root probabilities obtained after conditioning. `root_prior='stationary'` instead derives a unique stationary distribution from Q; a numeric vector supports a specified biological root hypothesis. Match this choice when comparing models or software.

The data can be a two-column DataFrame or a pair of existing tree feature names. Labeled rows align by exact tip or node identity, including when reordered below. Duplicate or ambiguous identities raise an error. Missing components are marginalized, and an observed internal component becomes fixed evidence with a warning. Supply `state_names` whenever a modeled category is absent in the sample; the order must describe the intended model, not just the categories that happened to appear.


```python
fits = {
    model: tree.pcm.fit_discrete_correlated_ctmc(
        observed.iloc[::-1], model=model, state_names=state_names,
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


<div class="toyplot" id="t1471027405e74844825430e145d5d003" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="900.0px" height="390.0px" viewBox="0 0 900.0 390.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t83b85f621d874a9e98dada992a7586cd"><g class="toyplot-coordinates-Cartesian" id="t8bf0cba96c8743309e9917f9bb06b48e"><clipPath id="tfc8b21fb1f3f4bf18a8d635108a3bbcc"><rect x="325.0" y="35.0" width="545.0" height="300.0"></rect></clipPath><g clip-path="url(#tfc8b21fb1f3f4bf18a8d635108a3bbcc)"><g class="toyplot-mark-Plot" style="fill:none" id="tc9474fc88d2a47b28cb6031278c41f9c"><g class="toyplot-Series"><path d="M 665.1883008464794 62.5 L 350.9577498505194 62.5" style="stroke:rgb(73.3%,73.3%,73.3%);stroke-opacity:1.0;stroke-width:1.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t018821b49d384f21bf2d2d3fcdb48003"><g class="toyplot-Series"><path d="M 665.1883008464794 97.5 L 663.760989438745 97.5" style="stroke:rgb(73.3%,73.3%,73.3%);stroke-opacity:1.0;stroke-width:1.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t0710b072c07d4abfafc2fd461a472672"><g class="toyplot-Series"><path d="M 701.6592426288464 132.5 L 717.3337543297603 132.5" style="stroke:rgb(73.3%,73.3%,73.3%);stroke-opacity:1.0;stroke-width:1.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tfc3a44d279ac4cec802de6aefb125647"><g class="toyplot-Series"><path d="M 701.6592426288464 167.5 L 832.7368084162795 167.5" style="stroke:rgb(73.3%,73.3%,73.3%);stroke-opacity:1.0;stroke-width:1.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t5406845f6f2147d7b13811de3df245e8"><g class="toyplot-Series"><path d="M 701.6592426288464 202.5 L 689.4488774923552 202.5" style="stroke:rgb(73.3%,73.3%,73.3%);stroke-opacity:1.0;stroke-width:1.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tf264f9ce4acc4346a7504d93adb3c320"><g class="toyplot-Series"><path d="M 701.6592426288464 237.5 L 708.045091094687 237.5" style="stroke:rgb(73.3%,73.3%,73.3%);stroke-opacity:1.0;stroke-width:1.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tf95abc4a23a34206b0aedde9ba626e39"><g class="toyplot-Series"><path d="M 665.1883008464794 272.5 L 810.783965168928 272.5" style="stroke:rgb(73.3%,73.3%,73.3%);stroke-opacity:1.0;stroke-width:1.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tb6a5fea5d1294ee0ae6fb1a8ceb0e446"><g class="toyplot-Series"><path d="M 665.1883008464794 307.5 L 350.9577228263996 307.5" style="stroke:rgb(73.3%,73.3%,73.3%);stroke-opacity:1.0;stroke-width:1.0"></path></g></g><g class="toyplot-mark-Point" id="td7f5899761924f6cabbd6aa8065b3bdc"><g class="toyplot-Series"><g style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(665.1883008464794, 62.5)"><rect x="-3.5" y="-3.5" width="7.0" height="7.0"></rect></g><g style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(665.1883008464794, 97.5)"><rect x="-3.5" y="-3.5" width="7.0" height="7.0"></rect></g><g style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(701.6592426288464, 132.5)"><rect x="-3.5" y="-3.5" width="7.0" height="7.0"></rect></g><g style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(701.6592426288464, 167.5)"><rect x="-3.5" y="-3.5" width="7.0" height="7.0"></rect></g><g style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(701.6592426288464, 202.5)"><rect x="-3.5" y="-3.5" width="7.0" height="7.0"></rect></g><g style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(701.6592426288464, 237.5)"><rect x="-3.5" y="-3.5" width="7.0" height="7.0"></rect></g><g style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(665.1883008464794, 272.5)"><rect x="-3.5" y="-3.5" width="7.0" height="7.0"></rect></g><g style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(665.1883008464794, 307.5)"><rect x="-3.5" y="-3.5" width="7.0" height="7.0"></rect></g></g></g><g class="toyplot-mark-Point" id="t6248fa51b4ae4c2aa8963704eac680d4"><g class="toyplot-Series"><g style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(350.9577498505194, 62.5)"><circle r="3.5"></circle></g><g style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(663.760989438745, 97.5)"><circle r="3.5"></circle></g><g style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(717.3337543297603, 132.5)"><circle r="3.5"></circle></g><g style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(832.7368084162795, 167.5)"><circle r="3.5"></circle></g><g style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(689.4488774923552, 202.5)"><circle r="3.5"></circle></g><g style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(708.045091094687, 237.5)"><circle r="3.5"></circle></g><g style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(810.783965168928, 272.5)"><circle r="3.5"></circle></g><g style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(350.9577228263996, 307.5)"><circle r="3.5"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="td512e90be1be41358b052646024348ee" transform="translate(335.0,325.0)translate(0,10.0)"><line x1="15.957722826399644" y1="0" x2="497.7368084162794" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-9.6445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text><text x="1.4754999999999985" y="6.455" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:7.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre"> -9</text></g><g transform="translate(40.38461538461539,6)"><text x="-9.6445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text><text x="1.4754999999999985" y="6.455" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:7.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre"> -8</text></g><g transform="translate(80.76923076923077,6)"><text x="-9.6445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text><text x="1.4754999999999985" y="6.455" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:7.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre"> -7</text></g><g transform="translate(121.15384615384616,6)"><text x="-9.6445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text><text x="1.4754999999999985" y="6.455" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:7.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre"> -6</text></g><g transform="translate(161.53846153846155,6)"><text x="-9.6445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text><text x="1.4754999999999985" y="6.455" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:7.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre"> -5</text></g><g transform="translate(201.92307692307693,6)"><text x="-9.6445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text><text x="1.4754999999999985" y="6.455" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:7.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre"> -4</text></g><g transform="translate(242.30769230769232,6)"><text x="-9.6445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text><text x="1.4754999999999985" y="6.455" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:7.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre"> -3</text></g><g transform="translate(282.6923076923077,6)"><text x="-9.6445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text><text x="1.4754999999999985" y="6.455" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:7.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre"> -2</text></g><g transform="translate(323.0769230769231,6)"><text x="-9.6445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text><text x="1.4754999999999985" y="6.455" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:7.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre"> -1</text></g><g transform="translate(363.46153846153845,6)"><text x="-8.479" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text><text x="2.641" y="6.455" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:7.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre"> 0</text></g><g transform="translate(403.84615384615387,6)"><text x="-8.479" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text><text x="2.641" y="6.455" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:7.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre"> 1</text></g><g transform="translate(444.2307692307692,6)"><text x="-8.479" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text><text x="2.641" y="6.455" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:7.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre"> 2</text></g><g transform="translate(484.61538461538464,6)"><text x="-8.479" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text><text x="2.641" y="6.455" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:7.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre"> 3</text></g><g transform="translate(525.0,6)"><text x="-8.479" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text><text x="2.641" y="6.455" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:7.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre"> 4</text></g></g><g transform="translate(262.5,22)"><text x="-132.696" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Transition rate per branch-time unit (log scale)</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="tc6d28f11aba147dab2120259a879a25f" transform="translate(335.0,325.0)rotate(-90.0)translate(0,-10.0)"><g><g transform="translate(262.5,-6)rotate(90)"><text x="-138.8" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">habitat: open to closed | absent</text></g><g transform="translate(227.5,-6)rotate(90)"><text x="-148.81" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">defence: absent to present | open</text></g><g transform="translate(192.5,-6)rotate(90)"><text x="-138.8" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">habitat: closed to open | absent</text></g><g transform="translate(157.5,-6)rotate(90)"><text x="-155.47" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">defence: absent to present | closed</text></g><g transform="translate(122.5,-6)rotate(90)"><text x="-148.81" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">defence: present to absent | open</text></g><g transform="translate(87.5,-6)rotate(90)"><text x="-142.13000000000002" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">habitat: open to closed | present</text></g><g transform="translate(52.5,-6)rotate(90)"><text x="-155.47" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">defence: present to absent | closed</text></g><g transform="translate(17.5,-6)rotate(90)"><text x="-142.13000000000002" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">habitat: closed to open | present</text></g></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g><g class="toyplot-mark-Text" id="t81ce5399949b4ec9abc4b56db27feb5e"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(600.0,20.0)"><text x="-149.5455" y="3.3214999999999995" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:13.0px;font-weight:bold;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Generating: black squares; fitted: orange circles</text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t1471027405e74844825430e145d5d003";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t83b85f621d874a9e98dada992a7586cd";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tc9474fc88d2a47b28cb6031278c41f9c","data","plot data",["x", "y0"],[[0.15, 2.483958192826994e-09], [7.0, 7.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t018821b49d384f21bf2d2d3fcdb48003","data","plot data",["x", "y0"],[[0.15, 0.13827647821941114], [6.0, 6.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t0710b072c07d4abfafc2fd461a472672","data","plot data",["x", "y0"],[[1.2, 2.93299965553503], [5.0, 5.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tfc3a44d279ac4cec802de6aefb125647","data","plot data",["x", "y0"],[[1.2, 2113.058139184097], [4.0, 4.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t5406845f6f2147d7b13811de3df245e8","data","plot data",["x", "y0"],[[1.2, 0.5981765001651915], [3.0, 3.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tf264f9ce4acc4346a7504d93adb3c320","data","plot data",["x", "y0"],[[1.2, 1.7270583770135406], [2.0, 2.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tf95abc4a23a34206b0aedde9ba626e39","data","plot data",["x", "y0"],[[0.15, 604.3899480830567], [1.0, 1.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tb6a5fea5d1294ee0ae6fb1a8ceb0e446","data","plot data",["x", "y0"],[[0.15, 2.4839543655028772e-09], [0.0, 0.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"td7f5899761924f6cabbd6aa8065b3bdc","data","point",["x", "y0"],[[0.15, 0.15, 1.2, 1.2, 1.2, 1.2, 0.15, 0.15], [7.0, 6.0, 5.0, 4.0, 3.0, 2.0, 1.0, 0.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t6248fa51b4ae4c2aa8963704eac680d4","data","point",["x", "y0"],[[2.483958192826994e-09, 0.13827647821941114, 2.93299965553503, 2113.058139184097, 0.5981765001651915, 1.7270583770135406, 604.3899480830567, 2.4839543655028772e-09], [7.0, 6.0, 5.0, 4.0, 3.0, 2.0, 1.0, 0.0]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"td512e90be1be41358b052646024348ee",[{"domain": {"bounds": {"max": 1e-09, "min": -Infinity}, "max": 1e-09, "min": -9999.999999998}, "range": {"bounds": {"max": 0.0, "min": -Infinity}, "max": 0.0, "min": -525.0}, "scale": "linear"}, {"domain": {"bounds": {"max": Infinity, "min": 1e-09}, "max": 10000.0, "min": 1e-09}, "range": {"bounds": {"max": Infinity, "min": 0.0}, "max": 525.0, "min": 0.0}, "scale": ["log", 10]}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tc6d28f11aba147dab2120259a879a25f",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 7.5, "min": -0.5}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 280.0, "min": 0.0}, "scale": "linear"}]);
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

## Reconstruct both joint and marginal states

Reusing `model_fit` avoids fitting again and verifies that the tree and aligned observations match. The returned `joint_posterior` has four labeled columns, one per compound state, and one row per node. `data` contains a pair of probabilities and a marginal modal state for each character. A component marginal sums the joint probabilities over the other character's states.

The two panels below show those component marginals at the **fitted dependent rates**. A mixed pie is uncertainty, not an ancestral character that was physically half present. Tip pies are single-colour because these observations are treated as exact. Internal and root pies also depend on the rate matrix and root prior. They exclude uncertainty about estimated rates, tree topology, branch lengths and model choice; the [ancestral reconstruction overview](pcm-ancestral-state-reconstruction.md) discusses that distinction.


```python
reconstruction = tree.pcm.infer_ancestral_states_discrete_correlated_ctmc(
    observed, model_fit=dependent)
node_data = reconstruction['data']

canvas = toyplot.Canvas(width=900, height=400)
for panel, name in enumerate(names):
    axes = canvas.cartesian(bounds=(35 + 455 * panel, 435 + 455 * panel, 45, 350))
    tree.draw(axes=axes, layout='d', tip_labels=False, scale_bar=True,
        label=f'{name}: {state_names[name][0]} / {state_names[name][1]}')
    probabilities = np.array(node_data[f'{name}_anc_posterior'].tolist())
    tree.annotate.add_node_pie_markers(axes, probabilities,
        colors=[toytree.color.ToyColor(color) for color in colors],
        size=[5 if node.is_leaf() else 10 for node in tree],
        mask=False, istroke_width=0.3);
```


<div class="toyplot" id="tc4bb844ac015496782852fdc580aca98" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="900.0px" height="400.0px" viewBox="0 0 900.0 400.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t89fc6c3c1a8a45e8844ab7ae0f6e946c"><g class="toyplot-coordinates-Cartesian" id="t1ac12848b5fe443aaa87c7f277e4f920"><clipPath id="t6393ddb0dfad4d30b94fde7088a47b44"><rect x="20.242236024844722" y="45.0" width="400.0" height="305.0"></rect></clipPath><g clip-path="url(#t6393ddb0dfad4d30b94fde7088a47b44)"></g><g class="toyplot-coordinates-Axis" id="teb8dd3eb5de44de6b348061ba2bb1462" transform="translate(20.242236024844722,350.0)rotate(-90.0)"><line x1="1.2348178137651824" y1="0" x2="302.5303643724697" y2="0" style=""></line><g><line x1="1.2348178137651824" y1="0" x2="1.2348178137651824" y2="5.0" style=""></line><line x1="101.6666666666667" y1="0" x2="101.6666666666667" y2="5.0" style=""></line><line x1="202.09851551956817" y1="0" x2="202.09851551956817" y2="5.0" style=""></line><line x1="302.5303643724697" y1="0" x2="302.5303643724697" y2="5.0" style=""></line></g><g><g transform="translate(1.2348178137651824,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(101.6666666666667,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(202.09851551956817,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(302.5303643724697,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tec4c97902d354d20a403a85673e92aab"><clipPath id="tb6a6f88a64274fb5ae8c2994eb779e75"><rect x="25.0" y="35.0" width="420.0" height="325.0"></rect></clipPath><g clip-path="url(#tb6a6f88a64274fb5ae8c2994eb779e75)"><g class="toytree-mark-Toytree" id="t71ca2bfff7ad4d6e9c5e236246355a3f"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 45.8 137.9 L 36.2 137.9 L 36.2 348.8" id="50,0" style=""></path><path d="M 48.9 198.1 L 44.7 198.1 L 44.7 348.8" id="48,1" style=""></path><path d="M 48.9 198.1 L 53.2 198.1 L 53.2 348.8" id="48,2" style=""></path><path d="M 55.3 168.0 L 61.6 168.0 L 61.6 348.8" id="49,3" style=""></path><path d="M 74.3 198.1 L 70.1 198.1 L 70.1 348.8" id="51,4" style=""></path><path d="M 74.3 198.1 L 78.5 198.1 L 78.5 348.8" id="51,5" style=""></path><path d="M 80.6 168.0 L 87.0 168.0 L 87.0 348.8" id="52,6" style=""></path><path d="M 101.8 198.1 L 95.4 198.1 L 95.4 348.8" id="54,7" style=""></path><path d="M 108.1 228.2 L 103.9 228.2 L 103.9 348.8" id="53,8" style=""></path><path d="M 108.1 228.2 L 112.4 228.2 L 112.4 348.8" id="53,9" style=""></path><path d="M 125.0 288.5 L 120.8 288.5 L 120.8 348.8" id="55,10" style=""></path><path d="M 125.0 288.5 L 129.3 288.5 L 129.3 348.8" id="55,11" style=""></path><path d="M 131.4 258.4 L 137.7 258.4 L 137.7 348.8" id="56,12" style=""></path><path d="M 138.8 228.2 L 146.2 228.2 L 146.2 348.8" id="57,13" style=""></path><path d="M 158.9 228.2 L 154.7 228.2 L 154.7 348.8" id="58,14" style=""></path><path d="M 158.9 228.2 L 163.1 228.2 L 163.1 348.8" id="58,15" style=""></path><path d="M 175.8 168.0 L 171.6 168.0 L 171.6 348.8" id="63,16" style=""></path><path d="M 175.8 168.0 L 180.0 168.0 L 180.0 348.8" id="63,17" style=""></path><path d="M 192.7 258.4 L 188.5 258.4 L 188.5 348.8" id="64,18" style=""></path><path d="M 192.7 258.4 L 196.9 258.4 L 196.9 348.8" id="64,19" style=""></path><path d="M 199.1 228.2 L 205.4 228.2 L 205.4 348.8" id="65,20" style=""></path><path d="M 206.5 198.1 L 213.9 198.1 L 213.9 348.8" id="66,21" style=""></path><path d="M 240.6 198.1 L 222.3 198.1 L 222.3 348.8" id="72,22" style=""></path><path d="M 235.0 318.6 L 230.8 318.6 L 230.8 348.8" id="67,23" style=""></path><path d="M 235.0 318.6 L 239.2 318.6 L 239.2 348.8" id="67,24" style=""></path><path d="M 241.3 288.5 L 247.7 288.5 L 247.7 348.8" id="68,25" style=""></path><path d="M 248.7 258.4 L 256.1 258.4 L 256.1 348.8" id="69,26" style=""></path><path d="M 268.8 258.4 L 264.6 258.4 L 264.6 348.8" id="70,27" style=""></path><path d="M 268.8 258.4 L 273.1 258.4 L 273.1 348.8" id="70,28" style=""></path><path d="M 298.4 168.0 L 281.5 168.0 L 281.5 348.8" id="80,29" style=""></path><path d="M 294.2 258.4 L 290.0 258.4 L 290.0 348.8" id="75,30" style=""></path><path d="M 294.2 258.4 L 298.4 258.4 L 298.4 348.8" id="75,31" style=""></path><path d="M 311.1 258.4 L 306.9 258.4 L 306.9 348.8" id="76,32" style=""></path><path d="M 311.1 258.4 L 315.3 258.4 L 315.3 348.8" id="76,33" style=""></path><path d="M 328.0 228.2 L 323.8 228.2 L 323.8 348.8" id="78,34" style=""></path><path d="M 328.0 228.2 L 332.3 228.2 L 332.3 348.8" id="78,35" style=""></path><path d="M 319.6 137.9 L 340.7 137.9 L 340.7 348.8" id="81,36" style=""></path><path d="M 355.5 168.0 L 349.2 168.0 L 349.2 348.8" id="85,37" style=""></path><path d="M 361.9 198.1 L 357.6 198.1 L 357.6 348.8" id="84,38" style=""></path><path d="M 361.9 198.1 L 366.1 198.1 L 366.1 348.8" id="84,39" style=""></path><path d="M 365.0 137.9 L 374.6 137.9 L 374.6 348.8" id="86,40" style=""></path><path d="M 374.0 107.7 L 383.0 107.7 L 383.0 348.8" id="87,41" style=""></path><path d="M 406.0 107.7 L 391.5 107.7 L 391.5 348.8" id="92,42" style=""></path><path d="M 407.3 168.0 L 399.9 168.0 L 399.9 348.8" id="90,43" style=""></path><path d="M 414.7 198.1 L 408.4 198.1 L 408.4 348.8" id="89,44" style=""></path><path d="M 421.1 228.2 L 416.8 228.2 L 416.8 348.8" id="88,45" style=""></path><path d="M 421.1 228.2 L 425.3 228.2 L 425.3 348.8" id="88,46" style=""></path><path d="M 420.5 137.9 L 433.8 137.9 L 433.8 348.8" id="91,47" style=""></path><path d="M 55.3 168.0 L 48.9 168.0 L 48.9 198.1" id="49,48" style=""></path><path d="M 45.8 137.9 L 55.3 137.9 L 55.3 168.0" id="50,49" style=""></path><path d="M 74.4 107.7 L 45.8 107.7 L 45.8 137.9" id="62,50" style=""></path><path d="M 80.6 168.0 L 74.3 168.0 L 74.3 198.1" id="52,51" style=""></path><path d="M 103.0 137.9 L 80.6 137.9 L 80.6 168.0" id="61,52" style=""></path><path d="M 101.8 198.1 L 108.1 198.1 L 108.1 228.2" id="54,53" style=""></path><path d="M 125.3 168.0 L 101.8 168.0 L 101.8 198.1" id="60,54" style=""></path><path d="M 131.4 258.4 L 125.0 258.4 L 125.0 288.5" id="56,55" style=""></path><path d="M 138.8 228.2 L 131.4 228.2 L 131.4 258.4" id="57,56" style=""></path><path d="M 148.8 198.1 L 138.8 198.1 L 138.8 228.2" id="59,57" style=""></path><path d="M 148.8 198.1 L 158.9 198.1 L 158.9 228.2" id="59,58" style=""></path><path d="M 125.3 168.0 L 148.8 168.0 L 148.8 198.1" id="60,59" style=""></path><path d="M 103.0 137.9 L 125.3 137.9 L 125.3 168.0" id="61,60" style=""></path><path d="M 74.4 107.7 L 103.0 107.7 L 103.0 137.9" id="62,61" style=""></path><path d="M 167.0 77.6 L 74.4 77.6 L 74.4 107.7" id="83,62" style=""></path><path d="M 199.6 137.9 L 175.8 137.9 L 175.8 168.0" id="74,63" style=""></path><path d="M 199.1 228.2 L 192.7 228.2 L 192.7 258.4" id="65,64" style=""></path><path d="M 206.5 198.1 L 199.1 198.1 L 199.1 228.2" id="66,65" style=""></path><path d="M 223.5 168.0 L 206.5 168.0 L 206.5 198.1" id="73,66" style=""></path><path d="M 241.3 288.5 L 235.0 288.5 L 235.0 318.6" id="68,67" style=""></path><path d="M 248.7 258.4 L 241.3 258.4 L 241.3 288.5" id="69,68" style=""></path><path d="M 258.8 228.2 L 248.7 228.2 L 248.7 258.4" id="71,69" style=""></path><path d="M 258.8 228.2 L 268.8 228.2 L 268.8 258.4" id="71,70" style=""></path><path d="M 240.6 198.1 L 258.8 198.1 L 258.8 228.2" id="72,71" style=""></path><path d="M 223.5 168.0 L 240.6 168.0 L 240.6 198.1" id="73,72" style=""></path><path d="M 199.6 137.9 L 223.5 137.9 L 223.5 168.0" id="74,73" style=""></path><path d="M 259.6 107.7 L 199.6 107.7 L 199.6 137.9" id="82,74" style=""></path><path d="M 302.7 228.2 L 294.2 228.2 L 294.2 258.4" id="77,75" style=""></path><path d="M 302.7 228.2 L 311.1 228.2 L 311.1 258.4" id="77,76" style=""></path><path d="M 315.3 198.1 L 302.7 198.1 L 302.7 228.2" id="79,77" style=""></path><path d="M 315.3 198.1 L 328.0 198.1 L 328.0 228.2" id="79,78" style=""></path><path d="M 298.4 168.0 L 315.3 168.0 L 315.3 198.1" id="80,79" style=""></path><path d="M 319.6 137.9 L 298.4 137.9 L 298.4 168.0" id="81,80" style=""></path><path d="M 259.6 107.7 L 319.6 107.7 L 319.6 137.9" id="82,81" style=""></path><path d="M 167.0 77.6 L 259.6 77.6 L 259.6 107.7" id="83,82" style=""></path><path d="M 278.5 47.5 L 167.0 47.5 L 167.0 77.6" id="94,83" style=""></path><path d="M 355.5 168.0 L 361.9 168.0 L 361.9 198.1" id="85,84" style=""></path><path d="M 365.0 137.9 L 355.5 137.9 L 355.5 168.0" id="86,85" style=""></path><path d="M 374.0 107.7 L 365.0 107.7 L 365.0 137.9" id="87,86" style=""></path><path d="M 390.0 77.6 L 374.0 77.6 L 374.0 107.7" id="93,87" style=""></path><path d="M 414.7 198.1 L 421.1 198.1 L 421.1 228.2" id="89,88" style=""></path><path d="M 407.3 168.0 L 414.7 168.0 L 414.7 198.1" id="90,89" style=""></path><path d="M 420.5 137.9 L 407.3 137.9 L 407.3 168.0" id="91,90" style=""></path><path d="M 406.0 107.7 L 420.5 107.7 L 420.5 137.9" id="92,91" style=""></path><path d="M 390.0 77.6 L 406.0 77.6 L 406.0 107.7" id="93,92" style=""></path><path d="M 278.5 47.5 L 390.0 47.5 L 390.0 77.6" id="94,93" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g></g><g class="toytree-mark-PieCharts" id="tf9c40bb8dcfa46d08959beb512785234"><g id="pie-0" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(36.2422,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-1" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(44.7000,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-2" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(53.1578,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-3" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(61.6156,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-4" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(70.0733,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-5" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(78.5311,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-6" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(86.9889,348.7652) rotate(-45)"><title>0, 1</title><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="2.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-7" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(95.4467,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-8" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(103.9045,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-9" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(112.3622,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-10" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(120.8200,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-11" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(129.2778,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-12" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(137.7356,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-13" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(146.1933,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-14" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(154.6511,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-15" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(163.1089,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-16" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(171.5667,348.7652) rotate(-45)"><title>0, 1</title><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="2.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-17" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(180.0244,348.7652) rotate(-45)"><title>0, 1</title><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="2.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-18" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(188.4822,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-19" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(196.9400,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-20" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(205.3978,348.7652) rotate(-45)"><title>0, 1</title><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="2.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-21" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(213.8556,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-22" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(222.3133,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-23" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(230.7711,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-24" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(239.2289,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-25" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(247.6867,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-26" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(256.1444,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-27" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(264.6022,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-28" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(273.0600,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-29" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(281.5178,348.7652) rotate(-45)"><title>0, 1</title><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="2.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-30" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(289.9756,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-31" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(298.4333,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-32" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(306.8911,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-33" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(315.3489,348.7652) rotate(-45)"><title>0, 1</title><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="2.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-34" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(323.8067,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-35" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(332.2644,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-36" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(340.7222,348.7652) rotate(-45)"><title>0, 1</title><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="2.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-37" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(349.1800,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-38" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(357.6378,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-39" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(366.0955,348.7652) rotate(-45)"><title>0, 1</title><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="2.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-40" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(374.5533,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-41" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(383.0111,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-42" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(391.4689,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-43" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(399.9267,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-44" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(408.3844,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-45" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(416.8422,348.7652) rotate(-45)"><title>0, 1</title><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="2.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-46" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(425.3000,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-47" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(433.7578,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-48" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(48.9289,198.1174) rotate(-45)"><title>0.555729, 0.444271</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -4.696596 -1.7152224999999999 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.696596 -1.7152224999999999 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-49" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(55.2722,167.9879) rotate(-45)"><title>0.58164, 0.41836</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -4.3564855 -2.4537795 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.3564855 -2.4537795 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-50" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(45.7572,137.8583) rotate(-45)"><title>0.570559, 0.429441</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -4.516633 -2.1447675 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.516633 -2.1447675 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-51" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(74.3022,198.1174) rotate(-45)"><title>0.904473, 0.0955271</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 4.126073 -2.8240965 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.126073 -2.8240965 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-52" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(80.6456,167.9879) rotate(-45)"><title>0.87463, 0.12537</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 3.5273054999999998 -3.5437435 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 3.5273054999999998 -3.5437435 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-53" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(108.1333,228.2470) rotate(-45)"><title>0.958779, 0.0412213</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 4.8332315 -1.2805749999999998 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.8332315 -1.2805749999999998 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-54" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(101.7900,198.1174) rotate(-45)"><title>0.948382, 0.0516177</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 4.7393325 -1.593338 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.7393325 -1.593338 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-55" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(125.0489,288.5061) rotate(-45)"><title>0.992387, 0.00761309</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 4.9942805 -0.23908100000000002 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9942805 -0.23908100000000002 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-56" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(131.3922,258.3765) rotate(-45)"><title>0.988432, 0.0115678</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 4.986799 -0.3630945 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.986799 -0.3630945 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-57" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(138.7928,228.2470) rotate(-45)"><title>0.980013, 0.0199874</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 4.960623 -0.6262734999999999 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.960623 -0.6262734999999999 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-58" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(158.8800,228.2470) rotate(-45)"><title>0.969024, 0.0309759</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 4.905599 -0.9670040000000001 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.905599 -0.9670040000000001 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-59" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(148.8364,198.1174) rotate(-45)"><title>0.966124, 0.0338762</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 4.8871635 -1.056235 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.8871635 -1.056235 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-60" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(125.3132,167.9879) rotate(-45)"><title>0.926899, 0.0731014</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 4.481793 -2.2166485 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.481793 -2.2166485 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-61" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(102.9794,137.8583) rotate(-45)"><title>0.81525, 0.18475</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 1.9929335000000001 -4.585653499999999 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 1.9929335000000001 -4.585653499999999 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-62" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(74.3683,107.7287) rotate(-45)"><title>0.524772, 0.475228</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -4.939555 -0.775112 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.939555 -0.775112 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-63" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(175.7956,167.9879) rotate(-45)"><title>0.228648, 0.771352</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 0.6687949999999999 4.9550695000000005 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 0.6687949999999999 4.9550695000000005 A 5.0 5.0 0 1 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-64" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(192.7111,258.3765) rotate(-45)"><title>0.657851, 0.342149</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -2.7358884999999997 -4.1850819999999995 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -2.7358884999999997 -4.1850819999999995 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-65" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(199.0544,228.2470) rotate(-45)"><title>0.317997, 0.682003</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 -2.0718025 4.5505645 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -2.0718025 4.5505645 A 5.0 5.0 0 1 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-66" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(206.4550,198.1174) rotate(-45)"><title>0.270848, 0.729152</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 -0.653084 4.957164499999999 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -0.653084 4.957164499999999 A 5.0 5.0 0 1 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-67" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(235.0000,318.6356) rotate(-45)"><title>0.997375, 0.00262516</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 4.99932 -0.082468 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.99932 -0.082468 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-68" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(241.3433,288.5061) rotate(-45)"><title>0.988198, 0.0118017</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 4.98626 -0.370423 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.98626 -0.370423 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-69" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(248.7439,258.3765) rotate(-45)"><title>0.961113, 0.0388866</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 4.851496 -1.20954 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.851496 -1.20954 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-70" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(268.8311,258.3765) rotate(-45)"><title>0.941584, 0.0584161</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 4.66697 -1.7942665 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.66697 -1.7942665 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-71" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(258.7875,228.2470) rotate(-45)"><title>0.896157, 0.103843</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 3.9729419999999998 -3.035742 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 3.9729419999999998 -3.035742 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-72" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(240.5504,198.1174) rotate(-45)"><title>0.679773, 0.320227</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -2.1353355 -4.5210995 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -2.1353355 -4.5210995 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-73" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(223.5027,167.9879) rotate(-45)"><title>0.285708, 0.714292</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 -1.1124 4.8746865 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -1.1124 4.8746865 A 5.0 5.0 0 1 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-74" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(199.6491,137.8583) rotate(-45)"><title>0.221102, 0.778898</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 0.9028849999999999 4.9178045 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 0.9028849999999999 4.9178045 A 5.0 5.0 0 1 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-75" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(294.2044,258.3765) rotate(-45)"><title>0.750448, 0.249552</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 0.0140865 -4.99998 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 0.0140865 -4.99998 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-76" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(311.1200,258.3765) rotate(-45)"><title>0.466417, 0.533583</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 -4.889098499999999 1.0472415 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.889098499999999 1.0472415 A 5.0 5.0 0 1 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-77" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(302.6622,228.2470) rotate(-45)"><title>0.506601, 0.493399</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -4.9957005 -0.207311 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.9957005 -0.207311 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-78" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(328.0355,228.2470) rotate(-45)"><title>0.67133, 0.32867</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -2.3720735 -4.4015075 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -2.3720735 -4.4015075 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-79" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(315.3489,198.1174) rotate(-45)"><title>0.459318, 0.540682</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 -4.837547 1.264176 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.837547 1.264176 A 5.0 5.0 0 1 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-80" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(298.4333,167.9879) rotate(-45)"><title>0.290865, 0.709135</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 -1.2697495 4.836087 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -1.2697495 4.836087 A 5.0 5.0 0 1 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-81" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(319.5778,137.8583) rotate(-45)"><title>0.23867, 0.76133</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 0.355641 4.987336 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 0.355641 4.987336 A 5.0 5.0 0 1 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-82" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(259.6135,107.7287) rotate(-45)"><title>0.212829, 0.787171</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 1.15716 4.8642555 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 1.15716 4.8642555 A 5.0 5.0 0 1 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-83" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(166.9909,77.5992) rotate(-45)"><title>0.258017, 0.741983</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 -0.2517565 4.993658 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -0.2517565 4.993658 A 5.0 5.0 0 1 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-84" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(361.8667,198.1174) rotate(-45)"><title>0.888587, 0.111413</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 3.824129 -3.221186 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 3.824129 -3.221186 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-85" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(355.5233,167.9879) rotate(-45)"><title>0.854097, 0.145903</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 3.0420730000000002 -3.9680965 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 3.0420730000000002 -3.9680965 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-86" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(365.0383,137.8583) rotate(-45)"><title>0.781983, 0.218017</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 0.9980120000000001 -4.899385 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 0.9980120000000001 -4.899385 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-87" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(374.0247,107.7287) rotate(-45)"><title>0.66536, 0.33464</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -2.5354755 -4.3094505 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -2.5354755 -4.3094505 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-88" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(421.0711,228.2470) rotate(-45)"><title>0.597485, 0.402515</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -4.091024 -2.874634 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.091024 -2.874634 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-89" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(414.7278,198.1174) rotate(-45)"><title>0.652046, 0.347954</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -2.8866855000000005 -4.0825295 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -2.8866855000000005 -4.0825295 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-90" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(407.3272,167.9879) rotate(-45)"><title>0.663375, 0.336625</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -2.5890045 -4.277506 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -2.5890045 -4.277506 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-91" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(420.5425,137.8583) rotate(-45)"><title>0.641385, 0.358615</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -3.1534845000000002 -3.8801465000000004 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -3.1534845000000002 -3.8801465000000004 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-92" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(406.0057,107.7287) rotate(-45)"><title>0.585583, 0.414417</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -4.2943535 -2.5609625000000005 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.2943535 -2.5609625000000005 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-93" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(390.0152,77.5992) rotate(-45)"><title>0.4889, 0.5111</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 -4.9878455 0.348421 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.9878455 0.348421 A 5.0 5.0 0 1 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-94" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(278.5030,47.4696) rotate(-45)"><title>0.402596, 0.597404</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 -4.0924885 2.872549 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.0924885 2.872549 A 5.0 5.0 0 1 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g></g></g><g transform="translate(235.0,37.0)"><text x="-84.41300000000001" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">defence: absent / present</text></g></g><g class="toyplot-coordinates-Cartesian" id="tb7237ec862684ed887d6f94812afa8f8"><clipPath id="t200e6891ec204e94b4e94b14ef897d81"><rect x="475.2422360248448" y="45.0" width="399.99999999999994" height="305.0"></rect></clipPath><g clip-path="url(#t200e6891ec204e94b4e94b14ef897d81)"></g><g class="toyplot-coordinates-Axis" id="t27815beb9d9f42979b77e69c32bcc37c" transform="translate(475.2422360248448,350.0)rotate(-90.0)"><line x1="1.2348178137651824" y1="0" x2="302.5303643724697" y2="0" style=""></line><g><line x1="1.2348178137651824" y1="0" x2="1.2348178137651824" y2="5.0" style=""></line><line x1="101.6666666666667" y1="0" x2="101.6666666666667" y2="5.0" style=""></line><line x1="202.09851551956817" y1="0" x2="202.09851551956817" y2="5.0" style=""></line><line x1="302.5303643724697" y1="0" x2="302.5303643724697" y2="5.0" style=""></line></g><g><g transform="translate(1.2348178137651824,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(101.6666666666667,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(202.09851551956817,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(302.5303643724697,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t02c3d7dcefc4465c93e006fe21a3226a"><clipPath id="t42162ee3e9ed41dbb444fcbc2767747e"><rect x="480.0" y="35.0" width="420.0" height="325.0"></rect></clipPath><g clip-path="url(#t42162ee3e9ed41dbb444fcbc2767747e)"><g class="toytree-mark-Toytree" id="t2f0f2a03f194451eae4329cb59cb0aaf"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 500.8 137.9 L 491.2 137.9 L 491.2 348.8" id="50,0" style=""></path><path d="M 503.9 198.1 L 499.7 198.1 L 499.7 348.8" id="48,1" style=""></path><path d="M 503.9 198.1 L 508.2 198.1 L 508.2 348.8" id="48,2" style=""></path><path d="M 510.3 168.0 L 516.6 168.0 L 516.6 348.8" id="49,3" style=""></path><path d="M 529.3 198.1 L 525.1 198.1 L 525.1 348.8" id="51,4" style=""></path><path d="M 529.3 198.1 L 533.5 198.1 L 533.5 348.8" id="51,5" style=""></path><path d="M 535.6 168.0 L 542.0 168.0 L 542.0 348.8" id="52,6" style=""></path><path d="M 556.8 198.1 L 550.4 198.1 L 550.4 348.8" id="54,7" style=""></path><path d="M 563.1 228.2 L 558.9 228.2 L 558.9 348.8" id="53,8" style=""></path><path d="M 563.1 228.2 L 567.4 228.2 L 567.4 348.8" id="53,9" style=""></path><path d="M 580.0 288.5 L 575.8 288.5 L 575.8 348.8" id="55,10" style=""></path><path d="M 580.0 288.5 L 584.3 288.5 L 584.3 348.8" id="55,11" style=""></path><path d="M 586.4 258.4 L 592.7 258.4 L 592.7 348.8" id="56,12" style=""></path><path d="M 593.8 228.2 L 601.2 228.2 L 601.2 348.8" id="57,13" style=""></path><path d="M 613.9 228.2 L 609.7 228.2 L 609.7 348.8" id="58,14" style=""></path><path d="M 613.9 228.2 L 618.1 228.2 L 618.1 348.8" id="58,15" style=""></path><path d="M 630.8 168.0 L 626.6 168.0 L 626.6 348.8" id="63,16" style=""></path><path d="M 630.8 168.0 L 635.0 168.0 L 635.0 348.8" id="63,17" style=""></path><path d="M 647.7 258.4 L 643.5 258.4 L 643.5 348.8" id="64,18" style=""></path><path d="M 647.7 258.4 L 651.9 258.4 L 651.9 348.8" id="64,19" style=""></path><path d="M 654.1 228.2 L 660.4 228.2 L 660.4 348.8" id="65,20" style=""></path><path d="M 661.5 198.1 L 668.9 198.1 L 668.9 348.8" id="66,21" style=""></path><path d="M 695.6 198.1 L 677.3 198.1 L 677.3 348.8" id="72,22" style=""></path><path d="M 690.0 318.6 L 685.8 318.6 L 685.8 348.8" id="67,23" style=""></path><path d="M 690.0 318.6 L 694.2 318.6 L 694.2 348.8" id="67,24" style=""></path><path d="M 696.3 288.5 L 702.7 288.5 L 702.7 348.8" id="68,25" style=""></path><path d="M 703.7 258.4 L 711.1 258.4 L 711.1 348.8" id="69,26" style=""></path><path d="M 723.8 258.4 L 719.6 258.4 L 719.6 348.8" id="70,27" style=""></path><path d="M 723.8 258.4 L 728.1 258.4 L 728.1 348.8" id="70,28" style=""></path><path d="M 753.4 168.0 L 736.5 168.0 L 736.5 348.8" id="80,29" style=""></path><path d="M 749.2 258.4 L 745.0 258.4 L 745.0 348.8" id="75,30" style=""></path><path d="M 749.2 258.4 L 753.4 258.4 L 753.4 348.8" id="75,31" style=""></path><path d="M 766.1 258.4 L 761.9 258.4 L 761.9 348.8" id="76,32" style=""></path><path d="M 766.1 258.4 L 770.3 258.4 L 770.3 348.8" id="76,33" style=""></path><path d="M 783.0 228.2 L 778.8 228.2 L 778.8 348.8" id="78,34" style=""></path><path d="M 783.0 228.2 L 787.3 228.2 L 787.3 348.8" id="78,35" style=""></path><path d="M 774.6 137.9 L 795.7 137.9 L 795.7 348.8" id="81,36" style=""></path><path d="M 810.5 168.0 L 804.2 168.0 L 804.2 348.8" id="85,37" style=""></path><path d="M 816.9 198.1 L 812.6 198.1 L 812.6 348.8" id="84,38" style=""></path><path d="M 816.9 198.1 L 821.1 198.1 L 821.1 348.8" id="84,39" style=""></path><path d="M 820.0 137.9 L 829.6 137.9 L 829.6 348.8" id="86,40" style=""></path><path d="M 829.0 107.7 L 838.0 107.7 L 838.0 348.8" id="87,41" style=""></path><path d="M 861.0 107.7 L 846.5 107.7 L 846.5 348.8" id="92,42" style=""></path><path d="M 862.3 168.0 L 854.9 168.0 L 854.9 348.8" id="90,43" style=""></path><path d="M 869.7 198.1 L 863.4 198.1 L 863.4 348.8" id="89,44" style=""></path><path d="M 876.1 228.2 L 871.8 228.2 L 871.8 348.8" id="88,45" style=""></path><path d="M 876.1 228.2 L 880.3 228.2 L 880.3 348.8" id="88,46" style=""></path><path d="M 875.5 137.9 L 888.8 137.9 L 888.8 348.8" id="91,47" style=""></path><path d="M 510.3 168.0 L 503.9 168.0 L 503.9 198.1" id="49,48" style=""></path><path d="M 500.8 137.9 L 510.3 137.9 L 510.3 168.0" id="50,49" style=""></path><path d="M 529.4 107.7 L 500.8 107.7 L 500.8 137.9" id="62,50" style=""></path><path d="M 535.6 168.0 L 529.3 168.0 L 529.3 198.1" id="52,51" style=""></path><path d="M 558.0 137.9 L 535.6 137.9 L 535.6 168.0" id="61,52" style=""></path><path d="M 556.8 198.1 L 563.1 198.1 L 563.1 228.2" id="54,53" style=""></path><path d="M 580.3 168.0 L 556.8 168.0 L 556.8 198.1" id="60,54" style=""></path><path d="M 586.4 258.4 L 580.0 258.4 L 580.0 288.5" id="56,55" style=""></path><path d="M 593.8 228.2 L 586.4 228.2 L 586.4 258.4" id="57,56" style=""></path><path d="M 603.8 198.1 L 593.8 198.1 L 593.8 228.2" id="59,57" style=""></path><path d="M 603.8 198.1 L 613.9 198.1 L 613.9 228.2" id="59,58" style=""></path><path d="M 580.3 168.0 L 603.8 168.0 L 603.8 198.1" id="60,59" style=""></path><path d="M 558.0 137.9 L 580.3 137.9 L 580.3 168.0" id="61,60" style=""></path><path d="M 529.4 107.7 L 558.0 107.7 L 558.0 137.9" id="62,61" style=""></path><path d="M 622.0 77.6 L 529.4 77.6 L 529.4 107.7" id="83,62" style=""></path><path d="M 654.6 137.9 L 630.8 137.9 L 630.8 168.0" id="74,63" style=""></path><path d="M 654.1 228.2 L 647.7 228.2 L 647.7 258.4" id="65,64" style=""></path><path d="M 661.5 198.1 L 654.1 198.1 L 654.1 228.2" id="66,65" style=""></path><path d="M 678.5 168.0 L 661.5 168.0 L 661.5 198.1" id="73,66" style=""></path><path d="M 696.3 288.5 L 690.0 288.5 L 690.0 318.6" id="68,67" style=""></path><path d="M 703.7 258.4 L 696.3 258.4 L 696.3 288.5" id="69,68" style=""></path><path d="M 713.8 228.2 L 703.7 228.2 L 703.7 258.4" id="71,69" style=""></path><path d="M 713.8 228.2 L 723.8 228.2 L 723.8 258.4" id="71,70" style=""></path><path d="M 695.6 198.1 L 713.8 198.1 L 713.8 228.2" id="72,71" style=""></path><path d="M 678.5 168.0 L 695.6 168.0 L 695.6 198.1" id="73,72" style=""></path><path d="M 654.6 137.9 L 678.5 137.9 L 678.5 168.0" id="74,73" style=""></path><path d="M 714.6 107.7 L 654.6 107.7 L 654.6 137.9" id="82,74" style=""></path><path d="M 757.7 228.2 L 749.2 228.2 L 749.2 258.4" id="77,75" style=""></path><path d="M 757.7 228.2 L 766.1 228.2 L 766.1 258.4" id="77,76" style=""></path><path d="M 770.3 198.1 L 757.7 198.1 L 757.7 228.2" id="79,77" style=""></path><path d="M 770.3 198.1 L 783.0 198.1 L 783.0 228.2" id="79,78" style=""></path><path d="M 753.4 168.0 L 770.3 168.0 L 770.3 198.1" id="80,79" style=""></path><path d="M 774.6 137.9 L 753.4 137.9 L 753.4 168.0" id="81,80" style=""></path><path d="M 714.6 107.7 L 774.6 107.7 L 774.6 137.9" id="82,81" style=""></path><path d="M 622.0 77.6 L 714.6 77.6 L 714.6 107.7" id="83,82" style=""></path><path d="M 733.5 47.5 L 622.0 47.5 L 622.0 77.6" id="94,83" style=""></path><path d="M 810.5 168.0 L 816.9 168.0 L 816.9 198.1" id="85,84" style=""></path><path d="M 820.0 137.9 L 810.5 137.9 L 810.5 168.0" id="86,85" style=""></path><path d="M 829.0 107.7 L 820.0 107.7 L 820.0 137.9" id="87,86" style=""></path><path d="M 845.0 77.6 L 829.0 77.6 L 829.0 107.7" id="93,87" style=""></path><path d="M 869.7 198.1 L 876.1 198.1 L 876.1 228.2" id="89,88" style=""></path><path d="M 862.3 168.0 L 869.7 168.0 L 869.7 198.1" id="90,89" style=""></path><path d="M 875.5 137.9 L 862.3 137.9 L 862.3 168.0" id="91,90" style=""></path><path d="M 861.0 107.7 L 875.5 107.7 L 875.5 137.9" id="92,91" style=""></path><path d="M 845.0 77.6 L 861.0 77.6 L 861.0 107.7" id="93,92" style=""></path><path d="M 733.5 47.5 L 845.0 47.5 L 845.0 77.6" id="94,93" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g></g><g class="toytree-mark-PieCharts" id="tdab5718272c4472387e35c27ea84270e"><g id="pie-0" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(491.2422,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-1" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(499.7000,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-2" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(508.1578,348.7652) rotate(-45)"><title>0, 1</title><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="2.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-3" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(516.6156,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-4" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(525.0733,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-5" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(533.5311,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-6" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(541.9889,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-7" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(550.4467,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-8" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(558.9045,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-9" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(567.3622,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-10" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(575.8200,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-11" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(584.2778,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-12" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(592.7356,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-13" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(601.1933,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-14" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(609.6511,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-15" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(618.1089,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-16" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(626.5667,348.7652) rotate(-45)"><title>0, 1</title><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="2.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-17" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(635.0244,348.7652) rotate(-45)"><title>0, 1</title><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="2.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-18" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(643.4822,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-19" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(651.9400,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-20" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(660.3978,348.7652) rotate(-45)"><title>0, 1</title><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="2.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-21" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(668.8556,348.7652) rotate(-45)"><title>0, 1</title><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="2.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-22" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(677.3133,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-23" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(685.7711,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-24" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(694.2289,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-25" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(702.6867,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-26" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(711.1444,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-27" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(719.6022,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-28" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(728.0600,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-29" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(736.5178,348.7652) rotate(-45)"><title>0, 1</title><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="2.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-30" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(744.9756,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-31" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(753.4333,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-32" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(761.8911,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-33" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(770.3489,348.7652) rotate(-45)"><title>0, 1</title><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="2.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-34" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(778.8067,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-35" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(787.2644,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-36" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(795.7222,348.7652) rotate(-45)"><title>0, 1</title><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="2.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-37" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(804.1800,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-38" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(812.6378,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-39" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(821.0955,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-40" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(829.5533,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-41" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(838.0111,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-42" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(846.4689,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-43" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(854.9267,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-44" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(863.3844,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-45" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(871.8422,348.7652) rotate(-45)"><title>0, 1</title><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="2.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-46" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(880.3000,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-47" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(888.7578,348.7652) rotate(-45)"><title>1, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-48" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(503.9289,198.1174) rotate(-45)"><title>0.528967, 0.471033</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -4.9174125 -0.9050170000000001 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.9174125 -0.9050170000000001 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-49" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(510.2722,167.9879) rotate(-45)"><title>0.5385, 0.4615</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -4.854423 -1.1977395 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.854423 -1.1977395 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-50" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(500.7572,137.8583) rotate(-45)"><title>0.523169, 0.476831</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -4.9471110000000005 -0.7253225000000001 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.9471110000000005 -0.7253225000000001 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-51" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(529.3022,198.1174) rotate(-45)"><title>0.902146, 0.0978539</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 4.0843445 -2.8841165 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.0843445 -2.8841165 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-52" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(535.6456,167.9879) rotate(-45)"><title>0.866686, 0.133314</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 3.346098 -3.7153235000000002 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 3.346098 -3.7153235000000002 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-53" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(563.1333,228.2470) rotate(-45)"><title>0.963126, 0.0368738</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 4.8664045 -1.1480890000000001 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.8664045 -1.1480890000000001 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-54" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(556.7900,198.1174) rotate(-45)"><title>0.947241, 0.0527588</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 4.7277875 -1.627276 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.7277875 -1.627276 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-55" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(580.0489,288.5061) rotate(-45)"><title>0.995376, 0.00462406</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 4.99789 -0.14524900000000002 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.99789 -0.14524900000000002 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-56" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(586.3922,258.3765) rotate(-45)"><title>0.991244, 0.00875619</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 4.992435 -0.274945 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.992435 -0.274945 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-57" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(593.7928,228.2470) rotate(-45)"><title>0.981869, 0.0181307</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 4.9675915 -0.568361 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9675915 -0.568361 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-58" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(613.8800,228.2470) rotate(-45)"><title>0.974222, 0.0257779</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 4.93456 -0.8062999999999999 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.93456 -0.8062999999999999 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-59" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(603.8364,198.1174) rotate(-45)"><title>0.963704, 0.0362957</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 4.8705425 -1.1304045 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.8705425 -1.1304045 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-60" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(580.3132,167.9879) rotate(-45)"><title>0.916276, 0.0837245</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 4.3239705 -2.5106335 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.3239705 -2.5106335 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-61" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(557.9794,137.8583) rotate(-45)"><title>0.791129, 0.208871</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 1.277785 -4.83397 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 1.277785 -4.83397 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-62" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(529.3683,107.7287) rotate(-45)"><title>0.48864, 0.51136</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 -4.98727 0.35656699999999997 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.98727 0.35656699999999997 A 5.0 5.0 0 1 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-63" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(630.7956,167.9879) rotate(-45)"><title>0.107559, 0.892441</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 3.9009905 3.1276625000000005 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 3.9009905 3.1276625000000005 A 5.0 5.0 0 1 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-64" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(647.7111,258.3765) rotate(-45)"><title>0.578487, 0.421513</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -4.4042385 -2.3669985 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.4042385 -2.3669985 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-65" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(654.0544,228.2470) rotate(-45)"><title>0.175817, 0.824183</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 2.2470445 4.466631 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 2.2470445 4.466631 A 5.0 5.0 0 1 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-66" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(661.4550,198.1174) rotate(-45)"><title>0.143754, 0.856246</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 3.0953805 3.9266550000000002 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 3.0953805 3.9266550000000002 A 5.0 5.0 0 1 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-67" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(690.0000,318.6356) rotate(-45)"><title>0.997976, 0.00202366</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 4.999596 -0.0635735 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.999596 -0.0635735 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-68" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(696.3433,288.5061) rotate(-45)"><title>0.987902, 0.0120978</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 4.985562 -0.37969749999999997 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.985562 -0.37969749999999997 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-69" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(703.7439,258.3765) rotate(-45)"><title>0.954982, 0.0450179</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 4.801311999999999 -1.3954944999999999 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.801311999999999 -1.3954944999999999 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-70" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(723.8311,258.3765) rotate(-45)"><title>0.933961, 0.0660386</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 4.5757175 -2.015641 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.5757175 -2.015641 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-71" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(713.7875,228.2470) rotate(-45)"><title>0.873424, 0.126576</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 3.5003585 -3.5703629999999995 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 3.5003585 -3.5703629999999995 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-72" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(695.5504,198.1174) rotate(-45)"><title>0.612006, 0.387994</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -3.8120985000000003 -3.2354139999999996 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -3.8120985000000003 -3.2354139999999996 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-73" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(678.5027,167.9879) rotate(-45)"><title>0.16318, 0.83682</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 2.5942665 4.2743165 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 2.5942665 4.2743165 A 5.0 5.0 0 1 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-74" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(654.6491,137.8583) rotate(-45)"><title>0.141823, 0.858177</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 3.142778 3.8888235 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 3.142778 3.8888235 A 5.0 5.0 0 1 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-75" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(749.2044,258.3765) rotate(-45)"><title>0.694829, 0.305171</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -1.6987455000000002 -4.7025805 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -1.6987455000000002 -4.7025805 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-76" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(766.1200,258.3765) rotate(-45)"><title>0.39586, 0.60414</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 -3.9672695000000004 3.043152 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -3.9672695000000004 3.043152 A 5.0 5.0 0 1 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-77" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(757.6622,228.2470) rotate(-45)"><title>0.404516, 0.595484</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 -4.126837 2.82298 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.126837 2.82298 A 5.0 5.0 0 1 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-78" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(783.0355,228.2470) rotate(-45)"><title>0.597649, 0.402351</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -4.0880495 -2.878863 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.0880495 -2.878863 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-79" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(770.3489,198.1174) rotate(-45)"><title>0.345965, 0.654035</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 -2.8354459999999997 4.118282 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -2.8354459999999997 4.118282 A 5.0 5.0 0 1 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-80" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(753.4333,167.9879) rotate(-45)"><title>0.170903, 0.829097</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 2.3838785000000002 4.395125 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 2.3838785000000002 4.395125 A 5.0 5.0 0 1 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-81" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(774.5778,137.8583) rotate(-45)"><title>0.157237, 0.842763</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 2.75202 4.174492 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 2.75202 4.174492 A 5.0 5.0 0 1 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-82" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(714.6135,107.7287) rotate(-45)"><title>0.203267, 0.796733</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 1.4471675 4.7859905000000005 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 1.4471675 4.7859905000000005 A 5.0 5.0 0 1 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-83" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(621.9909,77.5992) rotate(-45)"><title>0.290656, 0.709344</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 -1.263404 4.8377485 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -1.263404 4.8377485 A 5.0 5.0 0 1 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-84" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(816.8667,198.1174) rotate(-45)"><title>0.897548, 0.102452</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 3.9993309999999997 -3.0008915000000003 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 3.9993309999999997 -3.0008915000000003 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-85" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(810.5233,167.9879) rotate(-45)"><title>0.844265, 0.155735</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 2.7912975 -4.148332 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 2.7912975 -4.148332 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-86" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(820.0383,137.8583) rotate(-45)"><title>0.759748, 0.240252</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 0.3060455 -4.9906250000000005 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 0.3060455 -4.9906250000000005 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-87" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(829.0247,107.7287) rotate(-45)"><title>0.642437, 0.357563</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -3.1277500000000003 -3.9009205000000002 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -3.1277500000000003 -3.9009205000000002 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-88" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(876.0711,228.2470) rotate(-45)"><title>0.60543, 0.39457</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -3.9424815000000004 -3.0751980000000003 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -3.9424815000000004 -3.0751980000000003 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-89" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(869.7278,198.1174) rotate(-45)"><title>0.633159, 0.366841</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -3.3497285 -3.7120504999999997 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -3.3497285 -3.7120504999999997 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-90" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(862.3272,167.9879) rotate(-45)"><title>0.631066, 0.368934</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -3.3982384999999997 -3.6676930000000003 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -3.3982384999999997 -3.6676930000000003 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-91" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(875.5425,137.8583) rotate(-45)"><title>0.60481, 0.39519</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -3.9544230000000002 -3.0598265000000002 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -3.9544230000000002 -3.0598265000000002 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-92" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(861.0057,107.7287) rotate(-45)"><title>0.558719, 0.441281</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -4.663543 -1.8031544999999998 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.663543 -1.8031544999999998 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-93" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(845.0152,77.5992) rotate(-45)"><title>0.503877, 0.496123</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -4.9985165 -0.1217935 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.9985165 -0.1217935 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-94" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(733.5030,47.4696) rotate(-45)"><title>0.395417, 0.604583</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 -3.9587830000000004 3.0541835 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -3.9587830000000004 3.0541835 A 5.0 5.0 0 1 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g></g></g><g transform="translate(690.0,37.0)"><text x="-71.96" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">habitat: open / closed</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t89fc6c3c1a8a45e8844ab7ae0f6e946c";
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
        })(modules["toyplot.coordinates.Axis"],"teb8dd3eb5de44de6b348061ba2bb1462",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.024590163934426, "min": -0.012295081967213115}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 305.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t27815beb9d9f42979b77e69c32bcc37c",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.024590163934426, "min": -0.012295081967213115}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 305.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The root table makes the relationship between joint and marginal probabilities explicit. Its row and column sums reproduce the two root pies. Retain the full joint table when asking whether an ancestor had a particular **combination**: multiplying the two marginal probabilities would assume posterior independence and generally gives a different answer. For the same reason, two separately selected marginal modes need not form the most probable joint combination.


```python
root = tree.treenode.idx
root_joint = reconstruction['joint_posterior'].loc[root].to_numpy().reshape(2, 2)
root_table = pd.DataFrame(root_joint, index=state_names['defence'],
                         columns=state_names['habitat'])
root_table['defence marginal'] = root_table.sum(axis=1)
root_table.loc['habitat marginal'] = root_table.sum(axis=0)
root_table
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
      <th>open</th>
      <th>closed</th>
      <th>defence marginal</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>absent</th>
      <td>0.100311</td>
      <td>0.302285</td>
      <td>0.402596</td>
    </tr>
    <tr>
      <th>present</th>
      <td>0.295106</td>
      <td>0.302298</td>
      <td>0.597404</td>
    </tr>
    <tr>
      <th>habitat marginal</th>
      <td>0.395417</td>
      <td>0.604583</td>
      <td>1.000000</td>
    </tr>
  </tbody>
</table>
</div>



The full joint reconstruction below uses four colours. Green and orange identify absent/open and present/closed; blue and pink identify the other combinations. Internal pies are larger than the exact observed tip states so that their uncertainty is easier to inspect. These four-way probabilities retain information that the two marginal panels cannot show on their own.


```python
joint_colors = ['#66c2a5', '#8da0cb', '#e78ac3', '#fc8d62']
canvas, axes, mark = tree.draw(width=860, height=450, layout='d',
    tip_labels=False, scale_bar=True, label='Joint ancestral probabilities')
tree.annotate.add_node_pie_markers(axes,
    reconstruction['joint_posterior'].to_numpy(),
    colors=[toytree.color.ToyColor(color) for color in joint_colors],
    size=[5 if node.is_leaf() else 10 for node in tree],
    mask=False, istroke_width=0.3)
canvas.text([150, 340, 535, 735], [425] * 4, joint_labels,
    fill=joint_colors, style={'font-size': '12px'});

```


<div class="toyplot" id="t1f5a83b0a92f4c91ae2d3608e4961ae3" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="860.0px" height="450.0px" viewBox="0 0 860.0 450.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t253f77f7fdcd47d7b76e5e858b1af287"><g class="toyplot-coordinates-Cartesian" id="t2910b1e46a89476fadf534fc7590e08c"><clipPath id="t73d63d7448454820b6276f490c9fb669"><rect x="35.24590163934427" y="50.0" width="760.0" height="350.0"></rect></clipPath><g clip-path="url(#t73d63d7448454820b6276f490c9fb669)"></g><g class="toyplot-coordinates-Axis" id="t471c517e911441ee864361c5ec84fa19" transform="translate(35.24590163934427,400.0)rotate(-90.0)"><line x1="1.2367491166077738" y1="0" x2="347.52650176678446" y2="0" style=""></line><g><line x1="1.2367491166077738" y1="0" x2="1.2367491166077738" y2="5.0" style=""></line><line x1="116.66666666666666" y1="0" x2="116.66666666666666" y2="5.0" style=""></line><line x1="232.09658421672557" y1="0" x2="232.09658421672557" y2="5.0" style=""></line><line x1="347.52650176678446" y1="0" x2="347.52650176678446" y2="5.0" style=""></line></g><g><g transform="translate(1.2367491166077738,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(116.66666666666666,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(232.09658421672557,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(347.52650176678446,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tcdb66109dd2e4a21a5c89db955479810"><clipPath id="t936fc30178a74a45afd752f25fba6bd2"><rect x="35.0" y="35.0" width="790.0" height="380.0"></rect></clipPath><g clip-path="url(#t936fc30178a74a45afd752f25fba6bd2)"><g class="toytree-mark-Toytree" id="t08c6cec3fffb406c96fd6c2304eb7bd6"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 69.4 156.4 L 51.2 156.4 L 51.2 398.8" id="50,0" style=""></path><path d="M 75.4 225.6 L 67.4 225.6 L 67.4 398.8" id="48,1" style=""></path><path d="M 75.4 225.6 L 83.5 225.6 L 83.5 398.8" id="48,2" style=""></path><path d="M 87.5 191.0 L 99.6 191.0 L 99.6 398.8" id="49,3" style=""></path><path d="M 123.8 225.6 L 115.7 225.6 L 115.7 398.8" id="51,4" style=""></path><path d="M 123.8 225.6 L 131.8 225.6 L 131.8 398.8" id="51,5" style=""></path><path d="M 135.9 191.0 L 147.9 191.0 L 147.9 398.8" id="52,6" style=""></path><path d="M 176.2 225.6 L 164.1 225.6 L 164.1 398.8" id="54,7" style=""></path><path d="M 188.2 260.2 L 180.2 260.2 L 180.2 398.8" id="53,8" style=""></path><path d="M 188.2 260.2 L 196.3 260.2 L 196.3 398.8" id="53,9" style=""></path><path d="M 220.5 329.5 L 212.4 329.5 L 212.4 398.8" id="55,10" style=""></path><path d="M 220.5 329.5 L 228.5 329.5 L 228.5 398.8" id="55,11" style=""></path><path d="M 232.6 294.9 L 244.7 294.9 L 244.7 398.8" id="56,12" style=""></path><path d="M 246.7 260.2 L 260.8 260.2 L 260.8 398.8" id="57,13" style=""></path><path d="M 284.9 260.2 L 276.9 260.2 L 276.9 398.8" id="58,14" style=""></path><path d="M 284.9 260.2 L 293.0 260.2 L 293.0 398.8" id="58,15" style=""></path><path d="M 317.2 191.0 L 309.1 191.0 L 309.1 398.8" id="63,16" style=""></path><path d="M 317.2 191.0 L 325.2 191.0 L 325.2 398.8" id="63,17" style=""></path><path d="M 349.4 294.9 L 341.4 294.9 L 341.4 398.8" id="64,18" style=""></path><path d="M 349.4 294.9 L 357.5 294.9 L 357.5 398.8" id="64,19" style=""></path><path d="M 361.5 260.2 L 373.6 260.2 L 373.6 398.8" id="65,20" style=""></path><path d="M 375.6 225.6 L 389.7 225.6 L 389.7 398.8" id="66,21" style=""></path><path d="M 440.6 225.6 L 405.8 225.6 L 405.8 398.8" id="72,22" style=""></path><path d="M 430.0 364.1 L 421.9 364.1 L 421.9 398.8" id="67,23" style=""></path><path d="M 430.0 364.1 L 438.1 364.1 L 438.1 398.8" id="67,24" style=""></path><path d="M 442.1 329.5 L 454.2 329.5 L 454.2 398.8" id="68,25" style=""></path><path d="M 456.2 294.9 L 470.3 294.9 L 470.3 398.8" id="69,26" style=""></path><path d="M 494.5 294.9 L 486.4 294.9 L 486.4 398.8" id="70,27" style=""></path><path d="M 494.5 294.9 L 502.5 294.9 L 502.5 398.8" id="70,28" style=""></path><path d="M 550.9 191.0 L 518.6 191.0 L 518.6 398.8" id="80,29" style=""></path><path d="M 542.8 294.9 L 534.8 294.9 L 534.8 398.8" id="75,30" style=""></path><path d="M 542.8 294.9 L 550.9 294.9 L 550.9 398.8" id="75,31" style=""></path><path d="M 575.1 294.9 L 567.0 294.9 L 567.0 398.8" id="76,32" style=""></path><path d="M 575.1 294.9 L 583.1 294.9 L 583.1 398.8" id="76,33" style=""></path><path d="M 607.3 260.2 L 599.2 260.2 L 599.2 398.8" id="78,34" style=""></path><path d="M 607.3 260.2 L 615.3 260.2 L 615.3 398.8" id="78,35" style=""></path><path d="M 591.2 156.4 L 631.5 156.4 L 631.5 398.8" id="81,36" style=""></path><path d="M 659.7 191.0 L 647.6 191.0 L 647.6 398.8" id="85,37" style=""></path><path d="M 671.8 225.6 L 663.7 225.6 L 663.7 398.8" id="84,38" style=""></path><path d="M 671.8 225.6 L 679.8 225.6 L 679.8 398.8" id="84,39" style=""></path><path d="M 677.8 156.4 L 695.9 156.4 L 695.9 398.8" id="86,40" style=""></path><path d="M 694.9 121.7 L 712.1 121.7 L 712.1 398.8" id="87,41" style=""></path><path d="M 755.9 121.7 L 728.2 121.7 L 728.2 398.8" id="92,42" style=""></path><path d="M 758.4 191.0 L 744.3 191.0 L 744.3 398.8" id="90,43" style=""></path><path d="M 772.5 225.6 L 760.4 225.6 L 760.4 398.8" id="89,44" style=""></path><path d="M 784.6 260.2 L 776.5 260.2 L 776.5 398.8" id="88,45" style=""></path><path d="M 784.6 260.2 L 792.6 260.2 L 792.6 398.8" id="88,46" style=""></path><path d="M 783.6 156.4 L 808.8 156.4 L 808.8 398.8" id="91,47" style=""></path><path d="M 87.5 191.0 L 75.4 191.0 L 75.4 225.6" id="49,48" style=""></path><path d="M 69.4 156.4 L 87.5 156.4 L 87.5 191.0" id="50,49" style=""></path><path d="M 123.9 121.7 L 69.4 121.7 L 69.4 156.4" id="62,50" style=""></path><path d="M 135.9 191.0 L 123.8 191.0 L 123.8 225.6" id="52,51" style=""></path><path d="M 178.4 156.4 L 135.9 156.4 L 135.9 191.0" id="61,52" style=""></path><path d="M 176.2 225.6 L 188.2 225.6 L 188.2 260.2" id="54,53" style=""></path><path d="M 221.0 191.0 L 176.2 191.0 L 176.2 225.6" id="60,54" style=""></path><path d="M 232.6 294.9 L 220.5 294.9 L 220.5 329.5" id="56,55" style=""></path><path d="M 246.7 260.2 L 232.6 260.2 L 232.6 294.9" id="57,56" style=""></path><path d="M 265.8 225.6 L 246.7 225.6 L 246.7 260.2" id="59,57" style=""></path><path d="M 265.8 225.6 L 284.9 225.6 L 284.9 260.2" id="59,58" style=""></path><path d="M 221.0 191.0 L 265.8 191.0 L 265.8 225.6" id="60,59" style=""></path><path d="M 178.4 156.4 L 221.0 156.4 L 221.0 191.0" id="61,60" style=""></path><path d="M 123.9 121.7 L 178.4 121.7 L 178.4 156.4" id="62,61" style=""></path><path d="M 300.4 87.1 L 123.9 87.1 L 123.9 121.7" id="83,62" style=""></path><path d="M 362.6 156.4 L 317.2 156.4 L 317.2 191.0" id="74,63" style=""></path><path d="M 361.5 260.2 L 349.4 260.2 L 349.4 294.9" id="65,64" style=""></path><path d="M 375.6 225.6 L 361.5 225.6 L 361.5 260.2" id="66,65" style=""></path><path d="M 408.1 191.0 L 375.6 191.0 L 375.6 225.6" id="73,66" style=""></path><path d="M 442.1 329.5 L 430.0 329.5 L 430.0 364.1" id="68,67" style=""></path><path d="M 456.2 294.9 L 442.1 294.9 L 442.1 329.5" id="69,68" style=""></path><path d="M 475.3 260.2 L 456.2 260.2 L 456.2 294.9" id="71,69" style=""></path><path d="M 475.3 260.2 L 494.5 260.2 L 494.5 294.9" id="71,70" style=""></path><path d="M 440.6 225.6 L 475.3 225.6 L 475.3 260.2" id="72,71" style=""></path><path d="M 408.1 191.0 L 440.6 191.0 L 440.6 225.6" id="73,72" style=""></path><path d="M 362.6 156.4 L 408.1 156.4 L 408.1 191.0" id="74,73" style=""></path><path d="M 476.9 121.7 L 362.6 121.7 L 362.6 156.4" id="82,74" style=""></path><path d="M 558.9 260.2 L 542.8 260.2 L 542.8 294.9" id="77,75" style=""></path><path d="M 558.9 260.2 L 575.1 260.2 L 575.1 294.9" id="77,76" style=""></path><path d="M 583.1 225.6 L 558.9 225.6 L 558.9 260.2" id="79,77" style=""></path><path d="M 583.1 225.6 L 607.3 225.6 L 607.3 260.2" id="79,78" style=""></path><path d="M 550.9 191.0 L 583.1 191.0 L 583.1 225.6" id="80,79" style=""></path><path d="M 591.2 156.4 L 550.9 156.4 L 550.9 191.0" id="81,80" style=""></path><path d="M 476.9 121.7 L 591.2 121.7 L 591.2 156.4" id="82,81" style=""></path><path d="M 300.4 87.1 L 476.9 87.1 L 476.9 121.7" id="83,82" style=""></path><path d="M 512.9 52.5 L 300.4 52.5 L 300.4 87.1" id="94,83" style=""></path><path d="M 659.7 191.0 L 671.8 191.0 L 671.8 225.6" id="85,84" style=""></path><path d="M 677.8 156.4 L 659.7 156.4 L 659.7 191.0" id="86,85" style=""></path><path d="M 694.9 121.7 L 677.8 121.7 L 677.8 156.4" id="87,86" style=""></path><path d="M 725.4 87.1 L 694.9 87.1 L 694.9 121.7" id="93,87" style=""></path><path d="M 772.5 225.6 L 784.6 225.6 L 784.6 260.2" id="89,88" style=""></path><path d="M 758.4 191.0 L 772.5 191.0 L 772.5 225.6" id="90,89" style=""></path><path d="M 783.6 156.4 L 758.4 156.4 L 758.4 191.0" id="91,90" style=""></path><path d="M 755.9 121.7 L 783.6 121.7 L 783.6 156.4" id="92,91" style=""></path><path d="M 725.4 87.1 L 755.9 87.1 L 755.9 121.7" id="93,92" style=""></path><path d="M 512.9 52.5 L 725.4 52.5 L 725.4 87.1" id="94,93" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g></g><g class="toytree-mark-PieCharts" id="tb632477565004c54a0ec61e2c1b51aa7"><g id="pie-0" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(51.2459,398.7633) rotate(-45)"><title>1, 0, 0, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-1" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(67.3631,398.7633) rotate(-45)"><title>1, 0, 0, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-2" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(83.4803,398.7633) rotate(-45)"><title>0, 1, 0, 0</title><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="2.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-3" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(99.5975,398.7633) rotate(-45)"><title>1, 0, 0, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-4" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(115.7147,398.7633) rotate(-45)"><title>1, 0, 0, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-5" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(131.8319,398.7633) rotate(-45)"><title>1, 0, 0, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-6" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(147.9491,398.7633) rotate(-45)"><title>0, 0, 1, 0</title><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="2.5" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-7" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(164.0663,398.7633) rotate(-45)"><title>1, 0, 0, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-8" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(180.1835,398.7633) rotate(-45)"><title>1, 0, 0, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-9" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(196.3007,398.7633) rotate(-45)"><title>1, 0, 0, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-10" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(212.4179,398.7633) rotate(-45)"><title>1, 0, 0, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-11" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(228.5351,398.7633) rotate(-45)"><title>1, 0, 0, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-12" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(244.6522,398.7633) rotate(-45)"><title>1, 0, 0, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-13" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(260.7694,398.7633) rotate(-45)"><title>1, 0, 0, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-14" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(276.8866,398.7633) rotate(-45)"><title>1, 0, 0, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-15" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(293.0038,398.7633) rotate(-45)"><title>1, 0, 0, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-16" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(309.1210,398.7633) rotate(-45)"><title>0, 0, 0, 1</title><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><circle r="2.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-17" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(325.2382,398.7633) rotate(-45)"><title>0, 0, 0, 1</title><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><circle r="2.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-18" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(341.3554,398.7633) rotate(-45)"><title>1, 0, 0, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-19" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(357.4726,398.7633) rotate(-45)"><title>1, 0, 0, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-20" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(373.5898,398.7633) rotate(-45)"><title>0, 0, 0, 1</title><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><circle r="2.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-21" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(389.7070,398.7633) rotate(-45)"><title>0, 1, 0, 0</title><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="2.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-22" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(405.8242,398.7633) rotate(-45)"><title>1, 0, 0, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-23" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(421.9414,398.7633) rotate(-45)"><title>1, 0, 0, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-24" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(438.0586,398.7633) rotate(-45)"><title>1, 0, 0, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-25" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(454.1758,398.7633) rotate(-45)"><title>1, 0, 0, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-26" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(470.2930,398.7633) rotate(-45)"><title>1, 0, 0, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-27" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(486.4102,398.7633) rotate(-45)"><title>1, 0, 0, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-28" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(502.5274,398.7633) rotate(-45)"><title>1, 0, 0, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-29" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(518.6446,398.7633) rotate(-45)"><title>0, 0, 0, 1</title><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><circle r="2.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-30" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(534.7618,398.7633) rotate(-45)"><title>1, 0, 0, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-31" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(550.8790,398.7633) rotate(-45)"><title>1, 0, 0, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-32" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(566.9962,398.7633) rotate(-45)"><title>1, 0, 0, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-33" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(583.1134,398.7633) rotate(-45)"><title>0, 0, 0, 1</title><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><circle r="2.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-34" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(599.2306,398.7633) rotate(-45)"><title>1, 0, 0, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-35" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(615.3478,398.7633) rotate(-45)"><title>1, 0, 0, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-36" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(631.4649,398.7633) rotate(-45)"><title>0, 0, 0, 1</title><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><circle r="2.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-37" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(647.5821,398.7633) rotate(-45)"><title>1, 0, 0, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-38" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(663.6993,398.7633) rotate(-45)"><title>1, 0, 0, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-39" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(679.8165,398.7633) rotate(-45)"><title>0, 0, 1, 0</title><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="2.5" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-40" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(695.9337,398.7633) rotate(-45)"><title>1, 0, 0, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-41" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(712.0509,398.7633) rotate(-45)"><title>1, 0, 0, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-42" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(728.1681,398.7633) rotate(-45)"><title>1, 0, 0, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-43" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(744.2853,398.7633) rotate(-45)"><title>1, 0, 0, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-44" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(760.4025,398.7633) rotate(-45)"><title>1, 0, 0, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-45" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(776.5197,398.7633) rotate(-45)"><title>0, 0, 0, 1</title><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L 2.5 0.0 A 2.5 2.5 0 0 1 2.5 0.0 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><circle r="2.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-46" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(792.6369,398.7633) rotate(-45)"><title>1, 0, 0, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-47" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(808.7541,398.7633) rotate(-45)"><title>1, 0, 0, 0</title><circle r="2.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="2.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-48" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(75.4217,225.6184) rotate(-45)"><title>0.451091, 0.104638, 0.0778759, 0.366395</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 -4.7657655 1.512442 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.7657655 1.512442 A 5.0 5.0 0 0 1 -4.696596 -1.7152224999999999 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L -4.696596 -1.7152224999999999 A 5.0 5.0 0 0 1 -3.3393055 -3.7214294999999997 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L -3.3393055 -3.7214294999999997 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-49" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(87.5096,190.9894) rotate(-45)"><title>0.479115, 0.102524, 0.0593843, 0.358976</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 -4.9570134999999995 0.6542294999999999 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.9570134999999995 0.6542294999999999 A 5.0 5.0 0 0 1 -4.3564855 -2.4537795 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L -4.3564855 -2.4537795 A 5.0 5.0 0 0 1 -3.1622689999999998 -3.8729905 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L -3.1622689999999998 -3.8729905 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-50" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(69.3777,156.3604) rotate(-45)"><title>0.464619, 0.105939, 0.05855, 0.370891</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 -4.876962000000001 1.1023800000000001 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.876962000000001 1.1023800000000001 A 5.0 5.0 0 0 1 -4.516633 -2.1447675 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L -4.516633 -2.1447675 A 5.0 5.0 0 0 1 -3.443091 -3.6256205 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L -3.443091 -3.6256205 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-51" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(123.7733,225.6184) rotate(-45)"><title>0.882711, 0.0217621, 0.0194352, 0.0760918</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 3.7026095 -3.3601609999999997 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 3.7026095 -3.3601609999999997 A 5.0 5.0 0 0 1 4.126073 -2.8240965 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L 4.126073 -2.8240965 A 5.0 5.0 0 0 1 4.4393555000000005 -2.3004615 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L 4.4393555000000005 -2.3004615 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-52" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(135.8612,190.9894) rotate(-45)"><title>0.844969, 0.0296609, 0.0217166, 0.103653</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 2.8096135 -4.1359485000000005 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 2.8096135 -4.1359485000000005 A 5.0 5.0 0 0 1 3.5273054999999998 -3.5437435 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L 3.5273054999999998 -3.5437435 A 5.0 5.0 0 0 1 3.976563 -3.0309975 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L 3.976563 -3.0309975 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-53" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(188.2421,260.2473) rotate(-45)"><title>0.950576, 0.00820292, 0.0125504, 0.0286709</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 4.760841 -1.5278715 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.760841 -1.5278715 A 5.0 5.0 0 0 1 4.8332315 -1.2805749999999998 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L 4.8332315 -1.2805749999999998 A 5.0 5.0 0 0 1 4.919089 -0.8958584999999999 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L 4.919089 -0.8958584999999999 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-54" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(176.1542,225.6184) rotate(-45)"><title>0.936642, 0.0117399, 0.0105989, 0.0410188</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 4.60902 -1.9382815 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.60902 -1.9382815 A 5.0 5.0 0 0 1 4.7393325 -1.593338 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L 4.7393325 -1.593338 A 5.0 5.0 0 0 1 4.8348565 -1.2744255 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L 4.8348565 -1.2744255 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-55" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(220.4765,329.5053) rotate(-45)"><title>0.991356, 0.00103041, 0.00401944, 0.00359366</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 4.992628 -0.27141 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.992628 -0.27141 A 5.0 5.0 0 0 1 4.9942805 -0.23908100000000002 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9942805 -0.23908100000000002 A 5.0 5.0 0 0 1 4.9987255 -0.1128885 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9987255 -0.1128885 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-56" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(232.5644,294.8763) rotate(-45)"><title>0.986481, 0.00195132, 0.00476297, 0.00680487</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 4.9819724999999995 -0.4242065 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9819724999999995 -0.4242065 A 5.0 5.0 0 0 1 4.986799 -0.3630945 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L 4.986799 -0.3630945 A 5.0 5.0 0 0 1 4.995430499999999 -0.21371600000000002 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L 4.995430499999999 -0.21371600000000002 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-57" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(246.6669,260.2473) rotate(-45)"><title>0.975973, 0.00403911, 0.00589585, 0.0140916</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 4.9431335 -0.7519515 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9431335 -0.7519515 A 5.0 5.0 0 0 1 4.960623 -0.6262734999999999 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L 4.960623 -0.6262734999999999 A 5.0 5.0 0 0 1 4.9804145 -0.4421215 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9804145 -0.4421215 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-58" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(284.9452,260.2473) rotate(-45)"><title>0.96329, 0.00573421, 0.0109322, 0.0200437</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 4.867583 -1.1430825 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.867583 -1.1430825 A 5.0 5.0 0 0 1 4.905599 -0.9670040000000001 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L 4.905599 -0.9670040000000001 A 5.0 5.0 0 0 1 4.9604015 -0.6280275000000001 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9604015 -0.6280275000000001 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-59" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(265.8061,225.6184) rotate(-45)"><title>0.958036, 0.00808762, 0.00566816, 0.0282081</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 4.827204500000001 -1.3031110000000001 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.827204500000001 -1.3031110000000001 A 5.0 5.0 0 0 1 4.8871635 -1.056235 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L 4.8871635 -1.056235 A 5.0 5.0 0 0 1 4.9216735 -0.88155 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9216735 -0.88155 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-60" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(220.9801,190.9894) rotate(-45)"><title>0.908237, 0.0186612, 0.00803822, 0.0650632</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 4.1917095 -2.725724 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.1917095 -2.725724 A 5.0 5.0 0 0 1 4.481793 -2.2166485 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L 4.481793 -2.2166485 A 5.0 5.0 0 0 1 4.587984 -1.9875625 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L 4.587984 -1.9875625 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-61" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(178.4206,156.3604) rotate(-45)"><title>0.768694, 0.0465552, 0.022435, 0.162315</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 0.5859535 -4.965547 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 0.5859535 -4.965547 A 5.0 5.0 0 0 1 1.9929335000000001 -4.585653499999999 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L 1.9929335000000001 -4.585653499999999 A 5.0 5.0 0 0 1 2.6174355 -4.260168 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L 2.6174355 -4.260168 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-62" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(123.8992,121.7314) rotate(-45)"><title>0.410941, 0.113832, 0.0776997, 0.397528</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 -4.237402 2.6541330000000003 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.237402 2.6541330000000003 A 5.0 5.0 0 0 1 -4.939555 -0.775112 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L -4.939555 -0.775112 A 5.0 5.0 0 0 1 -3.9989475000000003 -3.0014030000000003 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L -3.9989475000000003 -3.0014030000000003 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-63" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(317.1796,190.9894) rotate(-45)"><title>0.0305887, 0.198059, 0.0769704, 0.694382</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.907937 0.955068 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.907937 0.955068 A 5.0 5.0 0 0 1 0.6687949999999999 4.9550695000000005 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L 0.6687949999999999 4.9550695000000005 A 5.0 5.0 0 0 1 -1.7119434999999998 4.697792 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L -1.7119434999999998 4.697792 A 5.0 5.0 0 1 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-64" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(349.4140,294.8763) rotate(-45)"><title>0.563999, 0.093852, 0.0144876, 0.327661</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -4.6011705 -1.9568415 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.6011705 -1.9568415 A 5.0 5.0 0 0 1 -2.7358884999999997 -4.1850819999999995 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L -2.7358884999999997 -4.1850819999999995 A 5.0 5.0 0 0 1 -2.3441265 -4.4164545 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L -2.3441265 -4.4164545 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-65" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(361.5019,260.2473) rotate(-45)"><title>0.134713, 0.183284, 0.0411043, 0.640898</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 3.3133165 3.7445869999999997 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 3.3133165 3.7445869999999997 A 5.0 5.0 0 0 1 -2.0718025 4.5505645 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L -2.0718025 4.5505645 A 5.0 5.0 0 0 1 -3.1653235000000004 3.8704945000000004 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L -3.1653235000000004 3.8704945000000004 A 5.0 5.0 0 1 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-66" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(375.6045,225.6184) rotate(-45)"><title>0.080805, 0.190043, 0.0629486, 0.666204</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.3692934999999995 2.4308994999999998 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.3692934999999995 2.4308994999999998 A 5.0 5.0 0 0 1 -0.653084 4.957164499999999 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L -0.653084 4.957164499999999 A 5.0 5.0 0 0 1 -2.5125900000000003 4.3228335 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L -2.5125900000000003 4.3228335 A 5.0 5.0 0 1 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-67" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(430.0000,364.1343) rotate(-45)"><title>0.996922, 0.000452962, 0.00105446, 0.0015707</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 4.999065 -0.096696 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.999065 -0.096696 A 5.0 5.0 0 0 1 4.99932 -0.082468 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L 4.99932 -0.082468 A 5.0 5.0 0 0 1 4.9997565 -0.049344 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9997565 -0.049344 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-68" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(442.0879,329.5053) rotate(-45)"><title>0.985497, 0.00270112, 0.00240507, 0.00939667</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 4.9792555 -0.45499049999999996 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9792555 -0.45499049999999996 A 5.0 5.0 0 0 1 4.98626 -0.370423 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L 4.98626 -0.370423 A 5.0 5.0 0 0 1 4.991288 -0.2950335 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L 4.991288 -0.2950335 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-69" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(456.1904,294.8763) rotate(-45)"><title>0.951074, 0.0100399, 0.00390863, 0.034978</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 4.765596 -1.5129755 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.765596 -1.5129755 A 5.0 5.0 0 0 1 4.851496 -1.20954 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L 4.851496 -1.20954 A 5.0 5.0 0 0 1 4.8797345 -1.090041 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L 4.8797345 -1.090041 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-70" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(494.4688,294.8763) rotate(-45)"><title>0.926881, 0.0147031, 0.00708061, 0.0513355</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 4.481546 -2.2171475 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.481546 -2.2171475 A 5.0 5.0 0 0 1 4.66697 -1.7942665 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L 4.66697 -1.7942665 A 5.0 5.0 0 0 1 4.7421505 -1.584932 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L 4.7421505 -1.584932 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-71" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(475.3296,260.2473) rotate(-45)"><title>0.867925, 0.0282316, 0.00549929, 0.098344</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 3.3749265 -3.689156 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 3.3749265 -3.689156 A 5.0 5.0 0 0 1 3.9729419999999998 -3.035742 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L 3.9729419999999998 -3.035742 A 5.0 5.0 0 0 1 4.075444 -2.89668 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L 4.075444 -2.89668 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-72" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(440.5769,225.6184) rotate(-45)"><title>0.593315, 0.0864584, 0.0186906, 0.301536</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -4.1649255 -2.7664775 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.1649255 -2.7664775 A 5.0 5.0 0 0 1 -2.1353355 -4.5210995 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L -2.1353355 -4.5210995 A 5.0 5.0 0 0 1 -1.5909039999999999 -4.74015 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L -1.5909039999999999 -4.74015 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-73" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(408.0907,190.9894) rotate(-45)"><title>0.0995714, 0.186136, 0.0636081, 0.650684</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.0529845 2.9280225 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.0529845 2.9280225 A 5.0 5.0 0 0 1 -1.1124 4.8746865 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L -1.1124 4.8746865 A 5.0 5.0 0 0 1 -2.9215075 4.057683 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L -2.9215075 4.057683 A 5.0 5.0 0 1 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-74" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(362.6352,156.3604) rotate(-45)"><title>0.0306414, 0.19046, 0.111182, 0.667716</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.907621 0.9566914999999999 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.907621 0.9566914999999999 A 5.0 5.0 0 0 1 0.9028849999999999 4.9178045 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L 0.9028849999999999 4.9178045 A 5.0 5.0 0 0 1 -2.4713860000000003 4.3465215 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L -2.4713860000000003 4.3465215 A 5.0 5.0 0 1 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-75" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(542.8204,294.8763) rotate(-45)"><title>0.682501, 0.0679476, 0.0123281, 0.237224</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -2.0575479999999997 -4.557027 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -2.0575479999999997 -4.557027 A 5.0 5.0 0 0 1 0.0140865 -4.99998 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L 0.0140865 -4.99998 A 5.0 5.0 0 0 1 0.40095400000000003 -4.9838975 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L 0.40095400000000003 -4.9838975 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-76" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(575.0548,294.8763) rotate(-45)"><title>0.332146, 0.13427, 0.0637133, 0.46987</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 -2.4676345 4.3486530000000005 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -2.4676345 4.3486530000000005 A 5.0 5.0 0 0 1 -4.889098499999999 1.0472415 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L -4.889098499999999 1.0472415 A 5.0 5.0 0 0 1 -4.9106695 -0.9409164999999999 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L -4.9106695 -0.9409164999999999 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-77" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(558.9376,260.2473) rotate(-45)"><title>0.374165, 0.132436, 0.0303511, 0.463048</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 -3.516935 3.5540355000000003 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -3.516935 3.5540355000000003 A 5.0 5.0 0 0 1 -4.9957005 -0.207311 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L -4.9957005 -0.207311 A 5.0 5.0 0 0 1 -4.8658410000000005 -1.1504755 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L -4.8658410000000005 -1.1504755 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-78" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(607.2892,260.2473) rotate(-45)"><title>0.581805, 0.0895246, 0.015844, 0.312826</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -4.3539295 -2.458312 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.3539295 -2.458312 A 5.0 5.0 0 0 1 -2.3720735 -4.4015075 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L -2.3720735 -4.4015075 A 5.0 5.0 0 0 1 -1.922878 -4.6154675 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L -1.922878 -4.6154675 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-79" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(583.1134,225.6184) rotate(-45)"><title>0.313874, 0.145444, 0.0320908, 0.508591</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 -1.953239 4.602701 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -1.953239 4.602701 A 5.0 5.0 0 0 1 -4.837547 1.264176 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L -4.837547 1.264176 A 5.0 5.0 0 0 1 -4.992718 0.26975550000000004 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L -4.992718 0.26975550000000004 A 5.0 5.0 0 1 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-80" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(550.8790,190.9894) rotate(-45)"><title>0.106695, 0.18417, 0.0642076, 0.644927</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 3.9179125 3.106439 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 3.9179125 3.106439 A 5.0 5.0 0 0 1 -1.2697495 4.836087 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L -1.2697495 4.836087 A 5.0 5.0 0 0 1 -3.0663354999999997 3.9493780000000003 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L -3.0663354999999997 3.9493780000000003 A 5.0 5.0 0 1 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-81" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(591.1720,156.3604) rotate(-45)"><title>0.0516066, 0.187063, 0.10563, 0.6557</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.7394435 1.593008 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.7394435 1.593008 A 5.0 5.0 0 0 1 0.355641 4.987336 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L 0.355641 4.987336 A 5.0 5.0 0 0 1 -2.7922085 4.147719 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L -2.7922085 4.147719 A 5.0 5.0 0 1 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-82" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(476.9036,121.7314) rotate(-45)"><title>0.0360556, 0.176774, 0.167211, 0.61996</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.8722425000000005 1.123055 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.8722425000000005 1.123055 A 5.0 5.0 0 0 1 1.15716 4.8642555 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L 1.15716 4.8642555 A 5.0 5.0 0 0 1 -3.6457125 3.4218094999999997 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L -3.6457125 3.4218094999999997 A 5.0 5.0 0 1 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-83" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(300.4014,87.1025) rotate(-45)"><title>0.100408, 0.157609, 0.190248, 0.551735</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.037543 2.949279 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.037543 2.949279 A 5.0 5.0 0 0 1 -0.2517565 4.993658 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L -0.2517565 4.993658 A 5.0 5.0 0 0 1 -4.7381615 1.5968175000000002 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L -4.7381615 1.5968175000000002 A 5.0 5.0 0 1 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-84" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(671.7579,225.6184) rotate(-45)"><title>0.865795, 0.0227927, 0.0317534, 0.0796591</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 3.325247 -3.733997 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 3.325247 -3.733997 A 5.0 5.0 0 0 1 3.824129 -3.221186 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L 3.824129 -3.221186 A 5.0 5.0 0 0 1 4.386682 -2.399379 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L 4.386682 -2.399379 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-85" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(659.6700,190.9894) rotate(-45)"><title>0.819447, 0.0346502, 0.0248184, 0.121084</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 2.1131605 -4.5315065 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 2.1131605 -4.5315065 A 5.0 5.0 0 0 1 3.0420730000000002 -3.9680965 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L 3.0420730000000002 -3.9680965 A 5.0 5.0 0 0 1 3.6214370000000002 -3.447491 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L 3.6214370000000002 -3.447491 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-86" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(677.8019,156.3604) rotate(-45)"><title>0.728532, 0.053451, 0.0312163, 0.186801</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -0.672409 -4.9545805 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -0.672409 -4.9545805 A 5.0 5.0 0 0 1 0.9980120000000001 -4.899385 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L 0.9980120000000001 -4.899385 A 5.0 5.0 0 0 1 1.933682 -4.6109515000000005 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L 1.933682 -4.6109515000000005 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-87" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(694.9264,121.7314) rotate(-45)"><title>0.585822, 0.0795372, 0.0566149, 0.278025</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -4.2905 -2.5674124999999997 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.2905 -2.5674124999999997 A 5.0 5.0 0 0 1 -2.5354755 -4.3094505 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L -2.5354755 -4.3094505 A 5.0 5.0 0 0 1 -0.875903 -4.9226815 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L -0.875903 -4.9226815 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-88" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(784.5783,260.2473) rotate(-45)"><title>0.509825, 0.0876593, 0.0956046, 0.306911</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -4.990475 -0.308479 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.990475 -0.308479 A 5.0 5.0 0 0 1 -4.091024 -2.874634 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L -4.091024 -2.874634 A 5.0 5.0 0 0 1 -1.750044 -4.683732 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L -1.750044 -4.683732 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-89" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(772.4904,225.6184) rotate(-45)"><title>0.570547, 0.0814986, 0.0626113, 0.285343</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -4.516787 -2.1444435 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.516787 -2.1444435 A 5.0 5.0 0 0 1 -2.8866855000000005 -4.0825295 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L -2.8866855000000005 -4.0825295 A 5.0 5.0 0 0 1 -1.1012225 -4.8772235 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L -1.1012225 -4.8772235 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-90" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(758.3879,190.9894) rotate(-45)"><title>0.581405, 0.0819704, 0.0496613, 0.286963</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -4.360098499999999 -2.4473534999999997 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.360098499999999 -2.4473534999999997 A 5.0 5.0 0 0 1 -2.5890045 -4.277506 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L -2.5890045 -4.277506 A 5.0 5.0 0 0 1 -1.150824 -4.8657585 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L -1.150824 -4.8657585 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-91" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(783.5710,156.3604) rotate(-45)"><title>0.55357, 0.0878148, 0.0512406, 0.307375</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -4.719434 -1.651346 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.719434 -1.651346 A 5.0 5.0 0 0 1 -3.1534845000000002 -3.8801465000000004 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L -3.1534845000000002 -3.8801465000000004 A 5.0 5.0 0 0 1 -1.7636945000000002 -4.678609 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L -1.7636945000000002 -4.678609 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-92" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(755.8696,121.7314) rotate(-45)"><title>0.487516, 0.0980669, 0.0712029, 0.343214</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 -4.984627 0.3917835 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.984627 0.3917835 A 5.0 5.0 0 0 1 -4.2943535 -2.5609625000000005 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L -4.2943535 -2.5609625000000005 A 5.0 5.0 0 0 1 -2.7638285000000002 -4.1666835 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L -2.7638285000000002 -4.1666835 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-93" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(725.3980,87.1025) rotate(-45)"><title>0.378569, 0.110331, 0.125308, 0.385791</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 -3.6139205000000003 3.4553695 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -3.6139205000000003 3.4553695 A 5.0 5.0 0 0 1 -4.9878455 0.348421 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L -4.9878455 0.348421 A 5.0 5.0 0 0 1 -3.7669495 -3.2878705000000004 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L -3.7669495 -3.2878705000000004 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-94" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(512.8997,52.4735) rotate(-45)"><title>0.100311, 0.302285, 0.295106, 0.302298</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.039335 2.9468245 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.039335 2.9468245 A 5.0 5.0 0 0 1 -4.0924885 2.872549 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><path d="M 0 0 L -4.0924885 2.872549 A 5.0 5.0 0 0 1 -1.6135825000000001 -4.7324785 L 0 0" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0"></path><path d="M 0 0 L -1.6135825000000001 -4.7324785 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g></g></g><g transform="translate(430.0,42.0)"><text x="-92.974" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Joint ancestral probabilities</text></g></g><g class="toyplot-mark-Text" id="t5b2b0f78151243449e4d6cfad422d4a6"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(150.0,425.0)"><text x="-36.36000000000001" y="3.066" style="fill:rgb(40%,76.1%,64.7%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">absent / open</text></g><g class="toyplot-Datum" transform="translate(340.0,425.0)"><text x="-40.356" y="3.066" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">absent / closed</text></g><g class="toyplot-Datum" transform="translate(535.0,425.0)"><text x="-38.358" y="3.066" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">present / open</text></g><g class="toyplot-Datum" transform="translate(735.0,425.0)"><text x="-42.354" y="3.066" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">present / closed</text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t253f77f7fdcd47d7b76e5e858b1af287";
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
        })(modules["toyplot.coordinates.Axis"],"t471c517e911441ee864361c5ec84fa19",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0214285714285714, "min": -0.010714285714285714}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 350.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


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
    model='independent', params=null_params, names=names, state_names=state_names,
    root_prior=root_prior, tips_only=True, seed=712)
canvas, axes, mark = null_tree.draw(width=820, height=390, layout='d',
    tip_labels=False, scale_bar=True, label='A realization of independent evolution')
for offset, name in [(12, 'defence'), (36, 'habitat')]:
    null_tree.annotate.add_tip_tiles(axes, offset=offset, depth=18,
        color=[colors[state_names[name].index(value)] for value in null_data[name]])
    axes.text(0, 0, name, style={
        'fill': 'black', 'text-anchor': 'end', 'baseline-shift': -(offset + 9),
        '-toyplot-anchor-shift': -15});
```


<div class="toyplot" id="ta2d47cd2a47046418915852f2d618955" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="390.0px" viewBox="0 0 820.0 390.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tc1ec1b0c4db444e9b9a387b8bc58add2"><g class="toyplot-coordinates-Cartesian" id="te195456d89394577b3a8ac9d92979b6f"><clipPath id="tc8933eda00ac4d13a85f82aec1a5e489"><rect x="91.67366598031106" y="50.0" width="720.0" height="290.0"></rect></clipPath><g clip-path="url(#tc8933eda00ac4d13a85f82aec1a5e489)"></g><g class="toyplot-coordinates-Axis" id="tc49f0549926b467ab29c7179c6ef21dd" transform="translate(91.67366598031106,340.0)rotate(-90.0)"><line x1="53.701104110785366" y1="0" x2="289.0055351090595" y2="0" style=""></line><g><line x1="53.701104110785366" y1="0" x2="53.701104110785366" y2="5.0" style=""></line><line x1="132.1359144435434" y1="0" x2="132.1359144435434" y2="5.0" style=""></line><line x1="210.5707247763015" y1="0" x2="210.5707247763015" y2="5.0" style=""></line><line x1="289.0055351090595" y1="0" x2="289.0055351090595" y2="5.0" style=""></line></g><g><g transform="translate(53.701104110785366,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(132.1359144435434,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(210.5707247763015,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(289.0055351090595,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="ta94c2ff3f7b543d89362bcdfa9770ceb"><clipPath id="t9cd005f8e5ee4c769aebe91ca8dbda34"><rect x="35.0" y="35.0" width="750.0" height="320.0"></rect></clipPath><g clip-path="url(#t9cd005f8e5ee4c769aebe91ca8dbda34)"><g class="toytree-Annotation-TipTiles" id="tb9d17a2d6d9340f1aed4d5c524c6ff88" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 97.16055 298.2989 L 118.18678 298.2989 L 118.18678 316.2989 L 97.16055 316.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 118.18678 298.2989 L 139.21302 298.2989 L 139.21302 316.2989 L 118.18678 316.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 139.21302 298.2989 L 160.23925 298.2989 L 160.23925 316.2989 L 139.21302 316.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 160.23925 298.2989 L 181.26548 298.2989 L 181.26548 316.2989 L 160.23925 316.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 181.26548 298.2989 L 202.29171 298.2989 L 202.29171 316.2989 L 181.26548 316.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 202.29171 298.2989 L 223.31795 298.2989 L 223.31795 316.2989 L 202.29171 316.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 223.31795 298.2989 L 244.34418 298.2989 L 244.34418 316.2989 L 223.31795 316.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 244.34418 298.2989 L 265.37041 298.2989 L 265.37041 316.2989 L 244.34418 316.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 265.37041 298.2989 L 286.39665 298.2989 L 286.39665 316.2989 L 265.37041 316.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 286.39665 298.2989 L 307.42288 298.2989 L 307.42288 316.2989 L 286.39665 316.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 307.42288 298.2989 L 328.44911 298.2989 L 328.44911 316.2989 L 307.42288 316.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 328.44911 298.2989 L 349.47534 298.2989 L 349.47534 316.2989 L 328.44911 316.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 349.47534 298.2989 L 370.50158 298.2989 L 370.50158 316.2989 L 349.47534 316.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 370.50158 298.2989 L 391.52781 298.2989 L 391.52781 316.2989 L 370.50158 316.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 391.52781 298.2989 L 412.55404 298.2989 L 412.55404 316.2989 L 391.52781 316.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 412.55404 298.2989 L 433.58027 298.2989 L 433.58027 316.2989 L 412.55404 316.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 433.58027 298.2989 L 454.60651 298.2989 L 454.60651 316.2989 L 433.58027 316.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 454.60651 298.2989 L 475.63274 298.2989 L 475.63274 316.2989 L 454.60651 316.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 475.63274 298.2989 L 496.65897 298.2989 L 496.65897 316.2989 L 475.63274 316.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 496.65897 298.2989 L 517.68521 298.2989 L 517.68521 316.2989 L 496.65897 316.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 517.68521 298.2989 L 538.71144 298.2989 L 538.71144 316.2989 L 517.68521 316.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 538.71144 298.2989 L 559.73767 298.2989 L 559.73767 316.2989 L 538.71144 316.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 559.73767 298.2989 L 580.7639 298.2989 L 580.7639 316.2989 L 559.73767 316.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 580.7639 298.2989 L 601.79014 298.2989 L 601.79014 316.2989 L 580.7639 316.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 601.79014 298.2989 L 622.81637 298.2989 L 622.81637 316.2989 L 601.79014 316.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 622.81637 298.2989 L 643.8426 298.2989 L 643.8426 316.2989 L 622.81637 316.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 643.8426 298.2989 L 664.86884 298.2989 L 664.86884 316.2989 L 643.8426 316.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 664.86884 298.2989 L 685.89507 298.2989 L 685.89507 316.2989 L 664.86884 316.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 685.89507 298.2989 L 706.9213 298.2989 L 706.9213 316.2989 L 685.89507 316.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 706.9213 298.2989 L 727.94753 298.2989 L 727.94753 316.2989 L 706.9213 316.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 727.94753 298.2989 L 748.97377 298.2989 L 748.97377 316.2989 L 727.94753 316.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 748.97377 298.2989 L 770 298.2989 L 770 316.2989 L 748.97377 316.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-Annotation-TipTiles" id="t14669baf1b78485cbe2e880fd633f952" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 97.16055 322.2989 L 118.18678 322.2989 L 118.18678 340.2989 L 97.16055 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 118.18678 322.2989 L 139.21302 322.2989 L 139.21302 340.2989 L 118.18678 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 139.21302 322.2989 L 160.23925 322.2989 L 160.23925 340.2989 L 139.21302 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 160.23925 322.2989 L 181.26548 322.2989 L 181.26548 340.2989 L 160.23925 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 181.26548 322.2989 L 202.29171 322.2989 L 202.29171 340.2989 L 181.26548 340.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 202.29171 322.2989 L 223.31795 322.2989 L 223.31795 340.2989 L 202.29171 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 223.31795 322.2989 L 244.34418 322.2989 L 244.34418 340.2989 L 223.31795 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 244.34418 322.2989 L 265.37041 322.2989 L 265.37041 340.2989 L 244.34418 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 265.37041 322.2989 L 286.39665 322.2989 L 286.39665 340.2989 L 265.37041 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 286.39665 322.2989 L 307.42288 322.2989 L 307.42288 340.2989 L 286.39665 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 307.42288 322.2989 L 328.44911 322.2989 L 328.44911 340.2989 L 307.42288 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 328.44911 322.2989 L 349.47534 322.2989 L 349.47534 340.2989 L 328.44911 340.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 349.47534 322.2989 L 370.50158 322.2989 L 370.50158 340.2989 L 349.47534 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 370.50158 322.2989 L 391.52781 322.2989 L 391.52781 340.2989 L 370.50158 340.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 391.52781 322.2989 L 412.55404 322.2989 L 412.55404 340.2989 L 391.52781 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 412.55404 322.2989 L 433.58027 322.2989 L 433.58027 340.2989 L 412.55404 340.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 433.58027 322.2989 L 454.60651 322.2989 L 454.60651 340.2989 L 433.58027 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 454.60651 322.2989 L 475.63274 322.2989 L 475.63274 340.2989 L 454.60651 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 475.63274 322.2989 L 496.65897 322.2989 L 496.65897 340.2989 L 475.63274 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 496.65897 322.2989 L 517.68521 322.2989 L 517.68521 340.2989 L 496.65897 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 517.68521 322.2989 L 538.71144 322.2989 L 538.71144 340.2989 L 517.68521 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 538.71144 322.2989 L 559.73767 322.2989 L 559.73767 340.2989 L 538.71144 340.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 559.73767 322.2989 L 580.7639 322.2989 L 580.7639 340.2989 L 559.73767 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 580.7639 322.2989 L 601.79014 322.2989 L 601.79014 340.2989 L 580.7639 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 601.79014 322.2989 L 622.81637 322.2989 L 622.81637 340.2989 L 601.79014 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 622.81637 322.2989 L 643.8426 322.2989 L 643.8426 340.2989 L 622.81637 340.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 643.8426 322.2989 L 664.86884 322.2989 L 664.86884 340.2989 L 643.8426 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 664.86884 322.2989 L 685.89507 322.2989 L 685.89507 340.2989 L 664.86884 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 685.89507 322.2989 L 706.9213 322.2989 L 706.9213 340.2989 L 685.89507 340.2989 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 706.9213 322.2989 L 727.94753 322.2989 L 727.94753 340.2989 L 706.9213 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 727.94753 322.2989 L 748.97377 322.2989 L 748.97377 340.2989 L 727.94753 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 748.97377 322.2989 L 770 322.2989 L 770 340.2989 L 748.97377 340.2989 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="t63d18c856a5c403497f49b05c650cc9e"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 118.2 155.6 L 107.7 155.6 L 107.7 286.3" id="32,0" style=""></path><path d="M 118.2 155.6 L 128.7 155.6 L 128.7 286.3" id="32,1" style=""></path><path d="M 160.2 155.6 L 149.7 155.6 L 149.7 286.3" id="33,2" style=""></path><path d="M 160.2 155.6 L 170.8 155.6 L 170.8 286.3" id="33,3" style=""></path><path d="M 207.5 207.9 L 191.8 207.9 L 191.8 286.3" id="36,4" style=""></path><path d="M 223.3 234.0 L 212.8 234.0 L 212.8 286.3" id="35,5" style=""></path><path d="M 223.3 234.0 L 233.8 234.0 L 233.8 286.3" id="35,6" style=""></path><path d="M 270.6 207.9 L 254.9 207.9 L 254.9 286.3" id="38,7" style=""></path><path d="M 286.4 234.0 L 275.9 234.0 L 275.9 286.3" id="37,8" style=""></path><path d="M 286.4 234.0 L 296.9 234.0 L 296.9 286.3" id="37,9" style=""></path><path d="M 278.5 155.6 L 317.9 155.6 L 317.9 286.3" id="40,10" style=""></path><path d="M 349.5 181.7 L 339.0 181.7 L 339.0 286.3" id="41,11" style=""></path><path d="M 349.5 181.7 L 360.0 181.7 L 360.0 286.3" id="41,12" style=""></path><path d="M 391.5 181.7 L 381.0 181.7 L 381.0 286.3" id="42,13" style=""></path><path d="M 391.5 181.7 L 402.0 181.7 L 402.0 286.3" id="42,14" style=""></path><path d="M 468.1 103.3 L 423.1 103.3 L 423.1 286.3" id="55,15" style=""></path><path d="M 513.1 129.4 L 444.1 129.4 L 444.1 286.3" id="54,16" style=""></path><path d="M 475.6 260.2 L 465.1 260.2 L 465.1 286.3" id="46,17" style=""></path><path d="M 475.6 260.2 L 486.1 260.2 L 486.1 286.3" id="46,18" style=""></path><path d="M 517.7 260.2 L 507.2 260.2 L 507.2 286.3" id="47,19" style=""></path><path d="M 517.7 260.2 L 528.2 260.2 L 528.2 286.3" id="47,20" style=""></path><path d="M 522.9 207.9 L 549.2 207.9 L 549.2 286.3" id="49,21" style=""></path><path d="M 546.6 181.7 L 570.3 181.7 L 570.3 286.3" id="50,22" style=""></path><path d="M 601.8 207.9 L 591.3 207.9 L 591.3 286.3" id="51,23" style=""></path><path d="M 601.8 207.9 L 612.3 207.9 L 612.3 286.3" id="51,24" style=""></path><path d="M 617.6 181.7 L 633.3 181.7 L 633.3 286.3" id="52,25" style=""></path><path d="M 664.9 129.4 L 654.4 129.4 L 654.4 286.3" id="57,26" style=""></path><path d="M 664.9 129.4 L 675.4 129.4 L 675.4 286.3" id="57,27" style=""></path><path d="M 680.6 103.3 L 696.4 103.3 L 696.4 286.3" id="58,28" style=""></path><path d="M 733.2 103.3 L 717.4 103.3 L 717.4 286.3" id="60,29" style=""></path><path d="M 749.0 129.4 L 738.5 129.4 L 738.5 286.3" id="59,30" style=""></path><path d="M 749.0 129.4 L 759.5 129.4 L 759.5 286.3" id="59,31" style=""></path><path d="M 139.2 129.4 L 118.2 129.4 L 118.2 155.6" id="34,32" style=""></path><path d="M 139.2 129.4 L 160.2 129.4 L 160.2 155.6" id="34,33" style=""></path><path d="M 231.9 103.3 L 139.2 103.3 L 139.2 129.4" id="45,34" style=""></path><path d="M 207.5 207.9 L 223.3 207.9 L 223.3 234.0" id="36,35" style=""></path><path d="M 239.1 181.7 L 207.5 181.7 L 207.5 207.9" id="39,36" style=""></path><path d="M 270.6 207.9 L 286.4 207.9 L 286.4 234.0" id="38,37" style=""></path><path d="M 239.1 181.7 L 270.6 181.7 L 270.6 207.9" id="39,38" style=""></path><path d="M 278.5 155.6 L 239.1 155.6 L 239.1 181.7" id="40,39" style=""></path><path d="M 324.5 129.4 L 278.5 129.4 L 278.5 155.6" id="44,40" style=""></path><path d="M 370.5 155.6 L 349.5 155.6 L 349.5 181.7" id="43,41" style=""></path><path d="M 370.5 155.6 L 391.5 155.6 L 391.5 181.7" id="43,42" style=""></path><path d="M 324.5 129.4 L 370.5 129.4 L 370.5 155.6" id="44,43" style=""></path><path d="M 231.9 103.3 L 324.5 103.3 L 324.5 129.4" id="45,44" style=""></path><path d="M 350.0 77.1 L 231.9 77.1 L 231.9 103.3" id="56,45" style=""></path><path d="M 496.7 234.0 L 475.6 234.0 L 475.6 260.2" id="48,46" style=""></path><path d="M 496.7 234.0 L 517.7 234.0 L 517.7 260.2" id="48,47" style=""></path><path d="M 522.9 207.9 L 496.7 207.9 L 496.7 234.0" id="49,48" style=""></path><path d="M 546.6 181.7 L 522.9 181.7 L 522.9 207.9" id="50,49" style=""></path><path d="M 582.1 155.6 L 546.6 155.6 L 546.6 181.7" id="53,50" style=""></path><path d="M 617.6 181.7 L 601.8 181.7 L 601.8 207.9" id="52,51" style=""></path><path d="M 582.1 155.6 L 617.6 155.6 L 617.6 181.7" id="53,52" style=""></path><path d="M 513.1 129.4 L 582.1 129.4 L 582.1 155.6" id="54,53" style=""></path><path d="M 468.1 103.3 L 513.1 103.3 L 513.1 129.4" id="55,54" style=""></path><path d="M 350.0 77.1 L 468.1 77.1 L 468.1 103.3" id="56,55" style=""></path><path d="M 528.4 51.0 L 350.0 51.0 L 350.0 77.1" id="62,56" style=""></path><path d="M 680.6 103.3 L 664.9 103.3 L 664.9 129.4" id="58,57" style=""></path><path d="M 706.9 77.1 L 680.6 77.1 L 680.6 103.3" id="61,58" style=""></path><path d="M 733.2 103.3 L 749.0 103.3 L 749.0 129.4" id="60,59" style=""></path><path d="M 706.9 77.1 L 733.2 77.1 L 733.2 103.3" id="61,60" style=""></path><path d="M 528.4 51.0 L 706.9 51.0 L 706.9 77.1" id="62,61" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g></g><g class="toyplot-mark-Text" id="t3a49035b84c94ea5b80aa0ca410fb3c3"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(107.67366598031106,286.29889588921463)"><text x="-57.696000000000005" y="24.066" style="fill:rgb(0%,0%,0%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">defence</text></g></g></g><g class="toyplot-mark-Text" id="t0d4759f71e9a491faa6a4cdcbc67079d"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(107.67366598031106,286.29889588921463)"><text x="-51.024" y="48.066" style="fill:rgb(0%,0%,0%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">habitat</text></g></g></g></g><g transform="translate(410.0,42.0)"><text x="-126.798" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">A realization of independent evolution</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tc1ec1b0c4db444e9b9a387b8bc58add2";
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
        })(modules["toyplot.coordinates.Axis"],"tc49f0549926b467ab29c7179c6ef21dd",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0126788716224526, "min": -0.6846590676124484}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 290.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



```python
null_fits = [null_tree.pcm.fit_discrete_correlated_ctmc(
    null_data, model=model, state_names=state_names, root_prior=root_prior,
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

## A smaller demonstration: one component is missing

Suppose defence is unknown at a tip where habitat is observed. There are two compatible joint states, rather than a completely unobserved four-state tip. To isolate the effect of the missing entry, this example holds the main fit's Q and root prior fixed. Reusing `model_fit` with changed evidence would correctly fail its compatibility check; instead, `fixed_rates` evaluates a new conditioning problem without estimating rates again.


```python
missing = observed.copy()
missing.loc[0, 'defence'] = np.nan
conditioned = tree.pcm.infer_ancestral_states_discrete_correlated_ctmc(
    missing, model='dependent', state_names=state_names,
    fixed_rates=dependent.qmatrix, root_prior=dependent.root_prior)
conditioned['joint_posterior'].loc[[0]]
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
      <th>0</th>
      <td>0.946308</td>
      <td>0.0</td>
      <td>0.053692</td>
      <td>0.0</td>
    </tr>
  </tbody>
</table>
</div>



Only combinations compatible with the observed habitat receive mass. Defence uncertainty is informed by relatives and by the assumed coupling of rates. This is model-based imputation, so an incorrect dependence model can make it confidently wrong. If both components are missing, all four joint states are initially compatible and both marginals are inferred.

## A smaller demonstration: an irreversible hypothesis

A biological hypothesis may forbid loss of defence once acquired, while permitting habitat change in either direction. Such an exact zero is a structural constraint, not an extremely small estimated rate. `fixed_rates` uses `NaN` for free entries and nonnegative numbers for fixed direct rates; diagonal entries are ignored. In the independent model, fixing one member of an equality group fixes that entire group. Conflicting values for tied rates raise an error.

Below we evaluate the hypothesis against the main observed dataset, which was generated with reversals. The two loss transitions—present/open → absent/open and present/closed → absent/closed—are fixed to zero, leaving six free rates in the dependent model. This is an irreversible transition model. It does **not** impose the stricter Dollo condition of at most one origin of a complex trait across the entire tree: multiple gains remain possible in different lineages.


```python
fixed = np.full((4, 4), np.nan)
fixed[2, 0] = 0.0
fixed[3, 1] = 0.0
irreversible = tree.pcm.fit_discrete_correlated_ctmc(
    observed, model='dependent', state_names=state_names, fixed_rates=fixed,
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


<div class="toyplot" id="t42097b24460344f99d8de1a4403822d9" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="680.0px" height="310.0px" viewBox="0 0 680.0 310.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t70b07a2ef69044a18bf2a9f8a247f767"><g class="toyplot-coordinates-Cartesian" id="tf2e9ccce27da47fa9e512a5b38511a12"><clipPath id="t1cf44cb0fba3417389993c59d71bb4a7"><rect x="155.0" y="55.0" width="505.0" height="200.0"></rect></clipPath><g clip-path="url(#t1cf44cb0fba3417389993c59d71bb4a7)"><g class="toyplot-mark-Point" id="tb9a56e6950bf4fb3a8b7905dc533beb2"><g class="toyplot-Series"><g style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(319.00108, 79.30769230769232)"><rect x="-3.5" y="-3.5" width="7.0" height="7.0"></rect></g><g style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(244.55843, 125.46153846153845)"><rect x="-3.5" y="-3.5" width="7.0" height="7.0"></rect></g><g style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(237.28924999999998, 171.6153846153846)"><rect x="-3.5" y="-3.5" width="7.0" height="7.0"></rect></g><g style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(249.38515, 217.76923076923077)"><rect x="-3.5" y="-3.5" width="7.0" height="7.0"></rect></g></g></g><g class="toyplot-mark-Point" id="tee8f1cf6ca1f49a1957b9c92505a9975"><g class="toyplot-Series"><g style="fill:rgb(21.6%,49.4%,72.2%);fill-opacity:1.0;opacity:1.0;stroke:rgb(21.6%,49.4%,72.2%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(472.30473, 85.76923076923077)"><circle r="3.5"></circle></g><g style="fill:rgb(21.6%,49.4%,72.2%);fill-opacity:1.0;opacity:1.0;stroke:rgb(21.6%,49.4%,72.2%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(395.37694, 131.92307692307693)"><circle r="3.5"></circle></g><g style="fill:rgb(21.6%,49.4%,72.2%);fill-opacity:1.0;opacity:1.0;stroke:rgb(21.6%,49.4%,72.2%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(359.52477, 178.07692307692307)"><circle r="3.5"></circle></g><g style="fill:rgb(21.6%,49.4%,72.2%);fill-opacity:1.0;opacity:1.0;stroke:rgb(21.6%,49.4%,72.2%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(372.08335999999997, 224.23076923076923)"><circle r="3.5"></circle></g></g></g><g class="toyplot-mark-Point" id="t04a5b9221f5d4f249c697268e8dc02af"><g class="toyplot-Series"><g style="fill:rgb(87.8%,48.2%,22.4%);fill-opacity:1.0;opacity:1.0;stroke:rgb(87.8%,48.2%,22.4%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(569.05835, 92.23076923076923)"><circle r="3.5"></circle></g><g style="fill:rgb(87.8%,48.2%,22.4%);fill-opacity:1.0;opacity:1.0;stroke:rgb(87.8%,48.2%,22.4%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(409.24406, 138.3846153846154)"><circle r="3.5"></circle></g><g style="fill:rgb(87.8%,48.2%,22.4%);fill-opacity:1.0;opacity:1.0;stroke:rgb(87.8%,48.2%,22.4%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(381.68926999999996, 184.53846153846158)"><circle r="3.5"></circle></g><g style="fill:rgb(87.8%,48.2%,22.4%);fill-opacity:1.0;opacity:1.0;stroke:rgb(87.8%,48.2%,22.4%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(365.97527, 230.6923076923077)"><circle r="3.5"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="t5ba7877677a54efc9b7ea0f9d001dfc6" transform="translate(165.0,245.0)translate(0,10.0)"><line x1="72.28925" y1="0" x2="404.05835" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.0</text></g><g transform="translate(97.0,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(194.0,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(291.00000000000006,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.3</text></g><g transform="translate(388.0,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.4</text></g><g transform="translate(485.0,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g></g><g transform="translate(242.5,22)"><text x="-125.36400000000002" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Mean joint-state Brier score (lower is better)</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="tcbd51f12d79d4f7883cc72f162befb20" transform="translate(165.0,245.0)rotate(-90.0)translate(0,-10.0)"><g><g transform="translate(159.23076923076923,-6)rotate(90)"><text x="-61.160000000000004" y="2.8104999999999993" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:11.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">Independent</text></g><g transform="translate(113.07692307692308,-6)rotate(90)"><text x="-53.812000000000005" y="2.8104999999999993" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:11.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">Dependent</text></g><g transform="translate(66.92307692307692,-6)rotate(90)"><text x="-86.834" y="2.8104999999999993" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:11.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">Independent, rare</text></g><g transform="translate(20.769230769230766,-6)rotate(90)"><text x="-79.486" y="2.8104999999999993" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:11.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">Dependent, rare</text></g></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g><g class="toyplot-mark-Text" id="t174b51691501468f84f6c2b238b6795f"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(235.0,30.0)"><text x="-53.7845" y="2.8104999999999993" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:11.0px;font-weight:bold;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Known generating Q</text></g></g></g><g class="toyplot-mark-Text" id="t15c1dcbeae844a9781f7c1f2ce459b0d"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(400.0,30.0)"><text x="-39.4185" y="2.8104999999999993" style="fill:rgb(21.6%,49.4%,72.2%);fill-opacity:1.0;font-family:helvetica;font-size:11.0px;font-weight:bold;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Independent fit</text></g></g></g><g class="toyplot-mark-Text" id="t827f867011c04e8f88bfb376d8e8277d"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(555.0,30.0)"><text x="-35.139500000000005" y="2.8104999999999993" style="fill:rgb(87.8%,48.2%,22.4%);fill-opacity:1.0;font-family:helvetica;font-size:11.0px;font-weight:bold;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Dependent fit</text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t42097b24460344f99d8de1a4403822d9";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t70b07a2ef69044a18bf2a9f8a247f767";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tb9a56e6950bf4fb3a8b7905dc533beb2","data","point",["x", "y0"],[[0.158764, 0.082019, 0.074525, 0.086995], [3.14, 2.14, 1.1400000000000001, 0.14]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tee8f1cf6ca1f49a1957b9c92505a9975","data","point",["x", "y0"],[[0.316809, 0.237502, 0.200541, 0.213488], [3.0, 2.0, 1.0, 0.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t04a5b9221f5d4f249c697268e8dc02af","data","point",["x", "y0"],[[0.416555, 0.251798, 0.223391, 0.207191], [2.86, 1.8599999999999999, 0.86, -0.14]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t5ba7877677a54efc9b7ea0f9d001dfc6",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.5, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 485.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tcbd51f12d79d4f7883cc72f162befb20",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.45, "min": -0.45}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 180.0, "min": 0.0}, "scale": "linear"}]);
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
