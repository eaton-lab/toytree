<div class="nb-md-page-hook" aria-hidden="true"></div>

# Simulate correlated binary characters

`simulate_discrete_correlated_trait` generates two binary characters whose evolutionary rates may depend on one another. Use it to explore questions such as whether a defence is gained more often in one habitat, or whether a change in reproductive strategy accompanies a change in life history. Both characters are observed variables in this model.

The simulator implements the independent and dependent processes introduced by [Pagel (1994)](#references). We first explain how two binary characters form a four-state process, then simulate dependent evolution and compare it with an independent example. See the [trait simulation overview](pcm-simulate-traits.md) for other generators, or [hidden-state simulation](pcm-simulate-discrete-hidden.md) when the second component represents an unobserved rate regime.


```python
import numpy as np
import pandas as pd
import toyplot
import toytree

# Branch lengths represent millions of years in this illustration.
tree = toytree.rtree.birth_death_conditioned_tree(
    ntips=35,
    crown_age=3.0,
    seed=321,
)

# A required rate matrix specifies the four joint states: 00, 01, 10, 11.
# Each positive entry changes just one character at a time.
params = np.array([
    [0, 0.15, 0.15, 0],
    [1.2, 0, 0, 1.2],
    [1.2, 0, 0, 1.2],
    [0, 0.15, 0.15, 0],
])

tree.pcm.simulate_discrete_correlated_trait(params=params, seed=702).head()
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
      <th>X1</th>
      <th>X2</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>0</td>
      <td>0</td>
    </tr>
    <tr>
      <th>1</th>
      <td>0</td>
      <td>1</td>
    </tr>
    <tr>
      <th>2</th>
      <td>1</td>
      <td>1</td>
    </tr>
    <tr>
      <th>3</th>
      <td>1</td>
      <td>1</td>
    </tr>
    <tr>
      <th>4</th>
      <td>0</td>
      <td>0</td>
    </tr>
  </tbody>
</table>
</div>



## Two characters, one evolutionary process

A single binary character has two states. Two binary characters have four possible **combinations**, and it is these combinations that form the states of the continuous-time Markov chain (CTMC). A lineage carries one combination at the root. Changes occur along branches, and daughter lineages inherit the combination reached by their shared ancestor before continuing independently.

We will call our characters `defence` (absent or present) and `habitat` (open or closed). These labels are illustrative; the rates below are chosen for teaching rather than estimated from a biological dataset. The order of `names` fixes character order, while each list in `state_labels` fixes that character's state order.

| Joint index | Binary code | Defence | Habitat |
|---|---|---|---|
| 0 | 00 | absent | open |
| 1 | 01 | absent | closed |
| 2 | 10 | present | open |
| 3 | 11 | present | closed |

Rows of `params` identify the starting combination and columns identify the destination. Thus entry `[0, 2]` is a defence gain in open habitat, while `[1, 3]` is a defence gain in closed habitat. These need not have the same rate under the dependent model.

Only one character changes at an instant. The entries for 00 ↔ 11 and 01 ↔ 10 must therefore be zero. This constraint does **not** prevent both characters from differing across a branch: a lineage can make two successive changes before reaching the branch's end. The [ordinary discrete simulation page](pcm-simulate-discrete.md) explains the CTMC process for a single character.

## Choose independent or dependent rates

The two model options ask different evolutionary questions.

| `model` | Rates | Meaning |
|---|---|---|
| `"independent"` | Four directional rates | Each character has a gain and loss rate that remain the same in either state of the other character. |
| `"dependent"` | Eight conditional directional rates | Each character's gain and loss rates can change with the current state of the other character. |

For example, independent evolution requires the two defence-gain entries `[0, 2]` and `[1, 3]` to match. It also ties defence losses and both habitat-change directions across the appropriate combinations. The simulator checks these equalities; it does not silently average conflicting entries. The dependent model permits them to differ, but still prohibits simultaneous changes.

Dependence describes a **relationship between transition rates**. It does not establish a causal direction. A model allowing habitat-dependent defence gains can also allow defence-dependent habitat changes. Present-day association is a further, separate quantity: closely related species may share a combination because of one ancestral event rather than many independent responses to the same ecological condition.

### Other parameters

`params` contains direct off-diagonal rates per unit of branch length. No additional rate multiplier is applied, and no rate matrix is invented when it is omitted. Diagonal entries are ignored and replaced by the negative sum of the outgoing rates when constructing the generator $Q$.

`root_prior` gives the four joint-state probabilities in the ordering above. Its default is uniform; a one-hot vector fixes the root combination. Use `"stationary"` to draw from the long-run distribution implied by $Q$ when that distribution is unique. The root prior is separate from the rates: independent transitions can begin with correlated character states.

`names` contains two distinct output names. `state_labels` maps each name to two ordered labels, using integers or strings of a consistent type within each character. Labels need not be alphabetical. The returned DataFrame has the two columns in `names` order and numeric node indices as rows. Its metadata retains the state ordering, $Q$, and resolved joint root prior.

By default, ancestors and tips are both returned. `tips_only=True` selects tips, and `inplace=True` also stores the columns as tree features. Tip-only storage leaves internal values missing. Retaining simulated ancestors is useful as known truth for reconstruction experiments; supply only the tips to a fit when reproducing the usual empirical setting.

Branches must be finite and nonnegative; zero-length branches preserve both parent characters exactly. The simulator supports unequal root-to-tip distances. If branches change from Myr to kyr, divide the rates by 1,000 to preserve the same process.

`seed` controls the random states. Repeating an integer seed with the same inputs reproduces a realization. A supplied NumPy `Generator` advances between calls, providing a reproducible sequence of different realizations. The result contains node states, not event times or a full record of changes along each branch.

## Interpret the rates and probabilities

Our main matrix favors two persistent combinations: absent/open and present/closed. Leaving either combination has two possible routes, each at rate 0.15 per Myr. Its total exit rate is therefore 0.30, giving a mean waiting time of $1/0.30\approx3.33$ Myr before the next change. From either mismatched combination, the two outgoing rates are 1.2 each, so the mean waiting time is about 0.42 Myr.

This makes defence gains eight times faster in closed habitat than in open habitat: 1.2 compared with 0.15 per Myr. The ratio concerns the rate while a lineage is in the relevant starting combination. It does not say that a sampled species is eight times more likely to possess a defence.

Use `get_markov_model` as a convenient way to inspect the specified four-state generator and calculate branch probabilities. Here `"ARD"` simply accepts our supplied directional matrix; the paired-character simulator separately enforces its single-character-change structure.


```python
# Give the compound states short, readable labels for the displayed matrices.
joint_labels = ["absent/open", "absent/closed", "present/open", "present/closed"]
root_prior = np.full(4, 0.25)

markov = toytree.pcm.get_markov_model(
    nstates=4,
    model="ARD",
    relative_rates=params,
    rate_scalar=1.0,
    root_prior=root_prior,
)

# The negative diagonal is the total exit rate with its sign reversed.
pd.DataFrame(markov.qmatrix, index=joint_labels, columns=joint_labels)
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
      <th>absent/open</th>
      <th>absent/closed</th>
      <th>present/open</th>
      <th>present/closed</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>absent/open</th>
      <td>-0.3</td>
      <td>0.15</td>
      <td>0.15</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>absent/closed</th>
      <td>1.2</td>
      <td>-2.40</td>
      <td>0.00</td>
      <td>1.2</td>
    </tr>
    <tr>
      <th>present/open</th>
      <td>1.2</td>
      <td>0.00</td>
      <td>-2.40</td>
      <td>1.2</td>
    </tr>
    <tr>
      <th>present/closed</th>
      <td>0.0</td>
      <td>0.15</td>
      <td>0.15</td>
      <td>-0.3</td>
    </tr>
  </tbody>
</table>
</div>




```python
# A one-Myr branch can include zero, one, or several changes.
transition = markov.get_transition_probability_matrix(1.0)
pd.DataFrame(transition, index=joint_labels, columns=joint_labels).round(3)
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
      <th>absent/open</th>
      <th>absent/closed</th>
      <th>present/open</th>
      <th>present/closed</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>absent/open</th>
      <td>0.819</td>
      <td>0.052</td>
      <td>0.052</td>
      <td>0.078</td>
    </tr>
    <tr>
      <th>absent/closed</th>
      <td>0.415</td>
      <td>0.131</td>
      <td>0.040</td>
      <td>0.415</td>
    </tr>
    <tr>
      <th>present/open</th>
      <td>0.415</td>
      <td>0.040</td>
      <td>0.131</td>
      <td>0.415</td>
    </tr>
    <tr>
      <th>present/closed</th>
      <td>0.078</td>
      <td>0.052</td>
      <td>0.052</td>
      <td>0.819</td>
    </tr>
  </tbody>
</table>
</div>



The second table contains **probabilities**, and each row sums to one. In particular, the probability of ending at present/closed after starting at absent/open is positive even though the corresponding entry of $Q$ is zero. The lineage can reach that endpoint through two separate single-character changes.

A rate is an instantaneous quantity; the branch-end probability combines every possible history over the specified duration. A long branch can contain several gains and losses even when its endpoints match. This is why counting differences between node states does not recover the number of evolutionary events.

## Example: dependent evolution of defence and habitat

We now use the same matrix to generate a complete realization. Both root characters are drawn together from the uniform joint prior. `inplace=True` makes the returned traits available to the annotation methods without manually matching rows to nodes.


```python
state_labels = {
    "defence": ["absent", "present"],
    "habitat": ["open", "closed"],
}
names = tuple(state_labels)

truth = tree.pcm.simulate_discrete_correlated_trait(
    model="dependent",
    params=params,
    names=names,
    state_labels=state_labels,
    root_prior=root_prior,
    inplace=True,
    seed=702,
)
```

Draw the two observed characters in separate tip-tile rows. Green means absent in the defence row and open in the habitat row; orange means present and closed. Matching colors therefore mark the persistent combinations in this particular example. Two legends keep the biological meanings explicit.

The drawing also shows why association among many tips may reflect shared ancestry. A block of relatives can inherit the same combination rather than independently acquiring it.


```python
# Explicit palettes preserve the biological color meanings across drawings.
# String categories are mapped alphabetically, so habitat uses reversed colors.
defence_palette = toyplot.color.Palette(["#66c2a5", "#fc8d62"])
habitat_palette = toyplot.color.Palette(["#fc8d62", "#66c2a5"])

canvas, axes, mark = tree.draw(
    width=680,
    height=400,
    layout="d",
    scale_bar=True,
    tip_labels_style={"font-size": 12},
    label="Dependent evolution of two observed characters",
)

mark_defence = tree.annotate.add_tip_tiles(
    axes, color=("defence", defence_palette), offset=40, depth=18,
)
mark_habitat = tree.annotate.add_tip_tiles(
    axes, color=("habitat", habitat_palette), offset=63, depth=18,
)

# Tile offsets, row-label shifts, and legend offsets are in pixels.
row_style = {
    "fill": "#262626",
    "text-anchor": "end",
    "-toyplot-anchor-shift": -15,
}
axes.text(0, 0, "Defence", style={"baseline-shift": -49, **row_style})
axes.text(0, 0, "Habitat", style={"baseline-shift": -72, **row_style})

legend_defence = tree.annotate.add_legend_from_annotation_marker(
    axes, mark_defence, side="height", offset=(0, -50), label="Defence",
)
legend_habitat = tree.annotate.add_legend_from_annotation_marker(
    axes, mark_habitat, side="height", offset=(0, 50), label="Habitat",
)
```


<div class="toyplot" id="ta38b6dd00885405690a17a4f5bbc211b" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="680.0px" height="400.0px" viewBox="0 0 680.0 400.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="te006fdc0b2834387a1863cf9cfeb0cfd"><g class="toyplot-coordinates-Cartesian" id="t2fe3b753337c4d4eaf610179712f371d"><clipPath id="t62c443d6bcc04ecd8cbcbb8400a3e9a7"><rect x="87.34683130483988" y="50.0" width="580.0" height="300.0"></rect></clipPath><g clip-path="url(#t62c443d6bcc04ecd8cbcbb8400a3e9a7)"></g><g class="toyplot-coordinates-Axis" id="t7e6ea39c1c4e4f52bed3cf582b93c8ac" transform="translate(87.34683130483988,350.0)rotate(-90.0)"><line x1="80.67095617268416" y1="0" x2="299.004062269473" y2="0" style=""></line><g><line x1="80.67095617268416" y1="0" x2="80.67095617268416" y2="5.0" style=""></line><line x1="153.4486582049471" y1="0" x2="153.4486582049471" y2="5.0" style=""></line><line x1="226.22636023721" y1="0" x2="226.22636023721" y2="5.0" style=""></line><line x1="299.00406226947297" y1="0" x2="299.00406226947297" y2="5.0" style=""></line></g><g><g transform="translate(80.67095617268416,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(153.4486582049471,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(226.22636023721,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(299.00406226947297,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="td90e69c5781d4301837ac0653a55770b"><clipPath id="t11904506e5334befbc678297f7b38512"><rect x="35.0" y="35.0" width="610.0" height="330.0"></rect></clipPath><g clip-path="url(#t11904506e5334befbc678297f7b38512)"><g class="toytree-Annotation-TipTiles" id="tbd48d763724d45b2a7508fd540889bec" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 103.07736 309.32904 L 116.0163 309.32904 L 116.0163 327.32904 L 103.07736 327.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 116.0163 309.32904 L 128.95525 309.32904 L 128.95525 327.32904 L 116.0163 327.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 128.95525 309.32904 L 141.89419 309.32904 L 141.89419 327.32904 L 128.95525 327.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 141.89419 309.32904 L 154.83313 309.32904 L 154.83313 327.32904 L 141.89419 327.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 154.83313 309.32904 L 167.77208 309.32904 L 167.77208 327.32904 L 154.83313 327.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 167.77208 309.32904 L 180.71102 309.32904 L 180.71102 327.32904 L 167.77208 327.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 180.71102 309.32904 L 193.64996 309.32904 L 193.64996 327.32904 L 180.71102 327.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 193.64996 309.32904 L 206.58891 309.32904 L 206.58891 327.32904 L 193.64996 327.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 206.58891 309.32904 L 219.52785 309.32904 L 219.52785 327.32904 L 206.58891 327.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 219.52785 309.32904 L 232.46679 309.32904 L 232.46679 327.32904 L 219.52785 327.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 232.46679 309.32904 L 245.40574 309.32904 L 245.40574 327.32904 L 232.46679 327.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 245.40574 309.32904 L 258.34468 309.32904 L 258.34468 327.32904 L 245.40574 327.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 258.34468 309.32904 L 271.28363 309.32904 L 271.28363 327.32904 L 258.34468 327.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 271.28363 309.32904 L 284.22257 309.32904 L 284.22257 327.32904 L 271.28363 327.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 284.22257 309.32904 L 297.16151 309.32904 L 297.16151 327.32904 L 284.22257 327.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 297.16151 309.32904 L 310.10046 309.32904 L 310.10046 327.32904 L 297.16151 327.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 310.10046 309.32904 L 323.0394 309.32904 L 323.0394 327.32904 L 310.10046 327.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 323.0394 309.32904 L 335.97834 309.32904 L 335.97834 327.32904 L 323.0394 327.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 335.97834 309.32904 L 348.91729 309.32904 L 348.91729 327.32904 L 335.97834 327.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 348.91729 309.32904 L 361.85623 309.32904 L 361.85623 327.32904 L 348.91729 327.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 361.85623 309.32904 L 374.79517 309.32904 L 374.79517 327.32904 L 361.85623 327.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 374.79517 309.32904 L 387.73412 309.32904 L 387.73412 327.32904 L 374.79517 327.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 387.73412 309.32904 L 400.67306 309.32904 L 400.67306 327.32904 L 387.73412 327.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 400.67306 309.32904 L 413.612 309.32904 L 413.612 327.32904 L 400.67306 327.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 413.612 309.32904 L 426.55095 309.32904 L 426.55095 327.32904 L 413.612 327.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 426.55095 309.32904 L 439.48989 309.32904 L 439.48989 327.32904 L 426.55095 327.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 439.48989 309.32904 L 452.42884 309.32904 L 452.42884 327.32904 L 439.48989 327.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 452.42884 309.32904 L 465.36778 309.32904 L 465.36778 327.32904 L 452.42884 327.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 465.36778 309.32904 L 478.30672 309.32904 L 478.30672 327.32904 L 465.36778 327.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 478.30672 309.32904 L 491.24567 309.32904 L 491.24567 327.32904 L 478.30672 327.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 491.24567 309.32904 L 504.18461 309.32904 L 504.18461 327.32904 L 491.24567 327.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 504.18461 309.32904 L 517.12355 309.32904 L 517.12355 327.32904 L 504.18461 327.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-32" d="M 517.12355 309.32904 L 530.0625 309.32904 L 530.0625 327.32904 L 517.12355 327.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-33" d="M 530.0625 309.32904 L 543.00144 309.32904 L 543.00144 327.32904 L 530.0625 327.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-34" d="M 543.00144 309.32904 L 555.94038 309.32904 L 555.94038 327.32904 L 543.00144 327.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-Annotation-TipTiles" id="t944da4306b404f1381856adf71478bce" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 103.07736 332.32904 L 116.0163 332.32904 L 116.0163 350.32904 L 103.07736 350.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 116.0163 332.32904 L 128.95525 332.32904 L 128.95525 350.32904 L 116.0163 350.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 128.95525 332.32904 L 141.89419 332.32904 L 141.89419 350.32904 L 128.95525 350.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 141.89419 332.32904 L 154.83313 332.32904 L 154.83313 350.32904 L 141.89419 350.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 154.83313 332.32904 L 167.77208 332.32904 L 167.77208 350.32904 L 154.83313 350.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 167.77208 332.32904 L 180.71102 332.32904 L 180.71102 350.32904 L 167.77208 350.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 180.71102 332.32904 L 193.64996 332.32904 L 193.64996 350.32904 L 180.71102 350.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 193.64996 332.32904 L 206.58891 332.32904 L 206.58891 350.32904 L 193.64996 350.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 206.58891 332.32904 L 219.52785 332.32904 L 219.52785 350.32904 L 206.58891 350.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 219.52785 332.32904 L 232.46679 332.32904 L 232.46679 350.32904 L 219.52785 350.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 232.46679 332.32904 L 245.40574 332.32904 L 245.40574 350.32904 L 232.46679 350.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 245.40574 332.32904 L 258.34468 332.32904 L 258.34468 350.32904 L 245.40574 350.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 258.34468 332.32904 L 271.28363 332.32904 L 271.28363 350.32904 L 258.34468 350.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 271.28363 332.32904 L 284.22257 332.32904 L 284.22257 350.32904 L 271.28363 350.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 284.22257 332.32904 L 297.16151 332.32904 L 297.16151 350.32904 L 284.22257 350.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 297.16151 332.32904 L 310.10046 332.32904 L 310.10046 350.32904 L 297.16151 350.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 310.10046 332.32904 L 323.0394 332.32904 L 323.0394 350.32904 L 310.10046 350.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 323.0394 332.32904 L 335.97834 332.32904 L 335.97834 350.32904 L 323.0394 350.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 335.97834 332.32904 L 348.91729 332.32904 L 348.91729 350.32904 L 335.97834 350.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 348.91729 332.32904 L 361.85623 332.32904 L 361.85623 350.32904 L 348.91729 350.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 361.85623 332.32904 L 374.79517 332.32904 L 374.79517 350.32904 L 361.85623 350.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 374.79517 332.32904 L 387.73412 332.32904 L 387.73412 350.32904 L 374.79517 350.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 387.73412 332.32904 L 400.67306 332.32904 L 400.67306 350.32904 L 387.73412 350.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 400.67306 332.32904 L 413.612 332.32904 L 413.612 350.32904 L 400.67306 350.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 413.612 332.32904 L 426.55095 332.32904 L 426.55095 350.32904 L 413.612 350.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 426.55095 332.32904 L 439.48989 332.32904 L 439.48989 350.32904 L 426.55095 350.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 439.48989 332.32904 L 452.42884 332.32904 L 452.42884 350.32904 L 439.48989 350.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 452.42884 332.32904 L 465.36778 332.32904 L 465.36778 350.32904 L 452.42884 350.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 465.36778 332.32904 L 478.30672 332.32904 L 478.30672 350.32904 L 465.36778 350.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 478.30672 332.32904 L 491.24567 332.32904 L 491.24567 350.32904 L 478.30672 350.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 491.24567 332.32904 L 504.18461 332.32904 L 504.18461 350.32904 L 491.24567 350.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 504.18461 332.32904 L 517.12355 332.32904 L 517.12355 350.32904 L 504.18461 350.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-32" d="M 517.12355 332.32904 L 530.0625 332.32904 L 530.0625 350.32904 L 517.12355 350.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-33" d="M 530.0625 332.32904 L 543.00144 332.32904 L 543.00144 350.32904 L 530.0625 350.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-34" d="M 543.00144 332.32904 L 555.94038 332.32904 L 555.94038 350.32904 L 543.00144 350.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="teee776cd6b3e4826861c3ef9fecdfc94"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 119.3 233.5 L 109.5 233.5 L 109.5 269.3" id="36,0" style=""></path><path d="M 129.0 249.5 L 122.5 249.5 L 122.5 269.3" id="35,1" style=""></path><path d="M 129.0 249.5 L 135.4 249.5 L 135.4 269.3" id="35,2" style=""></path><path d="M 154.8 238.1 L 148.4 238.1 L 148.4 269.3" id="37,3" style=""></path><path d="M 154.8 238.1 L 161.3 238.1 L 161.3 269.3" id="37,4" style=""></path><path d="M 155.6 170.8 L 174.2 170.8 L 174.2 269.3" id="39,5" style=""></path><path d="M 193.6 240.9 L 187.2 240.9 L 187.2 269.3" id="40,6" style=""></path><path d="M 193.6 240.9 L 200.1 240.9 L 200.1 269.3" id="40,7" style=""></path><path d="M 203.4 193.1 L 213.1 193.1 L 213.1 269.3" id="41,8" style=""></path><path d="M 232.5 236.6 L 226.0 236.6 L 226.0 269.3" id="42,9" style=""></path><path d="M 232.5 236.6 L 238.9 236.6 L 238.9 269.3" id="42,10" style=""></path><path d="M 242.2 148.4 L 251.9 148.4 L 251.9 269.3" id="43,11" style=""></path><path d="M 271.3 199.9 L 264.8 199.9 L 264.8 269.3" id="45,12" style=""></path><path d="M 271.3 199.9 L 277.8 199.9 L 277.8 269.3" id="45,13" style=""></path><path d="M 300.4 209.4 L 290.7 209.4 L 290.7 269.3" id="47,14" style=""></path><path d="M 310.1 255.0 L 303.6 255.0 L 303.6 269.3" id="46,15" style=""></path><path d="M 310.1 255.0 L 316.6 255.0 L 316.6 269.3" id="46,16" style=""></path><path d="M 315.0 132.4 L 329.5 132.4 L 329.5 269.3" id="48,17" style=""></path><path d="M 348.9 236.2 L 342.4 236.2 L 342.4 269.3" id="50,18" style=""></path><path d="M 348.9 236.2 L 355.4 236.2 L 355.4 269.3" id="50,19" style=""></path><path d="M 358.6 234.5 L 368.3 234.5 L 368.3 269.3" id="51,20" style=""></path><path d="M 403.9 184.3 L 381.3 184.3 L 381.3 269.3" id="57,21" style=""></path><path d="M 400.7 264.4 L 394.2 264.4 L 394.2 269.3" id="52,22" style=""></path><path d="M 400.7 264.4 L 407.1 264.4 L 407.1 269.3" id="52,23" style=""></path><path d="M 410.4 252.4 L 420.1 252.4 L 420.1 269.3" id="53,24" style=""></path><path d="M 442.7 251.7 L 433.0 251.7 L 433.0 269.3" id="55,25" style=""></path><path d="M 452.4 257.2 L 446.0 257.2 L 446.0 269.3" id="54,26" style=""></path><path d="M 452.4 257.2 L 458.9 257.2 L 458.9 269.3" id="54,27" style=""></path><path d="M 478.3 175.3 L 471.8 175.3 L 471.8 269.3" id="58,28" style=""></path><path d="M 478.3 175.3 L 484.8 175.3 L 484.8 269.3" id="58,29" style=""></path><path d="M 504.2 197.8 L 497.7 197.8 L 497.7 269.3" id="59,30" style=""></path><path d="M 504.2 197.8 L 510.7 197.8 L 510.7 269.3" id="59,31" style=""></path><path d="M 530.1 233.7 L 523.6 233.7 L 523.6 269.3" id="63,32" style=""></path><path d="M 530.1 233.7 L 536.5 233.7 L 536.5 269.3" id="63,33" style=""></path><path d="M 389.0 51.0 L 549.5 51.0 L 549.5 269.3" id="68,34" style=""></path><path d="M 119.3 233.5 L 129.0 233.5 L 129.0 249.5" id="36,35" style=""></path><path d="M 137.0 224.6 L 119.3 224.6 L 119.3 233.5" id="38,36" style=""></path><path d="M 137.0 224.6 L 154.8 224.6 L 154.8 238.1" id="38,37" style=""></path><path d="M 155.6 170.8 L 137.0 170.8 L 137.0 224.6" id="39,38" style=""></path><path d="M 228.5 64.1 L 155.6 64.1 L 155.6 170.8" id="67,39" style=""></path><path d="M 203.4 193.1 L 193.6 193.1 L 193.6 240.9" id="41,40" style=""></path><path d="M 222.8 124.6 L 203.4 124.6 L 203.4 193.1" id="44,41" style=""></path><path d="M 242.2 148.4 L 232.5 148.4 L 232.5 236.6" id="43,42" style=""></path><path d="M 222.8 124.6 L 242.2 124.6 L 242.2 148.4" id="44,43" style=""></path><path d="M 301.3 90.7 L 222.8 90.7 L 222.8 124.6" id="66,44" style=""></path><path d="M 293.1 116.7 L 271.3 116.7 L 271.3 199.9" id="49,45" style=""></path><path d="M 300.4 209.4 L 310.1 209.4 L 310.1 255.0" id="47,46" style=""></path><path d="M 315.0 132.4 L 300.4 132.4 L 300.4 209.4" id="48,47" style=""></path><path d="M 293.1 116.7 L 315.0 116.7 L 315.0 132.4" id="49,48" style=""></path><path d="M 379.8 93.6 L 293.1 93.6 L 293.1 116.7" id="65,49" style=""></path><path d="M 358.6 234.5 L 348.9 234.5 L 348.9 236.2" id="51,50" style=""></path><path d="M 403.1 128.4 L 358.6 128.4 L 358.6 234.5" id="62,51" style=""></path><path d="M 410.4 252.4 L 400.7 252.4 L 400.7 264.4" id="53,52" style=""></path><path d="M 426.6 214.7 L 410.4 214.7 L 410.4 252.4" id="56,53" style=""></path><path d="M 442.7 251.7 L 452.4 251.7 L 452.4 257.2" id="55,54" style=""></path><path d="M 426.6 214.7 L 442.7 214.7 L 442.7 251.7" id="56,55" style=""></path><path d="M 403.9 184.3 L 426.6 184.3 L 426.6 214.7" id="57,56" style=""></path><path d="M 447.6 172.3 L 403.9 172.3 L 403.9 184.3" id="61,57" style=""></path><path d="M 491.2 173.9 L 478.3 173.9 L 478.3 175.3" id="60,58" style=""></path><path d="M 491.2 173.9 L 504.2 173.9 L 504.2 197.8" id="60,59" style=""></path><path d="M 447.6 172.3 L 491.2 172.3 L 491.2 173.9" id="61,60" style=""></path><path d="M 403.1 128.4 L 447.6 128.4 L 447.6 172.3" id="62,61" style=""></path><path d="M 466.6 128.2 L 403.1 128.2 L 403.1 128.4" id="64,62" style=""></path><path d="M 466.6 128.2 L 530.1 128.2 L 530.1 233.7" id="64,63" style=""></path><path d="M 379.8 93.6 L 466.6 93.6 L 466.6 128.2" id="65,64" style=""></path><path d="M 301.3 90.7 L 379.8 90.7 L 379.8 93.6" id="66,65" style=""></path><path d="M 228.5 64.1 L 301.3 64.1 L 301.3 90.7" id="67,66" style=""></path><path d="M 389.0 51.0 L 228.5 51.0 L 228.5 64.1" id="68,67" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(109.547,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(122.486,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(135.425,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(148.364,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(161.303,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(174.242,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(187.18,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(200.119,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(213.058,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(225.997,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(238.936,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(251.875,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r34</text></g><g class="toytree-TipLabel" transform="translate(264.814,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(277.753,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r33</text></g><g class="toytree-TipLabel" transform="translate(290.692,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r32</text></g><g class="toytree-TipLabel" transform="translate(303.631,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(316.57,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(329.509,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(342.448,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(355.387,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r30</text></g><g class="toytree-TipLabel" transform="translate(368.326,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(381.265,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(394.204,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r28</text></g><g class="toytree-TipLabel" transform="translate(407.143,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(420.081,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(433.02,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(445.959,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(458.898,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r29</text></g><g class="toytree-TipLabel" transform="translate(471.837,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(484.776,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(497.715,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(510.654,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r31</text></g><g class="toytree-TipLabel" transform="translate(523.593,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(536.532,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(549.471,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g></g></g><g class="toyplot-mark-Text" id="t4fcc5cee3dc04e84b60f41ef4645eee1"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(109.54683130483988,269.3290438273159)"><text x="-59.68800000000001" y="52.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Defence</text></g></g></g><g class="toyplot-mark-Text" id="t719c8ce8c9db497d9a214338c8beb068"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(109.54683130483988,269.3290438273159)"><text x="-53.016" y="75.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Habitat</text></g></g></g><g id="t804881b0261945e6ba44f9ccaed1bf19" class="toytree-Annotation-Legend" transform="translate(572.1709116920206,102.96249077892143)"><g transform="translate(5.0,7.199999999999999)" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,7.199999999999999)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">absent</text></g><g transform="translate(5.0,29.599999999999998)" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,29.599999999999998)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">present</text></g><g transform="translate(28.76,-15.2)"><text x="-23.34" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Defence</text></g></g><g id="tf94f758e7b7748099aa6501fff650f43" class="toytree-Annotation-Legend" transform="translate(572.1709116920206,202.96249077892145)"><g transform="translate(5.0,7.199999999999999)" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,7.199999999999999)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">closed</text></g><g transform="translate(5.0,29.599999999999998)" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,29.599999999999998)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">open</text></g><g transform="translate(26.09,-15.2)"><text x="-20.334" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Habitat</text></g></g></g><g transform="translate(340.0,42.0)"><text x="-162.204" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Dependent evolution of two observed characters</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "te006fdc0b2834387a1863cf9cfeb0cfd";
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
        })(modules["toyplot.coordinates.Axis"],"t7e6ea39c1c4e4f52bed3cf582b93c8ac",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.013684654814816, "min": -1.1084570400000002}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 300.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


This is a useful simulated dataset for asking whether an analysis can detect evolutionary dependence. Select `truth.iloc[:tree.ntips]` to pass only the observed tips to `fit_discrete_correlated_ctmc`. The [correlated fitting and reconstruction page](pcm-fit-discrete-correlated.md) compares independent and dependent fits, interprets estimated rates, and reconstructs joint ancestral states.

Keep `truth` as the reference for that experiment. Passing its internal rows to the fitter would turn unknown ancestors into observed evidence and make the problem much easier than the usual empirical analysis.

## Smaller example: independent evolution

Now defence gains and losses have rates 0.7 and 0.5 in either habitat. Habitat switches from open to closed at 0.6 and from closed to open at 0.4, regardless of defence. The repeated entries in the matrix express those four equalities.

We keep the same tree and uniform root prior. Both components have their own dynamics, but neither changes its transition rate in response to the other component's current state.


```python
# Four independent directional rates appear twice in the compound matrix.
independent_params = np.array([
    [0, 0.6, 0.7, 0],
    [0.4, 0, 0, 0.7],
    [0.5, 0, 0, 0.6],
    [0, 0.5, 0.4, 0],
])

# Use different feature names to retain the dependent realization as well.
independent_names = ("independent_defence", "independent_habitat")
independent_states = dict(zip(independent_names, state_labels.values()))

independent = tree.pcm.simulate_discrete_correlated_trait(
    model="independent",
    params=independent_params,
    names=independent_names,
    state_labels=independent_states,
    root_prior=root_prior,
    inplace=True,
    seed=712,
)
```


```python
canvas, axes, mark = tree.draw(
    width=680,
    height=400,
    layout="d",
    scale_bar=True,
    tip_labels_style={"font-size": 12},
    label="Independent evolution on the same tree",
)

mark_defence = tree.annotate.add_tip_tiles(
    axes, color=("independent_defence", defence_palette), offset=40, depth=18,
)
mark_habitat = tree.annotate.add_tip_tiles(
    axes, color=("independent_habitat", habitat_palette), offset=63, depth=18,
)

# Tile offsets, row-label shifts, and legend offsets are in pixels.
row_style = {
    "fill": "#262626",
    "text-anchor": "end",
    "-toyplot-anchor-shift": -15,
}
axes.text(0, 0, "Defence", style={"baseline-shift": -49, **row_style})
axes.text(0, 0, "Habitat", style={"baseline-shift": -72, **row_style})

legend_defence = tree.annotate.add_legend_from_annotation_marker(
    axes, mark_defence, side="height", offset=(0, -50), label="Defence",
)
legend_habitat = tree.annotate.add_legend_from_annotation_marker(
    axes, mark_habitat, side="height", offset=(0, 50), label="Habitat",
)
```


<div class="toyplot" id="tdfe9ca5f496e4a6abe90f2d2f59dcccf" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="680.0px" height="400.0px" viewBox="0 0 680.0 400.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t1dd69121969b4f64913d478d21f0c34a"><g class="toyplot-coordinates-Cartesian" id="t056203af659d48f689073bf2bf921d6e"><clipPath id="t88f4641f8ebc44b7a06835930dee63e2"><rect x="87.34683130483988" y="50.0" width="580.0" height="300.0"></rect></clipPath><g clip-path="url(#t88f4641f8ebc44b7a06835930dee63e2)"></g><g class="toyplot-coordinates-Axis" id="tbbc33cb4a8924c768ecdacd725af4347" transform="translate(87.34683130483988,350.0)rotate(-90.0)"><line x1="80.67095617268416" y1="0" x2="299.004062269473" y2="0" style=""></line><g><line x1="80.67095617268416" y1="0" x2="80.67095617268416" y2="5.0" style=""></line><line x1="153.4486582049471" y1="0" x2="153.4486582049471" y2="5.0" style=""></line><line x1="226.22636023721" y1="0" x2="226.22636023721" y2="5.0" style=""></line><line x1="299.00406226947297" y1="0" x2="299.00406226947297" y2="5.0" style=""></line></g><g><g transform="translate(80.67095617268416,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(153.4486582049471,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(226.22636023721,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(299.00406226947297,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tb6b17445d6b5457f91db5194978dbe2a"><clipPath id="t9ac38339c5144e679c5c127b058e378b"><rect x="35.0" y="35.0" width="610.0" height="330.0"></rect></clipPath><g clip-path="url(#t9ac38339c5144e679c5c127b058e378b)"><g class="toytree-Annotation-TipTiles" id="t4ec7deb0a627478598274a8aa8407a0c" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 103.07736 309.32904 L 116.0163 309.32904 L 116.0163 327.32904 L 103.07736 327.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 116.0163 309.32904 L 128.95525 309.32904 L 128.95525 327.32904 L 116.0163 327.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 128.95525 309.32904 L 141.89419 309.32904 L 141.89419 327.32904 L 128.95525 327.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 141.89419 309.32904 L 154.83313 309.32904 L 154.83313 327.32904 L 141.89419 327.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 154.83313 309.32904 L 167.77208 309.32904 L 167.77208 327.32904 L 154.83313 327.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 167.77208 309.32904 L 180.71102 309.32904 L 180.71102 327.32904 L 167.77208 327.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 180.71102 309.32904 L 193.64996 309.32904 L 193.64996 327.32904 L 180.71102 327.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 193.64996 309.32904 L 206.58891 309.32904 L 206.58891 327.32904 L 193.64996 327.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 206.58891 309.32904 L 219.52785 309.32904 L 219.52785 327.32904 L 206.58891 327.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 219.52785 309.32904 L 232.46679 309.32904 L 232.46679 327.32904 L 219.52785 327.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 232.46679 309.32904 L 245.40574 309.32904 L 245.40574 327.32904 L 232.46679 327.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 245.40574 309.32904 L 258.34468 309.32904 L 258.34468 327.32904 L 245.40574 327.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 258.34468 309.32904 L 271.28363 309.32904 L 271.28363 327.32904 L 258.34468 327.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 271.28363 309.32904 L 284.22257 309.32904 L 284.22257 327.32904 L 271.28363 327.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 284.22257 309.32904 L 297.16151 309.32904 L 297.16151 327.32904 L 284.22257 327.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 297.16151 309.32904 L 310.10046 309.32904 L 310.10046 327.32904 L 297.16151 327.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 310.10046 309.32904 L 323.0394 309.32904 L 323.0394 327.32904 L 310.10046 327.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 323.0394 309.32904 L 335.97834 309.32904 L 335.97834 327.32904 L 323.0394 327.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 335.97834 309.32904 L 348.91729 309.32904 L 348.91729 327.32904 L 335.97834 327.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 348.91729 309.32904 L 361.85623 309.32904 L 361.85623 327.32904 L 348.91729 327.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 361.85623 309.32904 L 374.79517 309.32904 L 374.79517 327.32904 L 361.85623 327.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 374.79517 309.32904 L 387.73412 309.32904 L 387.73412 327.32904 L 374.79517 327.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 387.73412 309.32904 L 400.67306 309.32904 L 400.67306 327.32904 L 387.73412 327.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 400.67306 309.32904 L 413.612 309.32904 L 413.612 327.32904 L 400.67306 327.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 413.612 309.32904 L 426.55095 309.32904 L 426.55095 327.32904 L 413.612 327.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 426.55095 309.32904 L 439.48989 309.32904 L 439.48989 327.32904 L 426.55095 327.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 439.48989 309.32904 L 452.42884 309.32904 L 452.42884 327.32904 L 439.48989 327.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 452.42884 309.32904 L 465.36778 309.32904 L 465.36778 327.32904 L 452.42884 327.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 465.36778 309.32904 L 478.30672 309.32904 L 478.30672 327.32904 L 465.36778 327.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 478.30672 309.32904 L 491.24567 309.32904 L 491.24567 327.32904 L 478.30672 327.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 491.24567 309.32904 L 504.18461 309.32904 L 504.18461 327.32904 L 491.24567 327.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 504.18461 309.32904 L 517.12355 309.32904 L 517.12355 327.32904 L 504.18461 327.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-32" d="M 517.12355 309.32904 L 530.0625 309.32904 L 530.0625 327.32904 L 517.12355 327.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-33" d="M 530.0625 309.32904 L 543.00144 309.32904 L 543.00144 327.32904 L 530.0625 327.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-34" d="M 543.00144 309.32904 L 555.94038 309.32904 L 555.94038 327.32904 L 543.00144 327.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-Annotation-TipTiles" id="t57a4602f8d5e484cb94291c9ea9c1c48" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 103.07736 332.32904 L 116.0163 332.32904 L 116.0163 350.32904 L 103.07736 350.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 116.0163 332.32904 L 128.95525 332.32904 L 128.95525 350.32904 L 116.0163 350.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 128.95525 332.32904 L 141.89419 332.32904 L 141.89419 350.32904 L 128.95525 350.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 141.89419 332.32904 L 154.83313 332.32904 L 154.83313 350.32904 L 141.89419 350.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 154.83313 332.32904 L 167.77208 332.32904 L 167.77208 350.32904 L 154.83313 350.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 167.77208 332.32904 L 180.71102 332.32904 L 180.71102 350.32904 L 167.77208 350.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 180.71102 332.32904 L 193.64996 332.32904 L 193.64996 350.32904 L 180.71102 350.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 193.64996 332.32904 L 206.58891 332.32904 L 206.58891 350.32904 L 193.64996 350.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 206.58891 332.32904 L 219.52785 332.32904 L 219.52785 350.32904 L 206.58891 350.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 219.52785 332.32904 L 232.46679 332.32904 L 232.46679 350.32904 L 219.52785 350.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 232.46679 332.32904 L 245.40574 332.32904 L 245.40574 350.32904 L 232.46679 350.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 245.40574 332.32904 L 258.34468 332.32904 L 258.34468 350.32904 L 245.40574 350.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 258.34468 332.32904 L 271.28363 332.32904 L 271.28363 350.32904 L 258.34468 350.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 271.28363 332.32904 L 284.22257 332.32904 L 284.22257 350.32904 L 271.28363 350.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 284.22257 332.32904 L 297.16151 332.32904 L 297.16151 350.32904 L 284.22257 350.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 297.16151 332.32904 L 310.10046 332.32904 L 310.10046 350.32904 L 297.16151 350.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 310.10046 332.32904 L 323.0394 332.32904 L 323.0394 350.32904 L 310.10046 350.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 323.0394 332.32904 L 335.97834 332.32904 L 335.97834 350.32904 L 323.0394 350.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 335.97834 332.32904 L 348.91729 332.32904 L 348.91729 350.32904 L 335.97834 350.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 348.91729 332.32904 L 361.85623 332.32904 L 361.85623 350.32904 L 348.91729 350.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 361.85623 332.32904 L 374.79517 332.32904 L 374.79517 350.32904 L 361.85623 350.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 374.79517 332.32904 L 387.73412 332.32904 L 387.73412 350.32904 L 374.79517 350.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 387.73412 332.32904 L 400.67306 332.32904 L 400.67306 350.32904 L 387.73412 350.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 400.67306 332.32904 L 413.612 332.32904 L 413.612 350.32904 L 400.67306 350.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 413.612 332.32904 L 426.55095 332.32904 L 426.55095 350.32904 L 413.612 350.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 426.55095 332.32904 L 439.48989 332.32904 L 439.48989 350.32904 L 426.55095 350.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 439.48989 332.32904 L 452.42884 332.32904 L 452.42884 350.32904 L 439.48989 350.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 452.42884 332.32904 L 465.36778 332.32904 L 465.36778 350.32904 L 452.42884 350.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 465.36778 332.32904 L 478.30672 332.32904 L 478.30672 350.32904 L 465.36778 350.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 478.30672 332.32904 L 491.24567 332.32904 L 491.24567 350.32904 L 478.30672 350.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 491.24567 332.32904 L 504.18461 332.32904 L 504.18461 350.32904 L 491.24567 350.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 504.18461 332.32904 L 517.12355 332.32904 L 517.12355 350.32904 L 504.18461 350.32904 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-32" d="M 517.12355 332.32904 L 530.0625 332.32904 L 530.0625 350.32904 L 517.12355 350.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-33" d="M 530.0625 332.32904 L 543.00144 332.32904 L 543.00144 350.32904 L 530.0625 350.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-34" d="M 543.00144 332.32904 L 555.94038 332.32904 L 555.94038 350.32904 L 543.00144 350.32904 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="t88fd05f2c885489a80db8bac8be2f4af"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 119.3 233.5 L 109.5 233.5 L 109.5 269.3" id="36,0" style=""></path><path d="M 129.0 249.5 L 122.5 249.5 L 122.5 269.3" id="35,1" style=""></path><path d="M 129.0 249.5 L 135.4 249.5 L 135.4 269.3" id="35,2" style=""></path><path d="M 154.8 238.1 L 148.4 238.1 L 148.4 269.3" id="37,3" style=""></path><path d="M 154.8 238.1 L 161.3 238.1 L 161.3 269.3" id="37,4" style=""></path><path d="M 155.6 170.8 L 174.2 170.8 L 174.2 269.3" id="39,5" style=""></path><path d="M 193.6 240.9 L 187.2 240.9 L 187.2 269.3" id="40,6" style=""></path><path d="M 193.6 240.9 L 200.1 240.9 L 200.1 269.3" id="40,7" style=""></path><path d="M 203.4 193.1 L 213.1 193.1 L 213.1 269.3" id="41,8" style=""></path><path d="M 232.5 236.6 L 226.0 236.6 L 226.0 269.3" id="42,9" style=""></path><path d="M 232.5 236.6 L 238.9 236.6 L 238.9 269.3" id="42,10" style=""></path><path d="M 242.2 148.4 L 251.9 148.4 L 251.9 269.3" id="43,11" style=""></path><path d="M 271.3 199.9 L 264.8 199.9 L 264.8 269.3" id="45,12" style=""></path><path d="M 271.3 199.9 L 277.8 199.9 L 277.8 269.3" id="45,13" style=""></path><path d="M 300.4 209.4 L 290.7 209.4 L 290.7 269.3" id="47,14" style=""></path><path d="M 310.1 255.0 L 303.6 255.0 L 303.6 269.3" id="46,15" style=""></path><path d="M 310.1 255.0 L 316.6 255.0 L 316.6 269.3" id="46,16" style=""></path><path d="M 315.0 132.4 L 329.5 132.4 L 329.5 269.3" id="48,17" style=""></path><path d="M 348.9 236.2 L 342.4 236.2 L 342.4 269.3" id="50,18" style=""></path><path d="M 348.9 236.2 L 355.4 236.2 L 355.4 269.3" id="50,19" style=""></path><path d="M 358.6 234.5 L 368.3 234.5 L 368.3 269.3" id="51,20" style=""></path><path d="M 403.9 184.3 L 381.3 184.3 L 381.3 269.3" id="57,21" style=""></path><path d="M 400.7 264.4 L 394.2 264.4 L 394.2 269.3" id="52,22" style=""></path><path d="M 400.7 264.4 L 407.1 264.4 L 407.1 269.3" id="52,23" style=""></path><path d="M 410.4 252.4 L 420.1 252.4 L 420.1 269.3" id="53,24" style=""></path><path d="M 442.7 251.7 L 433.0 251.7 L 433.0 269.3" id="55,25" style=""></path><path d="M 452.4 257.2 L 446.0 257.2 L 446.0 269.3" id="54,26" style=""></path><path d="M 452.4 257.2 L 458.9 257.2 L 458.9 269.3" id="54,27" style=""></path><path d="M 478.3 175.3 L 471.8 175.3 L 471.8 269.3" id="58,28" style=""></path><path d="M 478.3 175.3 L 484.8 175.3 L 484.8 269.3" id="58,29" style=""></path><path d="M 504.2 197.8 L 497.7 197.8 L 497.7 269.3" id="59,30" style=""></path><path d="M 504.2 197.8 L 510.7 197.8 L 510.7 269.3" id="59,31" style=""></path><path d="M 530.1 233.7 L 523.6 233.7 L 523.6 269.3" id="63,32" style=""></path><path d="M 530.1 233.7 L 536.5 233.7 L 536.5 269.3" id="63,33" style=""></path><path d="M 389.0 51.0 L 549.5 51.0 L 549.5 269.3" id="68,34" style=""></path><path d="M 119.3 233.5 L 129.0 233.5 L 129.0 249.5" id="36,35" style=""></path><path d="M 137.0 224.6 L 119.3 224.6 L 119.3 233.5" id="38,36" style=""></path><path d="M 137.0 224.6 L 154.8 224.6 L 154.8 238.1" id="38,37" style=""></path><path d="M 155.6 170.8 L 137.0 170.8 L 137.0 224.6" id="39,38" style=""></path><path d="M 228.5 64.1 L 155.6 64.1 L 155.6 170.8" id="67,39" style=""></path><path d="M 203.4 193.1 L 193.6 193.1 L 193.6 240.9" id="41,40" style=""></path><path d="M 222.8 124.6 L 203.4 124.6 L 203.4 193.1" id="44,41" style=""></path><path d="M 242.2 148.4 L 232.5 148.4 L 232.5 236.6" id="43,42" style=""></path><path d="M 222.8 124.6 L 242.2 124.6 L 242.2 148.4" id="44,43" style=""></path><path d="M 301.3 90.7 L 222.8 90.7 L 222.8 124.6" id="66,44" style=""></path><path d="M 293.1 116.7 L 271.3 116.7 L 271.3 199.9" id="49,45" style=""></path><path d="M 300.4 209.4 L 310.1 209.4 L 310.1 255.0" id="47,46" style=""></path><path d="M 315.0 132.4 L 300.4 132.4 L 300.4 209.4" id="48,47" style=""></path><path d="M 293.1 116.7 L 315.0 116.7 L 315.0 132.4" id="49,48" style=""></path><path d="M 379.8 93.6 L 293.1 93.6 L 293.1 116.7" id="65,49" style=""></path><path d="M 358.6 234.5 L 348.9 234.5 L 348.9 236.2" id="51,50" style=""></path><path d="M 403.1 128.4 L 358.6 128.4 L 358.6 234.5" id="62,51" style=""></path><path d="M 410.4 252.4 L 400.7 252.4 L 400.7 264.4" id="53,52" style=""></path><path d="M 426.6 214.7 L 410.4 214.7 L 410.4 252.4" id="56,53" style=""></path><path d="M 442.7 251.7 L 452.4 251.7 L 452.4 257.2" id="55,54" style=""></path><path d="M 426.6 214.7 L 442.7 214.7 L 442.7 251.7" id="56,55" style=""></path><path d="M 403.9 184.3 L 426.6 184.3 L 426.6 214.7" id="57,56" style=""></path><path d="M 447.6 172.3 L 403.9 172.3 L 403.9 184.3" id="61,57" style=""></path><path d="M 491.2 173.9 L 478.3 173.9 L 478.3 175.3" id="60,58" style=""></path><path d="M 491.2 173.9 L 504.2 173.9 L 504.2 197.8" id="60,59" style=""></path><path d="M 447.6 172.3 L 491.2 172.3 L 491.2 173.9" id="61,60" style=""></path><path d="M 403.1 128.4 L 447.6 128.4 L 447.6 172.3" id="62,61" style=""></path><path d="M 466.6 128.2 L 403.1 128.2 L 403.1 128.4" id="64,62" style=""></path><path d="M 466.6 128.2 L 530.1 128.2 L 530.1 233.7" id="64,63" style=""></path><path d="M 379.8 93.6 L 466.6 93.6 L 466.6 128.2" id="65,64" style=""></path><path d="M 301.3 90.7 L 379.8 90.7 L 379.8 93.6" id="66,65" style=""></path><path d="M 228.5 64.1 L 301.3 64.1 L 301.3 90.7" id="67,66" style=""></path><path d="M 389.0 51.0 L 228.5 51.0 L 228.5 64.1" id="68,67" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(109.547,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(122.486,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(135.425,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(148.364,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(161.303,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(174.242,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(187.18,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(200.119,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(213.058,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(225.997,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(238.936,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(251.875,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r34</text></g><g class="toytree-TipLabel" transform="translate(264.814,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(277.753,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r33</text></g><g class="toytree-TipLabel" transform="translate(290.692,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r32</text></g><g class="toytree-TipLabel" transform="translate(303.631,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(316.57,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(329.509,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(342.448,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(355.387,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r30</text></g><g class="toytree-TipLabel" transform="translate(368.326,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(381.265,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(394.204,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r28</text></g><g class="toytree-TipLabel" transform="translate(407.143,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(420.081,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(433.02,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(445.959,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(458.898,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r29</text></g><g class="toytree-TipLabel" transform="translate(471.837,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(484.776,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(497.715,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(510.654,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r31</text></g><g class="toytree-TipLabel" transform="translate(523.593,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(536.532,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(549.471,269.329)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g></g></g><g class="toyplot-mark-Text" id="tba8e1d71c2bc4feda2908923842de795"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(109.54683130483988,269.3290438273159)"><text x="-59.68800000000001" y="52.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Defence</text></g></g></g><g class="toyplot-mark-Text" id="taa8c48bcafd54c2895b51fd52807a17a"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(109.54683130483988,269.3290438273159)"><text x="-53.016" y="75.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Habitat</text></g></g></g><g id="tc9e7c3f40cb643b2a9d2e0431f38b2da" class="toytree-Annotation-Legend" transform="translate(572.1709116920206,102.96249077892143)"><g transform="translate(5.0,7.199999999999999)" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,7.199999999999999)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">absent</text></g><g transform="translate(5.0,29.599999999999998)" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,29.599999999999998)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">present</text></g><g transform="translate(28.76,-15.2)"><text x="-23.34" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Defence</text></g></g><g id="t904af82bf0dd411d8604a34e7a07e24c" class="toytree-Annotation-Legend" transform="translate(572.1709116920206,202.96249077892145)"><g transform="translate(5.0,7.199999999999999)" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,7.199999999999999)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">closed</text></g><g transform="translate(5.0,29.599999999999998)" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,29.599999999999998)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">open</text></g><g transform="translate(26.09,-15.2)"><text x="-20.334" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Habitat</text></g></g></g><g transform="translate(340.0,42.0)"><text x="-132.251" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Independent evolution on the same tree</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t1dd69121969b4f64913d478d21f0c34a";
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
        })(modules["toyplot.coordinates.Axis"],"tbbc33cb4a8924c768ecdacd725af4347",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.013684654814816, "min": -1.1084570400000002}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 300.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


Some combinations may still be common, and parts of the tree may show matching colors. Independence describes the generating rates, not a requirement that each finite sample have zero association. Comparing the two candidate models uses the tree and the observed patterns together; visual association alone does not identify which rates generated them.

## Smaller example: an associated root under independent rates

An independent rate matrix describes two independent transition processes **conditional on their starting states**. To generate independent complete character histories, their root prior must factor into a product as well. The uniform prior does factor: it is the product of two binary uniform distributions.

Suppose instead that the root is almost always absent/open or present/closed. The vector `[0.45, 0.05, 0.05, 0.45]` expresses this association while keeping each component's marginal root probability at 0.5. We can follow how that initial association changes along a lineage without modifying the independent rates.


```python
# The evolutionary rates stay independent; only the joint root prior changes.
associated_prior = np.array([0.45, 0.05, 0.05, 0.45])
independent_markov = toytree.pcm.get_markov_model(
    nstates=4,
    model="ARD",
    relative_rates=independent_params,
    root_prior=associated_prior,
)

# Propagate each prior for one Myr to compare expected joint probabilities.
one_myr = independent_markov.get_transition_probability_matrix(1.0)
root_comparison = pd.DataFrame(
    {
        "Associated root": associated_prior,
        "After 1 Myr": associated_prior @ one_myr,
        "Uniform root after 1 Myr": root_prior @ one_myr,
    },
    index=joint_labels,
)
root_comparison.round(3)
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
      <th>Associated root</th>
      <th>After 1 Myr</th>
      <th>Uniform root after 1 Myr</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>absent/open</th>
      <td>0.45</td>
      <td>0.215</td>
      <td>0.193</td>
    </tr>
    <tr>
      <th>absent/closed</th>
      <td>0.05</td>
      <td>0.227</td>
      <td>0.249</td>
    </tr>
    <tr>
      <th>present/open</th>
      <td>0.05</td>
      <td>0.222</td>
      <td>0.244</td>
    </tr>
    <tr>
      <th>present/closed</th>
      <td>0.45</td>
      <td>0.337</td>
      <td>0.314</td>
    </tr>
  </tbody>
</table>
</div>



These are probabilities across repeated realizations, not counts of species in one tree. At positive times, descendants can still retain some association inherited from the root even though their evolutionary rates are independent. Pass `root_prior=associated_prior` to the simulator to generate that experiment.

Exact zero rates provide another useful extension. For example, setting `[2, 0]` and `[3, 1]` to zero prevents defence loss in either habitat. A dependent model can retain different gain rates in the two habitats. Such an irreversible model still permits repeated gains in separate lineages; it does not impose the stricter Dollo condition of a single origin across the whole tree.

## Applications

- [Fit correlated evolution and reconstruct joint ancestral states](pcm-fit-discrete-correlated.md) to compare independent and dependent rates, interpret partial observations, and examine uncertainty in both characters together.
- [Simulate hidden-state characters](pcm-simulate-discrete-hidden.md) when rate differences are attributed to an unobserved regime rather than a second observed character.
- [Simulate an ordinary discrete CTMC](pcm-simulate-discrete.md) for a single observed character, or [threshold characters](pcm-simulate-discrete-threshold.md) when ordered categories arise by cutting a continuous liability.

For inference experiments, retain the complete simulation as truth and provide only tip observations to the analysis. Use separate realizations and independent seeds to study how often a method detects the dependence specified by the generating rates.

## Validation

The complete paired-character simulation path is tested against an independent four-state CTMC calculation. The reference constructs the generator directly from conditional character-flip rates, evaluates transition probabilities with a Poisson series, and enumerates every combination of states across small trees. It does not call the simulator's or fitter's probability routines.

A [recorded analytic study](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_simulation/results-correlated-analytic.json) checks **120,000 complete simulations** across six scenarios. These include independent and dependent rates, product and associated root priors, asymmetric non-ultrametric trees, polytomies, zero and extremely short branches, saturated long branches, irreversible evolution, and all-zero rates.

All **6,608 probability comparisons** passed their simultaneous sampling bounds. The checks cover full-tree joint probabilities, each node's compound state, pairs of nodes, and both decoded character columns. This verifies that shared ancestry, state ordering, and the relationship between the two characters survive the entire public simulation interface. Exact binomial bounds account for the number of comparisons, and an explicit numerical-error envelope covers the independently truncated probability series. Negative controls demonstrate that the checks detect wrong rates, incorrect decoding, and broken ancestral dependence.

The [independent probability reference](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_simulation/run_correlated_analytic.py) is additionally checked against the closed-form product of two binary CTMCs, its infinitesimal rate matrix, and the rule for combining successive branch durations. [Regression tests](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/tests/pcm/test_sim_correlated_analytic.py) verify root-prior association, stationary root probabilities, output storage, labels, and consistent simulation after branch-unit conversion. The [correlated analysis page](pcm-fit-discrete-correlated.md) describes the separate validation of model fitting and ancestral reconstruction.

## References

- Pagel, M. (1994). [Detecting correlated evolution on phylogenies: a general method for the comparative analysis of discrete characters](https://doi.org/10.1098/rspb.1994.0006). *Proceedings of the Royal Society B*, 255, 37–45. Origin of the independent and dependent models for paired discrete characters.
- Felsenstein, J. (1981). [Evolutionary trees from DNA sequences: a maximum likelihood approach](https://doi.org/10.1007/BF01734359). *Journal of Molecular Evolution*, 17, 368–376. Phylogenetic CTMC likelihoods and summation over unobserved ancestral states.
