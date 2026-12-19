<div class="nb-md-page-hook" aria-hidden="true"></div>

# Simulate correlated binary characters

`simulate_discrete_correlated_trait` generates two binary characters whose evolutionary rates may depend on one another. Use it to explore questions such as whether a defence is gained more often in one habitat, or whether a change in reproductive strategy accompanies a change in life history. Both characters are observed variables in this model.

The simulator implements the independent and dependent processes introduced by [Pagel (1994)](#references). We first explain how two binary characters form a four-state process, then simulate dependent evolution and compare it with an independent example. See the [trait simulation overview](pcm-simulate-traits.md) for other generators, or [hidden-state simulation](pcm-simulate-discrete-hidden.md) when the second component represents an unobserved rate regime.


```python
import numpy as np
import pandas as pd
import toyplot
import toytree

```


```python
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

root_prior = np.full(4, 0.25)

```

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

Draw the two observed characters in separate tip-tile columns. Green means absent in the inner defence column and open in the outer habitat column; orange means present and closed. Matching colors therefore mark the persistent combinations in this particular example. Two legends keep the biological meanings explicit.

The drawing also shows why association among many tips may reflect shared ancestry. A block of relatives can inherit the same combination rather than independently acquiring it.


```python
# Explicit palettes preserve the biological color meanings across drawings.
# Palettes follow each feature's declared state order.
defence_palette = toyplot.color.Palette(["#66c2a5", "#fc8d62"])
habitat_palette = toyplot.color.Palette(["#66c2a5", "#fc8d62"])

canvas, axes, mark = tree.draw(
    width=700, height=720,
    layout="r",
    scale_bar=True,
    tip_labels_style={"font-size": 10},
    label="Dependent evolution of two observed characters",
)

mark_defence = tree.annotate.add_tip_tiles(
    axes, color=("defence", defence_palette), offset=40, depth=18,
)
mark_habitat = tree.annotate.add_tip_tiles(
    axes, color=("habitat", habitat_palette), offset=63, depth=18,
)

legend_defence = tree.annotate.add_legend_from_annotation_marker(
    axes, mark_defence, side="height", label="Defence",
)
legend_habitat = tree.annotate.add_legend_from_annotation_marker(
    axes, mark_habitat, side="height-", gap=45, label="Habitat",
)
```


<div class="toyplot" id="tb5cb9c7a8ed04bf09380403ff6c21dcd" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="700.0px" height="720.0px" viewBox="0 0 700.0 720.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t06e0c23c3c9e41a6aeb2792de9717465"><g class="toyplot-coordinates-Cartesian" id="tcf0e4a5e89c945c8b74af46fcd72d561"><clipPath id="td474d07fae5b4e108a395c8a9257f5c3"><rect x="50.0" y="-39.00512807090445" width="600.0" height="620.0"></rect></clipPath><g clip-path="url(#td474d07fae5b4e108a395c8a9257f5c3)"></g><g class="toyplot-coordinates-Axis" id="t01911d532d974d0cbcc5ff11edd23373" transform="translate(50.0,580.9948719290956)"><line x1="0.9999588382008875" y1="0" x2="519.0033341057313" y2="0" style=""></line><g><line x1="0.9999588382009643" y1="0" x2="0.9999588382009643" y2="-5.0" style=""></line><line x1="87.33385471612269" y1="0" x2="87.33385471612269" y2="-5.0" style=""></line><line x1="173.66775059404443" y1="0" x2="173.66775059404443" y2="-5.0" style=""></line><line x1="260.0016464719661" y1="0" x2="260.0016464719661" y2="-5.0" style=""></line><line x1="346.3355423498879" y1="0" x2="346.3355423498879" y2="-5.0" style=""></line><line x1="432.6694382278096" y1="0" x2="432.6694382278096" y2="-5.0" style=""></line><line x1="519.0033341057313" y1="0" x2="519.0033341057313" y2="-5.0" style=""></line></g><g><g transform="translate(0.9999588382009643,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(87.33385471612269,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.5</text></g><g transform="translate(173.66775059404443,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(260.0016464719661,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(346.3355423498879,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(432.6694382278096,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(519.0033341057313,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t47eb05dce03f4916afa59a18bd4e5dbb"><clipPath id="t41864ba0e9134e8599b97419db918b9e"><rect x="35.0" y="35.0" width="630.0" height="650.0"></rect></clipPath><g clip-path="url(#t41864ba0e9134e8599b97419db918b9e)"><g class="toytree-Annotation-TipTiles" id="ta29e1295698441e382b93b36663e340c" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 609.00333 553.67227 L 627.00333 553.67227 L 627.00333 566.31747 L 609.00333 566.31747 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 609.00333 541.02708 L 627.00333 541.02708 L 627.00333 553.67227 L 609.00333 553.67227 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 609.00333 528.38188 L 627.00333 528.38188 L 627.00333 541.02708 L 609.00333 541.02708 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 609.00333 515.73668 L 627.00333 515.73668 L 627.00333 528.38188 L 609.00333 528.38188 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 609.00333 503.09149 L 627.00333 503.09149 L 627.00333 515.73668 L 609.00333 515.73668 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 609.00333 490.44629 L 627.00333 490.44629 L 627.00333 503.09149 L 609.00333 503.09149 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 609.00333 477.80109 L 627.00333 477.80109 L 627.00333 490.44629 L 609.00333 490.44629 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 609.00333 465.1559 L 627.00333 465.1559 L 627.00333 477.80109 L 609.00333 477.80109 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 609.00333 452.5107 L 627.00333 452.5107 L 627.00333 465.1559 L 609.00333 465.1559 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 609.00333 439.8655 L 627.00333 439.8655 L 627.00333 452.5107 L 609.00333 452.5107 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 609.00333 427.2203 L 627.00333 427.2203 L 627.00333 439.8655 L 609.00333 439.8655 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 609.00333 414.57511 L 627.00333 414.57511 L 627.00333 427.2203 L 609.00333 427.2203 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 609.00333 401.92991 L 627.00333 401.92991 L 627.00333 414.57511 L 609.00333 414.57511 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 609.00333 389.28471 L 627.00333 389.28471 L 627.00333 401.92991 L 609.00333 401.92991 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 609.00333 376.63952 L 627.00333 376.63952 L 627.00333 389.28471 L 609.00333 389.28471 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 609.00333 363.99432 L 627.00333 363.99432 L 627.00333 376.63952 L 609.00333 376.63952 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 609.00333 351.34912 L 627.00333 351.34912 L 627.00333 363.99432 L 609.00333 363.99432 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 609.00333 338.70393 L 627.00333 338.70393 L 627.00333 351.34912 L 609.00333 351.34912 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 609.00333 326.05873 L 627.00333 326.05873 L 627.00333 338.70393 L 609.00333 338.70393 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 609.00333 313.41353 L 627.00333 313.41353 L 627.00333 326.05873 L 609.00333 326.05873 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 609.00333 300.76834 L 627.00333 300.76834 L 627.00333 313.41353 L 609.00333 313.41353 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 609.00333 288.12314 L 627.00333 288.12314 L 627.00333 300.76834 L 609.00333 300.76834 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 609.00333 275.47794 L 627.00333 275.47794 L 627.00333 288.12314 L 609.00333 288.12314 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 609.00333 262.83275 L 627.00333 262.83275 L 627.00333 275.47794 L 609.00333 275.47794 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 609.00333 250.18755 L 627.00333 250.18755 L 627.00333 262.83275 L 609.00333 262.83275 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 609.00333 237.54235 L 627.00333 237.54235 L 627.00333 250.18755 L 609.00333 250.18755 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 609.00333 224.89715 L 627.00333 224.89715 L 627.00333 237.54235 L 609.00333 237.54235 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 609.00333 212.25196 L 627.00333 212.25196 L 627.00333 224.89715 L 609.00333 224.89715 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 609.00333 199.60676 L 627.00333 199.60676 L 627.00333 212.25196 L 609.00333 212.25196 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 609.00333 186.96156 L 627.00333 186.96156 L 627.00333 199.60676 L 609.00333 199.60676 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 609.00333 174.31637 L 627.00333 174.31637 L 627.00333 186.96156 L 609.00333 186.96156 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 609.00333 161.67117 L 627.00333 161.67117 L 627.00333 174.31637 L 609.00333 174.31637 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-32" d="M 609.00333 149.02597 L 627.00333 149.02597 L 627.00333 161.67117 L 609.00333 161.67117 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-33" d="M 609.00333 136.38078 L 627.00333 136.38078 L 627.00333 149.02597 L 609.00333 149.02597 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-34" d="M 609.00333 123.73558 L 627.00333 123.73558 L 627.00333 136.38078 L 609.00333 136.38078 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-Annotation-TipTiles" id="te265a1196588444085829bf83984cddb" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 632.00333 553.67227 L 650.00333 553.67227 L 650.00333 566.31747 L 632.00333 566.31747 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 632.00333 541.02708 L 650.00333 541.02708 L 650.00333 553.67227 L 632.00333 553.67227 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 632.00333 528.38188 L 650.00333 528.38188 L 650.00333 541.02708 L 632.00333 541.02708 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 632.00333 515.73668 L 650.00333 515.73668 L 650.00333 528.38188 L 632.00333 528.38188 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 632.00333 503.09149 L 650.00333 503.09149 L 650.00333 515.73668 L 632.00333 515.73668 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 632.00333 490.44629 L 650.00333 490.44629 L 650.00333 503.09149 L 632.00333 503.09149 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 632.00333 477.80109 L 650.00333 477.80109 L 650.00333 490.44629 L 632.00333 490.44629 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 632.00333 465.1559 L 650.00333 465.1559 L 650.00333 477.80109 L 632.00333 477.80109 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 632.00333 452.5107 L 650.00333 452.5107 L 650.00333 465.1559 L 632.00333 465.1559 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 632.00333 439.8655 L 650.00333 439.8655 L 650.00333 452.5107 L 632.00333 452.5107 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 632.00333 427.2203 L 650.00333 427.2203 L 650.00333 439.8655 L 632.00333 439.8655 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 632.00333 414.57511 L 650.00333 414.57511 L 650.00333 427.2203 L 632.00333 427.2203 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 632.00333 401.92991 L 650.00333 401.92991 L 650.00333 414.57511 L 632.00333 414.57511 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 632.00333 389.28471 L 650.00333 389.28471 L 650.00333 401.92991 L 632.00333 401.92991 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 632.00333 376.63952 L 650.00333 376.63952 L 650.00333 389.28471 L 632.00333 389.28471 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 632.00333 363.99432 L 650.00333 363.99432 L 650.00333 376.63952 L 632.00333 376.63952 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 632.00333 351.34912 L 650.00333 351.34912 L 650.00333 363.99432 L 632.00333 363.99432 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 632.00333 338.70393 L 650.00333 338.70393 L 650.00333 351.34912 L 632.00333 351.34912 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 632.00333 326.05873 L 650.00333 326.05873 L 650.00333 338.70393 L 632.00333 338.70393 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 632.00333 313.41353 L 650.00333 313.41353 L 650.00333 326.05873 L 632.00333 326.05873 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 632.00333 300.76834 L 650.00333 300.76834 L 650.00333 313.41353 L 632.00333 313.41353 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 632.00333 288.12314 L 650.00333 288.12314 L 650.00333 300.76834 L 632.00333 300.76834 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 632.00333 275.47794 L 650.00333 275.47794 L 650.00333 288.12314 L 632.00333 288.12314 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 632.00333 262.83275 L 650.00333 262.83275 L 650.00333 275.47794 L 632.00333 275.47794 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 632.00333 250.18755 L 650.00333 250.18755 L 650.00333 262.83275 L 632.00333 262.83275 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 632.00333 237.54235 L 650.00333 237.54235 L 650.00333 250.18755 L 632.00333 250.18755 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 632.00333 224.89715 L 650.00333 224.89715 L 650.00333 237.54235 L 632.00333 237.54235 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 632.00333 212.25196 L 650.00333 212.25196 L 650.00333 224.89715 L 632.00333 224.89715 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 632.00333 199.60676 L 650.00333 199.60676 L 650.00333 212.25196 L 632.00333 212.25196 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 632.00333 186.96156 L 650.00333 186.96156 L 650.00333 199.60676 L 632.00333 199.60676 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 632.00333 174.31637 L 650.00333 174.31637 L 650.00333 186.96156 L 632.00333 186.96156 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 632.00333 161.67117 L 650.00333 161.67117 L 650.00333 174.31637 L 632.00333 174.31637 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-32" d="M 632.00333 149.02597 L 650.00333 149.02597 L 650.00333 161.67117 L 632.00333 161.67117 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-33" d="M 632.00333 136.38078 L 650.00333 136.38078 L 650.00333 149.02597 L 632.00333 149.02597 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-34" d="M 632.00333 123.73558 L 650.00333 123.73558 L 650.00333 136.38078 L 632.00333 136.38078 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="t8cf6df18dcf14183ac80a5cb5c11885b"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 484.1 550.5 L 484.1 560.0 L 569.0 560.0" id="36,0" style=""></path><path d="M 522.0 541.0 L 522.0 547.3 L 569.0 547.3" id="35,1" style=""></path><path d="M 522.0 541.0 L 522.0 534.7 L 569.0 534.7" id="35,2" style=""></path><path d="M 494.9 515.7 L 494.9 522.1 L 569.0 522.1" id="37,3" style=""></path><path d="M 494.9 515.7 L 494.9 509.4 L 569.0 509.4" id="37,4" style=""></path><path d="M 335.2 514.9 L 335.2 496.8 L 569.0 496.8" id="39,5" style=""></path><path d="M 501.6 477.8 L 501.6 484.1 L 569.0 484.1" id="40,6" style=""></path><path d="M 501.6 477.8 L 501.6 471.5 L 569.0 471.5" id="40,7" style=""></path><path d="M 388.2 468.3 L 388.2 458.8 L 569.0 458.8" id="41,8" style=""></path><path d="M 491.5 439.9 L 491.5 446.2 L 569.0 446.2" id="42,9" style=""></path><path d="M 491.5 439.9 L 491.5 433.5 L 569.0 433.5" id="42,10" style=""></path><path d="M 282.2 430.4 L 282.2 420.9 L 569.0 420.9" id="43,11" style=""></path><path d="M 404.2 401.9 L 404.2 408.3 L 569.0 408.3" id="45,12" style=""></path><path d="M 404.2 401.9 L 404.2 395.6 L 569.0 395.6" id="45,13" style=""></path><path d="M 426.8 373.5 L 426.8 383.0 L 569.0 383.0" id="47,14" style=""></path><path d="M 535.0 364.0 L 535.0 370.3 L 569.0 370.3" id="46,15" style=""></path><path d="M 535.0 364.0 L 535.0 357.7 L 569.0 357.7" id="46,16" style=""></path><path d="M 244.1 359.3 L 244.1 345.0 L 569.0 345.0" id="48,17" style=""></path><path d="M 490.5 326.1 L 490.5 332.4 L 569.0 332.4" id="50,18" style=""></path><path d="M 490.5 326.1 L 490.5 319.7 L 569.0 319.7" id="50,19" style=""></path><path d="M 486.4 316.6 L 486.4 307.1 L 569.0 307.1" id="51,20" style=""></path><path d="M 367.2 272.3 L 367.2 294.4 L 569.0 294.4" id="57,21" style=""></path><path d="M 557.3 275.5 L 557.3 281.8 L 569.0 281.8" id="52,22" style=""></path><path d="M 557.3 275.5 L 557.3 269.2 L 569.0 269.2" id="52,23" style=""></path><path d="M 528.9 266.0 L 528.9 256.5 L 569.0 256.5" id="53,24" style=""></path><path d="M 527.1 234.4 L 527.1 243.9 L 569.0 243.9" id="55,25" style=""></path><path d="M 540.2 224.9 L 540.2 231.2 L 569.0 231.2" id="54,26" style=""></path><path d="M 540.2 224.9 L 540.2 218.6 L 569.0 218.6" id="54,27" style=""></path><path d="M 345.9 199.6 L 345.9 205.9 L 569.0 205.9" id="58,28" style=""></path><path d="M 345.9 199.6 L 345.9 193.3 L 569.0 193.3" id="58,29" style=""></path><path d="M 399.2 174.3 L 399.2 180.6 L 569.0 180.6" id="59,30" style=""></path><path d="M 399.2 174.3 L 399.2 168.0 L 569.0 168.0" id="59,31" style=""></path><path d="M 484.5 149.0 L 484.5 155.3 L 569.0 155.3" id="63,32" style=""></path><path d="M 484.5 149.0 L 484.5 142.7 L 569.0 142.7" id="63,33" style=""></path><path d="M 51.0 286.9 L 51.0 130.1 L 569.0 130.1" id="68,34" style=""></path><path d="M 484.1 550.5 L 484.1 541.0 L 522.0 541.0" id="36,35" style=""></path><path d="M 462.8 533.1 L 462.8 550.5 L 484.1 550.5" id="38,36" style=""></path><path d="M 462.8 533.1 L 462.8 515.7 L 494.9 515.7" id="38,37" style=""></path><path d="M 335.2 514.9 L 335.2 533.1 L 462.8 533.1" id="39,38" style=""></path><path d="M 82.1 443.8 L 82.1 514.9 L 335.2 514.9" id="67,39" style=""></path><path d="M 388.2 468.3 L 388.2 477.8 L 501.6 477.8" id="41,40" style=""></path><path d="M 225.7 449.3 L 225.7 468.3 L 388.2 468.3" id="44,41" style=""></path><path d="M 282.2 430.4 L 282.2 439.9 L 491.5 439.9" id="43,42" style=""></path><path d="M 225.7 449.3 L 225.7 430.4 L 282.2 430.4" id="44,43" style=""></path><path d="M 145.3 372.6 L 145.3 449.3 L 225.7 449.3" id="66,44" style=""></path><path d="M 206.9 380.6 L 206.9 401.9 L 404.2 401.9" id="49,45" style=""></path><path d="M 426.8 373.5 L 426.8 364.0 L 535.0 364.0" id="47,46" style=""></path><path d="M 244.1 359.3 L 244.1 373.5 L 426.8 373.5" id="48,47" style=""></path><path d="M 206.9 380.6 L 206.9 359.3 L 244.1 359.3" id="49,48" style=""></path><path d="M 152.1 295.8 L 152.1 380.6 L 206.9 380.6" id="65,49" style=""></path><path d="M 486.4 316.6 L 486.4 326.1 L 490.5 326.1" id="51,50" style=""></path><path d="M 234.7 273.1 L 234.7 316.6 L 486.4 316.6" id="62,51" style=""></path><path d="M 528.9 266.0 L 528.9 275.5 L 557.3 275.5" id="53,52" style=""></path><path d="M 439.3 250.2 L 439.3 266.0 L 528.9 266.0" id="56,53" style=""></path><path d="M 527.1 234.4 L 527.1 224.9 L 540.2 224.9" id="55,54" style=""></path><path d="M 439.3 250.2 L 439.3 234.4 L 527.1 234.4" id="56,55" style=""></path><path d="M 367.2 272.3 L 367.2 250.2 L 439.3 250.2" id="57,56" style=""></path><path d="M 338.8 229.6 L 338.8 272.3 L 367.2 272.3" id="61,57" style=""></path><path d="M 342.6 187.0 L 342.6 199.6 L 345.9 199.6" id="60,58" style=""></path><path d="M 342.6 187.0 L 342.6 174.3 L 399.2 174.3" id="60,59" style=""></path><path d="M 338.8 229.6 L 338.8 187.0 L 342.6 187.0" id="61,60" style=""></path><path d="M 234.7 273.1 L 234.7 229.6 L 338.8 229.6" id="62,61" style=""></path><path d="M 234.1 211.1 L 234.1 273.1 L 234.7 273.1" id="64,62" style=""></path><path d="M 234.1 211.1 L 234.1 149.0 L 484.5 149.0" id="64,63" style=""></path><path d="M 152.1 295.8 L 152.1 211.1 L 234.1 211.1" id="65,64" style=""></path><path d="M 145.3 372.6 L 145.3 295.8 L 152.1 295.8" id="66,65" style=""></path><path d="M 82.1 443.8 L 82.1 372.6 L 145.3 372.6" id="67,66" style=""></path><path d="M 51.0 286.9 L 51.0 443.8 L 82.1 443.8" id="68,67" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(569.003,559.995)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(569.003,547.35)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(569.003,534.704)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(569.003,522.059)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(569.003,509.414)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(569.003,496.769)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(569.003,484.124)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(569.003,471.478)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(569.003,458.833)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(569.003,446.188)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(569.003,433.543)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(569.003,420.898)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r34</text></g><g class="toytree-TipLabel" transform="translate(569.003,408.253)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(569.003,395.607)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r33</text></g><g class="toytree-TipLabel" transform="translate(569.003,382.962)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r32</text></g><g class="toytree-TipLabel" transform="translate(569.003,370.317)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(569.003,357.672)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(569.003,345.027)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(569.003,332.381)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(569.003,319.736)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r30</text></g><g class="toytree-TipLabel" transform="translate(569.003,307.091)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(569.003,294.446)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(569.003,281.801)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r28</text></g><g class="toytree-TipLabel" transform="translate(569.003,269.155)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(569.003,256.51)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(569.003,243.865)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(569.003,231.22)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(569.003,218.575)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r29</text></g><g class="toytree-TipLabel" transform="translate(569.003,205.929)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(569.003,193.284)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(569.003,180.639)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(569.003,167.994)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r31</text></g><g class="toytree-TipLabel" transform="translate(569.003,155.349)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(569.003,142.703)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(569.003,130.058)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g></g></g><g id="ta6ae3495b0654306ab62dab55664a2af" class="toytree-Annotation-Legend" transform="translate(281.24164647196613,72.25817850532242)"><g transform="translate(5.0,7.199999999999999)" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,7.199999999999999)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">absent</text></g><g transform="translate(5.0,29.599999999999998)" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,29.599999999999998)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">present</text></g><g transform="translate(28.76,-15.2)"><text x="-23.34" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Defence</text></g></g><g id="t392fcaf9176c45e78ef4356a2f441ff0" class="toytree-Annotation-Legend" transform="translate(283.91164647196615,633.3948719290955)"><g transform="translate(5.0,7.199999999999999)" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,7.199999999999999)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">closed</text></g><g transform="translate(5.0,29.599999999999998)" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,29.599999999999998)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">open</text></g><g transform="translate(26.09,-15.2)"><text x="-20.334" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Habitat</text></g></g></g><g transform="translate(350.0,42.0)"><text x="-162.204" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Dependent evolution of two observed characters</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t06e0c23c3c9e41a6aeb2792de9717465";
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
        })(modules["toyplot.coordinates.Axis"],"t01911d532d974d0cbcc5ff11edd23373",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.46908960304999986, "min": -3.0057912296672846}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 600.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


This is a useful simulated dataset for asking whether an analysis can detect evolutionary dependence. Select `truth.iloc[:tree.ntips]` to pass only the observed tips to `fit_discrete_correlated_ctmc`. The [correlated fitting and reconstruction page](pcm-fit-discrete-correlated.md) compares independent and dependent fits, interprets estimated rates, and reconstructs joint ancestral states.

Keep `truth` as the reference for that experiment. Passing its internal rows to the fitter would turn unknown ancestors into observed evidence and make the problem much easier than the usual empirical analysis.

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

## Test for evolutionary dependence in the tip observations

Fit independent and dependent rates to the two observed columns. Both models receive the same tips, character order, and uniform root prior. Their difference is whether rates may depend on the other character's state. The dependent model can improve likelihood by fitting more rates, so compare penalized support as well as convergence.


```python
# Internal rows are retained in truth, but excluded from fitting.
observed = truth.iloc[:tree.ntips]
fits = [
    tree.pcm.fit_discrete_correlated_ctmc(
        observed, model=model, state_labels=state_labels,
        root_prior=[0.25, 0.25, 0.25, 0.25], nstarts=5, seed=703,
    )
    for model in ["independent", "dependent"]
]
comparison = toytree.pcm.aic_table(fits, nobs=tree.ntips)
comparison[["model", "k", "dAIC", "weight_AIC", "converged"]]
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
      <th>k</th>
      <th>dAIC</th>
      <th>weight_AIC</th>
      <th>converged</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>dependent</td>
      <td>8</td>
      <td>0.00000</td>
      <td>0.999646</td>
      <td>True</td>
    </tr>
    <tr>
      <th>1</th>
      <td>independent</td>
      <td>4</td>
      <td>15.89194</td>
      <td>0.000354</td>
      <td>True</td>
    </tr>
  </tbody>
</table>
</div>



Both fits converge, and the dependent model has substantially better AIC support in this realization (ΔAIC about 15.9 for the independent model). The observed tips retain evidence of the generating rate dependence. That result does not establish that habitat causes defence to evolve.

The [correlated-character analysis](pcm-fit-discrete-correlated.md) explains diagnostics and ancestral reconstruction. Repeat both generating scenarios to measure detection and false-positive rates; this one successful example cannot supply those frequencies.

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
    width=700, height=720,
    layout="r",
    scale_bar=True,
    tip_labels_style={"font-size": 10},
    label="Independent evolution on the same tree",
)

mark_defence = tree.annotate.add_tip_tiles(
    axes, color=("independent_defence", defence_palette), offset=40, depth=18,
)
mark_habitat = tree.annotate.add_tip_tiles(
    axes, color=("independent_habitat", habitat_palette), offset=63, depth=18,
)

legend_defence = tree.annotate.add_legend_from_annotation_marker(
    axes, mark_defence, side="height", label="Defence",
)
legend_habitat = tree.annotate.add_legend_from_annotation_marker(
    axes, mark_habitat, side="height-", gap=45, label="Habitat",
)
```


<div class="toyplot" id="td6f05f6f40a64a0f9cb193109635de20" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="700.0px" height="720.0px" viewBox="0 0 700.0 720.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tbedbe63cce914d109461647e454ec515"><g class="toyplot-coordinates-Cartesian" id="t4cfb216b14454926b5c9a3d09431e93d"><clipPath id="tae8a8568908a4a1a8e4ea5c857a6f886"><rect x="50.0" y="-39.00512807090445" width="600.0" height="620.0"></rect></clipPath><g clip-path="url(#tae8a8568908a4a1a8e4ea5c857a6f886)"></g><g class="toyplot-coordinates-Axis" id="tea338db537654b84a9bcb082f3b6800e" transform="translate(50.0,580.9948719290956)"><line x1="0.9999588382008875" y1="0" x2="519.0033341057313" y2="0" style=""></line><g><line x1="0.9999588382009643" y1="0" x2="0.9999588382009643" y2="-5.0" style=""></line><line x1="87.33385471612269" y1="0" x2="87.33385471612269" y2="-5.0" style=""></line><line x1="173.66775059404443" y1="0" x2="173.66775059404443" y2="-5.0" style=""></line><line x1="260.0016464719661" y1="0" x2="260.0016464719661" y2="-5.0" style=""></line><line x1="346.3355423498879" y1="0" x2="346.3355423498879" y2="-5.0" style=""></line><line x1="432.6694382278096" y1="0" x2="432.6694382278096" y2="-5.0" style=""></line><line x1="519.0033341057313" y1="0" x2="519.0033341057313" y2="-5.0" style=""></line></g><g><g transform="translate(0.9999588382009643,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(87.33385471612269,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.5</text></g><g transform="translate(173.66775059404443,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(260.0016464719661,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(346.3355423498879,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(432.6694382278096,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(519.0033341057313,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t1500529cbf204c96a90d6f33db4bf571"><clipPath id="t221c03fda73a421cb2d0f2c27c0bd038"><rect x="35.0" y="35.0" width="630.0" height="650.0"></rect></clipPath><g clip-path="url(#t221c03fda73a421cb2d0f2c27c0bd038)"><g class="toytree-Annotation-TipTiles" id="t7e4a3d2aa6664c1185e0743c2734df2e" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 609.00333 553.67227 L 627.00333 553.67227 L 627.00333 566.31747 L 609.00333 566.31747 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 609.00333 541.02708 L 627.00333 541.02708 L 627.00333 553.67227 L 609.00333 553.67227 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 609.00333 528.38188 L 627.00333 528.38188 L 627.00333 541.02708 L 609.00333 541.02708 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 609.00333 515.73668 L 627.00333 515.73668 L 627.00333 528.38188 L 609.00333 528.38188 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 609.00333 503.09149 L 627.00333 503.09149 L 627.00333 515.73668 L 609.00333 515.73668 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 609.00333 490.44629 L 627.00333 490.44629 L 627.00333 503.09149 L 609.00333 503.09149 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 609.00333 477.80109 L 627.00333 477.80109 L 627.00333 490.44629 L 609.00333 490.44629 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 609.00333 465.1559 L 627.00333 465.1559 L 627.00333 477.80109 L 609.00333 477.80109 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 609.00333 452.5107 L 627.00333 452.5107 L 627.00333 465.1559 L 609.00333 465.1559 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 609.00333 439.8655 L 627.00333 439.8655 L 627.00333 452.5107 L 609.00333 452.5107 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 609.00333 427.2203 L 627.00333 427.2203 L 627.00333 439.8655 L 609.00333 439.8655 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 609.00333 414.57511 L 627.00333 414.57511 L 627.00333 427.2203 L 609.00333 427.2203 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 609.00333 401.92991 L 627.00333 401.92991 L 627.00333 414.57511 L 609.00333 414.57511 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 609.00333 389.28471 L 627.00333 389.28471 L 627.00333 401.92991 L 609.00333 401.92991 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 609.00333 376.63952 L 627.00333 376.63952 L 627.00333 389.28471 L 609.00333 389.28471 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 609.00333 363.99432 L 627.00333 363.99432 L 627.00333 376.63952 L 609.00333 376.63952 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 609.00333 351.34912 L 627.00333 351.34912 L 627.00333 363.99432 L 609.00333 363.99432 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 609.00333 338.70393 L 627.00333 338.70393 L 627.00333 351.34912 L 609.00333 351.34912 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 609.00333 326.05873 L 627.00333 326.05873 L 627.00333 338.70393 L 609.00333 338.70393 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 609.00333 313.41353 L 627.00333 313.41353 L 627.00333 326.05873 L 609.00333 326.05873 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 609.00333 300.76834 L 627.00333 300.76834 L 627.00333 313.41353 L 609.00333 313.41353 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 609.00333 288.12314 L 627.00333 288.12314 L 627.00333 300.76834 L 609.00333 300.76834 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 609.00333 275.47794 L 627.00333 275.47794 L 627.00333 288.12314 L 609.00333 288.12314 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 609.00333 262.83275 L 627.00333 262.83275 L 627.00333 275.47794 L 609.00333 275.47794 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 609.00333 250.18755 L 627.00333 250.18755 L 627.00333 262.83275 L 609.00333 262.83275 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 609.00333 237.54235 L 627.00333 237.54235 L 627.00333 250.18755 L 609.00333 250.18755 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 609.00333 224.89715 L 627.00333 224.89715 L 627.00333 237.54235 L 609.00333 237.54235 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 609.00333 212.25196 L 627.00333 212.25196 L 627.00333 224.89715 L 609.00333 224.89715 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 609.00333 199.60676 L 627.00333 199.60676 L 627.00333 212.25196 L 609.00333 212.25196 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 609.00333 186.96156 L 627.00333 186.96156 L 627.00333 199.60676 L 609.00333 199.60676 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 609.00333 174.31637 L 627.00333 174.31637 L 627.00333 186.96156 L 609.00333 186.96156 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 609.00333 161.67117 L 627.00333 161.67117 L 627.00333 174.31637 L 609.00333 174.31637 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-32" d="M 609.00333 149.02597 L 627.00333 149.02597 L 627.00333 161.67117 L 609.00333 161.67117 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-33" d="M 609.00333 136.38078 L 627.00333 136.38078 L 627.00333 149.02597 L 609.00333 149.02597 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-34" d="M 609.00333 123.73558 L 627.00333 123.73558 L 627.00333 136.38078 L 609.00333 136.38078 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-Annotation-TipTiles" id="tc57a05b28d59462ea5624fd8f626f1dd" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 632.00333 553.67227 L 650.00333 553.67227 L 650.00333 566.31747 L 632.00333 566.31747 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 632.00333 541.02708 L 650.00333 541.02708 L 650.00333 553.67227 L 632.00333 553.67227 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 632.00333 528.38188 L 650.00333 528.38188 L 650.00333 541.02708 L 632.00333 541.02708 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 632.00333 515.73668 L 650.00333 515.73668 L 650.00333 528.38188 L 632.00333 528.38188 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 632.00333 503.09149 L 650.00333 503.09149 L 650.00333 515.73668 L 632.00333 515.73668 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 632.00333 490.44629 L 650.00333 490.44629 L 650.00333 503.09149 L 632.00333 503.09149 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 632.00333 477.80109 L 650.00333 477.80109 L 650.00333 490.44629 L 632.00333 490.44629 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 632.00333 465.1559 L 650.00333 465.1559 L 650.00333 477.80109 L 632.00333 477.80109 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 632.00333 452.5107 L 650.00333 452.5107 L 650.00333 465.1559 L 632.00333 465.1559 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 632.00333 439.8655 L 650.00333 439.8655 L 650.00333 452.5107 L 632.00333 452.5107 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 632.00333 427.2203 L 650.00333 427.2203 L 650.00333 439.8655 L 632.00333 439.8655 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 632.00333 414.57511 L 650.00333 414.57511 L 650.00333 427.2203 L 632.00333 427.2203 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 632.00333 401.92991 L 650.00333 401.92991 L 650.00333 414.57511 L 632.00333 414.57511 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 632.00333 389.28471 L 650.00333 389.28471 L 650.00333 401.92991 L 632.00333 401.92991 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 632.00333 376.63952 L 650.00333 376.63952 L 650.00333 389.28471 L 632.00333 389.28471 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 632.00333 363.99432 L 650.00333 363.99432 L 650.00333 376.63952 L 632.00333 376.63952 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 632.00333 351.34912 L 650.00333 351.34912 L 650.00333 363.99432 L 632.00333 363.99432 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 632.00333 338.70393 L 650.00333 338.70393 L 650.00333 351.34912 L 632.00333 351.34912 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 632.00333 326.05873 L 650.00333 326.05873 L 650.00333 338.70393 L 632.00333 338.70393 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 632.00333 313.41353 L 650.00333 313.41353 L 650.00333 326.05873 L 632.00333 326.05873 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 632.00333 300.76834 L 650.00333 300.76834 L 650.00333 313.41353 L 632.00333 313.41353 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 632.00333 288.12314 L 650.00333 288.12314 L 650.00333 300.76834 L 632.00333 300.76834 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 632.00333 275.47794 L 650.00333 275.47794 L 650.00333 288.12314 L 632.00333 288.12314 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 632.00333 262.83275 L 650.00333 262.83275 L 650.00333 275.47794 L 632.00333 275.47794 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 632.00333 250.18755 L 650.00333 250.18755 L 650.00333 262.83275 L 632.00333 262.83275 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 632.00333 237.54235 L 650.00333 237.54235 L 650.00333 250.18755 L 632.00333 250.18755 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 632.00333 224.89715 L 650.00333 224.89715 L 650.00333 237.54235 L 632.00333 237.54235 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 632.00333 212.25196 L 650.00333 212.25196 L 650.00333 224.89715 L 632.00333 224.89715 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 632.00333 199.60676 L 650.00333 199.60676 L 650.00333 212.25196 L 632.00333 212.25196 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 632.00333 186.96156 L 650.00333 186.96156 L 650.00333 199.60676 L 632.00333 199.60676 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 632.00333 174.31637 L 650.00333 174.31637 L 650.00333 186.96156 L 632.00333 186.96156 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 632.00333 161.67117 L 650.00333 161.67117 L 650.00333 174.31637 L 632.00333 174.31637 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-32" d="M 632.00333 149.02597 L 650.00333 149.02597 L 650.00333 161.67117 L 632.00333 161.67117 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-33" d="M 632.00333 136.38078 L 650.00333 136.38078 L 650.00333 149.02597 L 632.00333 149.02597 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-34" d="M 632.00333 123.73558 L 650.00333 123.73558 L 650.00333 136.38078 L 632.00333 136.38078 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="t507227a083bd4e4cae6f289fc160d053"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 484.1 550.5 L 484.1 560.0 L 569.0 560.0" id="36,0" style=""></path><path d="M 522.0 541.0 L 522.0 547.3 L 569.0 547.3" id="35,1" style=""></path><path d="M 522.0 541.0 L 522.0 534.7 L 569.0 534.7" id="35,2" style=""></path><path d="M 494.9 515.7 L 494.9 522.1 L 569.0 522.1" id="37,3" style=""></path><path d="M 494.9 515.7 L 494.9 509.4 L 569.0 509.4" id="37,4" style=""></path><path d="M 335.2 514.9 L 335.2 496.8 L 569.0 496.8" id="39,5" style=""></path><path d="M 501.6 477.8 L 501.6 484.1 L 569.0 484.1" id="40,6" style=""></path><path d="M 501.6 477.8 L 501.6 471.5 L 569.0 471.5" id="40,7" style=""></path><path d="M 388.2 468.3 L 388.2 458.8 L 569.0 458.8" id="41,8" style=""></path><path d="M 491.5 439.9 L 491.5 446.2 L 569.0 446.2" id="42,9" style=""></path><path d="M 491.5 439.9 L 491.5 433.5 L 569.0 433.5" id="42,10" style=""></path><path d="M 282.2 430.4 L 282.2 420.9 L 569.0 420.9" id="43,11" style=""></path><path d="M 404.2 401.9 L 404.2 408.3 L 569.0 408.3" id="45,12" style=""></path><path d="M 404.2 401.9 L 404.2 395.6 L 569.0 395.6" id="45,13" style=""></path><path d="M 426.8 373.5 L 426.8 383.0 L 569.0 383.0" id="47,14" style=""></path><path d="M 535.0 364.0 L 535.0 370.3 L 569.0 370.3" id="46,15" style=""></path><path d="M 535.0 364.0 L 535.0 357.7 L 569.0 357.7" id="46,16" style=""></path><path d="M 244.1 359.3 L 244.1 345.0 L 569.0 345.0" id="48,17" style=""></path><path d="M 490.5 326.1 L 490.5 332.4 L 569.0 332.4" id="50,18" style=""></path><path d="M 490.5 326.1 L 490.5 319.7 L 569.0 319.7" id="50,19" style=""></path><path d="M 486.4 316.6 L 486.4 307.1 L 569.0 307.1" id="51,20" style=""></path><path d="M 367.2 272.3 L 367.2 294.4 L 569.0 294.4" id="57,21" style=""></path><path d="M 557.3 275.5 L 557.3 281.8 L 569.0 281.8" id="52,22" style=""></path><path d="M 557.3 275.5 L 557.3 269.2 L 569.0 269.2" id="52,23" style=""></path><path d="M 528.9 266.0 L 528.9 256.5 L 569.0 256.5" id="53,24" style=""></path><path d="M 527.1 234.4 L 527.1 243.9 L 569.0 243.9" id="55,25" style=""></path><path d="M 540.2 224.9 L 540.2 231.2 L 569.0 231.2" id="54,26" style=""></path><path d="M 540.2 224.9 L 540.2 218.6 L 569.0 218.6" id="54,27" style=""></path><path d="M 345.9 199.6 L 345.9 205.9 L 569.0 205.9" id="58,28" style=""></path><path d="M 345.9 199.6 L 345.9 193.3 L 569.0 193.3" id="58,29" style=""></path><path d="M 399.2 174.3 L 399.2 180.6 L 569.0 180.6" id="59,30" style=""></path><path d="M 399.2 174.3 L 399.2 168.0 L 569.0 168.0" id="59,31" style=""></path><path d="M 484.5 149.0 L 484.5 155.3 L 569.0 155.3" id="63,32" style=""></path><path d="M 484.5 149.0 L 484.5 142.7 L 569.0 142.7" id="63,33" style=""></path><path d="M 51.0 286.9 L 51.0 130.1 L 569.0 130.1" id="68,34" style=""></path><path d="M 484.1 550.5 L 484.1 541.0 L 522.0 541.0" id="36,35" style=""></path><path d="M 462.8 533.1 L 462.8 550.5 L 484.1 550.5" id="38,36" style=""></path><path d="M 462.8 533.1 L 462.8 515.7 L 494.9 515.7" id="38,37" style=""></path><path d="M 335.2 514.9 L 335.2 533.1 L 462.8 533.1" id="39,38" style=""></path><path d="M 82.1 443.8 L 82.1 514.9 L 335.2 514.9" id="67,39" style=""></path><path d="M 388.2 468.3 L 388.2 477.8 L 501.6 477.8" id="41,40" style=""></path><path d="M 225.7 449.3 L 225.7 468.3 L 388.2 468.3" id="44,41" style=""></path><path d="M 282.2 430.4 L 282.2 439.9 L 491.5 439.9" id="43,42" style=""></path><path d="M 225.7 449.3 L 225.7 430.4 L 282.2 430.4" id="44,43" style=""></path><path d="M 145.3 372.6 L 145.3 449.3 L 225.7 449.3" id="66,44" style=""></path><path d="M 206.9 380.6 L 206.9 401.9 L 404.2 401.9" id="49,45" style=""></path><path d="M 426.8 373.5 L 426.8 364.0 L 535.0 364.0" id="47,46" style=""></path><path d="M 244.1 359.3 L 244.1 373.5 L 426.8 373.5" id="48,47" style=""></path><path d="M 206.9 380.6 L 206.9 359.3 L 244.1 359.3" id="49,48" style=""></path><path d="M 152.1 295.8 L 152.1 380.6 L 206.9 380.6" id="65,49" style=""></path><path d="M 486.4 316.6 L 486.4 326.1 L 490.5 326.1" id="51,50" style=""></path><path d="M 234.7 273.1 L 234.7 316.6 L 486.4 316.6" id="62,51" style=""></path><path d="M 528.9 266.0 L 528.9 275.5 L 557.3 275.5" id="53,52" style=""></path><path d="M 439.3 250.2 L 439.3 266.0 L 528.9 266.0" id="56,53" style=""></path><path d="M 527.1 234.4 L 527.1 224.9 L 540.2 224.9" id="55,54" style=""></path><path d="M 439.3 250.2 L 439.3 234.4 L 527.1 234.4" id="56,55" style=""></path><path d="M 367.2 272.3 L 367.2 250.2 L 439.3 250.2" id="57,56" style=""></path><path d="M 338.8 229.6 L 338.8 272.3 L 367.2 272.3" id="61,57" style=""></path><path d="M 342.6 187.0 L 342.6 199.6 L 345.9 199.6" id="60,58" style=""></path><path d="M 342.6 187.0 L 342.6 174.3 L 399.2 174.3" id="60,59" style=""></path><path d="M 338.8 229.6 L 338.8 187.0 L 342.6 187.0" id="61,60" style=""></path><path d="M 234.7 273.1 L 234.7 229.6 L 338.8 229.6" id="62,61" style=""></path><path d="M 234.1 211.1 L 234.1 273.1 L 234.7 273.1" id="64,62" style=""></path><path d="M 234.1 211.1 L 234.1 149.0 L 484.5 149.0" id="64,63" style=""></path><path d="M 152.1 295.8 L 152.1 211.1 L 234.1 211.1" id="65,64" style=""></path><path d="M 145.3 372.6 L 145.3 295.8 L 152.1 295.8" id="66,65" style=""></path><path d="M 82.1 443.8 L 82.1 372.6 L 145.3 372.6" id="67,66" style=""></path><path d="M 51.0 286.9 L 51.0 443.8 L 82.1 443.8" id="68,67" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(569.003,559.995)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(569.003,547.35)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(569.003,534.704)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(569.003,522.059)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(569.003,509.414)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(569.003,496.769)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(569.003,484.124)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(569.003,471.478)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(569.003,458.833)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(569.003,446.188)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(569.003,433.543)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(569.003,420.898)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r34</text></g><g class="toytree-TipLabel" transform="translate(569.003,408.253)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(569.003,395.607)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r33</text></g><g class="toytree-TipLabel" transform="translate(569.003,382.962)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r32</text></g><g class="toytree-TipLabel" transform="translate(569.003,370.317)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(569.003,357.672)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(569.003,345.027)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(569.003,332.381)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(569.003,319.736)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r30</text></g><g class="toytree-TipLabel" transform="translate(569.003,307.091)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(569.003,294.446)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(569.003,281.801)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r28</text></g><g class="toytree-TipLabel" transform="translate(569.003,269.155)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(569.003,256.51)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(569.003,243.865)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(569.003,231.22)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(569.003,218.575)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r29</text></g><g class="toytree-TipLabel" transform="translate(569.003,205.929)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(569.003,193.284)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(569.003,180.639)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(569.003,167.994)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r31</text></g><g class="toytree-TipLabel" transform="translate(569.003,155.349)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(569.003,142.703)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(569.003,130.058)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g></g></g><g id="tba4f7514882d495d92aaad9b4feed98d" class="toytree-Annotation-Legend" transform="translate(281.24164647196613,72.25817850532242)"><g transform="translate(5.0,7.199999999999999)" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,7.199999999999999)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">absent</text></g><g transform="translate(5.0,29.599999999999998)" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,29.599999999999998)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">present</text></g><g transform="translate(28.76,-15.2)"><text x="-23.34" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Defence</text></g></g><g id="tab8b1d2dbe074a1f81a6ee97410ff2ff" class="toytree-Annotation-Legend" transform="translate(283.91164647196615,633.3948719290955)"><g transform="translate(5.0,7.199999999999999)" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,7.199999999999999)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">closed</text></g><g transform="translate(5.0,29.599999999999998)" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,29.599999999999998)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">open</text></g><g transform="translate(26.09,-15.2)"><text x="-20.334" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Habitat</text></g></g></g><g transform="translate(350.0,42.0)"><text x="-132.251" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Independent evolution on the same tree</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tbedbe63cce914d109461647e454ec515";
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
        })(modules["toyplot.coordinates.Axis"],"tea338db537654b84a9bcb082f3b6800e",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.46908960304999986, "min": -3.0057912296672846}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 600.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


Some combinations may still be common, and parts of the tree may show matching colors. Independence describes the generating rates, not a requirement that each finite sample have zero association. Comparing the two candidate models uses the tree and the observed patterns together; visual association alone does not identify which rates generated them.

## Optional: association inherited from the root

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

For repeated recovery experiments, follow [design a simulation study](pcm-simulation-study.md). Retain the generating settings and fitting diagnostics for every replicate.

## Validation

Independent four-state CTMC calculations check joint node probabilities, component decoding, root association, independent and dependent rates, and irreversible cases. Tests of complete small-tree distributions also check dependence inherited through shared ancestry. Detecting evolutionary dependence from a finite sample remains a question for replicated inference experiments.

Detailed evidence: [recorded analytic study](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_simulation/results-correlated-analytic.json); [independent probability reference](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_simulation/run_correlated_analytic.py); [Regression tests](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/tests/pcm/test_sim_correlated_analytic.py).

## References

- Pagel, M. (1994). [Detecting correlated evolution on phylogenies: a general method for the comparative analysis of discrete characters](https://doi.org/10.1098/rspb.1994.0006). *Proceedings of the Royal Society B*, 255, 37–45. Origin of the independent and dependent models for paired discrete characters.
- Felsenstein, J. (1981). [Evolutionary trees from DNA sequences: a maximum likelihood approach](https://doi.org/10.1007/BF01734359). *Journal of Molecular Evolution*, 17, 368–376. Phylogenetic CTMC likelihoods and summation over unobserved ancestral states.
