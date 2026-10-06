<div class="nb-md-page-hook" aria-hidden="true"></div>

# Simulate discrete traits

`simulate_discrete_trait` uses a continuous-time Markov chain (CTMC) to generate trait data by modeling transitions among a fixed number of discrete states along each branch of a tree. Use it to explore how transition rates, directional biases, and the starting state affect the distribution of a character on a supplied tree.

See the [trait simulation overview](pcm-simulate-traits.md) for other trait simulation methods.


```python
import numpy as np
import pandas as pd
import toyplot
import toytree

# example tree with crown height of 3 (Mya)
tree = toytree.rtree.birth_death_conditioned_tree(ntips=35, crown_age=3.0, seed=321)
```

## Example

The simplest call requires only the number of states. Here we also set `model="ER"`, which is the default, and set a seed for reproducibility. The result is a pandas **Series** with unique node indices mapped to character states (A, B, or C) for a trait named `"X"`. By default, it includes both tips and internal nodes.

Below we describe the parameters of this method and how to use it to generate and store discrete data on a tree.


```python
tree.pcm.simulate_discrete_trait(nstates=3, model="ER", seed=123)
```




    0     C
    1     C
    2     C
    3     A
    4     B
         ..
    64    A
    65    A
    66    A
    67    A
    68    C
    Name: X, Length: 69, dtype: object



## Continuous-time Markov chains (CTMCs)

A discrete character has a finite set of possible states: for example, a flower might be white, yellow, or red. The labels A, B, and C in this notebook stand for three such alternatives. They are categories, so their names do not imply an ordering or a numerical distance between them. Markov models are widely used to describe the evolution of discrete morphological characters; see [Lewis (2001)](#references) for background.

**Continuous time** means that a change can occur anywhere along a branch, rather than only at nodes or at a fixed sequence of time steps. **Markov** means that the probabilities of future states depend on the current state, without needing to know the earlier history. A lineage currently in B evolves according to the same rules whether it arrived there from A or C, or inherited B from an ancestor. In these simulations, those rules stay constant through time and across the tree.

Imagine starting at the root and moving toward the tips. First, draw a root state from the root-state probabilities. On each descendant branch, the character spends some time in its current state, may change to another state, and may change again. At a split, both descendant lineages begin with the parent's state and subsequently evolve independently **conditional on that state**. Shared ancestry is therefore what makes tip observations related.

The rules are collected in a **rate matrix**, $Q$. Rows are starting states and columns are destination states. An off-diagonal entry $q_{ij}$ describes the instantaneous rate of changing from state $i$ to state $j$. The diagonal is set to the negative sum of the other entries in its row:

$$
q_{ii}=-\sum_{j\ne i}q_{ij}.
$$

This makes every row sum to zero. A diagonal entry is bookkeeping for the total rate of leaving a state; it is not a negative probability or a rate of changing to the same state.

For a branch of length $t$, the simulator calculates the **transition probability matrix** $P(t)=\exp(Qt)$ and samples the child state from the row corresponding to its parent state. This matrix exponential accounts for every possible number of changes along the branch. The simulator can therefore draw states at nodes without explicitly generating every intervening event. Two nodes with the same state might have had no changes between them, or a history such as A→B→A.

## Parameters

### Choose the states and model

`nstates` sets the size of the state space and must be an integer of at least two. `state_labels` optionally supplies one unique label per state. Its order defines the rows and columns of the rate matrix **and** the entries of `root_prior`. For example, with `state_labels=["A", "B", "C"]`, matrix entry `[0, 1]` means A→B. Use all string labels or all integer labels. Without this argument, small state spaces use A, B, C, … automatically.

We support three models. They differ in which off-diagonal rates must be equal:

| Model | Constraint | Rate values for three states | When it is useful |
| --- | --- | --- | --- |
| `"ER"`: equal rates | Every direction has the same rate | 1 | A simple baseline with no preferred transition |
| `"SYM"`: symmetric rates | Each pair shares a rate in both directions | 3 | Some pairs exchange more readily, but A→B and B→A must agree |
| `"ARD"`: all rates different | Each direction can have its own rate | 6 | Directional biases, unequal exit rates, or transitions that are forbidden in one direction |

ARD *allows* all rates to differ; it does not require every entered value to be different. Likewise, ER is a special case of SYM. These are constraints on the generating model, not parameters that the simulator estimates from data.

### Set relative rates and their scale

`relative_rates` supplies a square matrix of nonnegative off-diagonal values in the chosen state order. Diagonal input entries are ignored, because the diagonal of $Q$ is constructed from the exit rates. ER also accepts a single number to use for every off-diagonal entry.

`rate_scalar` multiplies every relative rate:

$$
q_{ij}=\texttt{rate\_scalar}\times\texttt{relative\_rates}[i,j],\qquad i\ne j.
$$

This separates the **pattern** of transitions from their overall speed. Doubling `rate_scalar` doubles every instantaneous rate while keeping their ratios unchanged. There is no additional normalization of $Q$ to one average change per unit time. In particular, `rate_scalar` is not generally the total rate of leaving a state.

If `relative_rates` is omitted, ER uses ones, while SYM and ARD choose relative rates at random that satisfy the selected model's constraints. Setting an integer `seed` makes those randomly chosen rates reproducible: the same seed and model settings give the same rate matrix. This is convenient for exploration. Supply a matrix when you want a particular evolutionary hypothesis or want to change only the overall speed between simulations.

The units of the final rates must be reciprocal to the branch-length units. Our tree has a crown age of 3 million years, so we interpret its branch lengths in Myr and its rates in Myr⁻¹. A tree need not be ultrametric, but its branches must be finite and nonnegative. A zero-length branch cannot contain a change. `rate_scalar=0` also gives no changes, once a root state has been selected.

### Choose the root distribution

`root_prior` is a vector of probabilities for the **initial root draw**, in `state_labels` order. For example, `[0.5, 0.3, 0.2]` makes A, B, and C the starting state in 50%, 30%, and 20% of repeated simulations. These values must be nonnegative and sum to one. A one-hot vector such as `[1, 0, 0]` fixes the root to A.

With `root_prior=None`, the method uses the stationary distribution implied by $Q$ when available. This is the distribution of states that remains unchanged as the process evolves; when every state can eventually reach every other state (an irreducible model), it is also the long-time limit. ER and SYM use a uniform default, whereas ARD can favor some states. An explicit root prior changes the starting distribution without changing the transition rates or the stationary distribution. It does not prescribe the fraction of tips that will have each state in a particular simulation.

ARD requires an explicit `root_prior` when $Q$ has no unique stationary distribution, for example when states are disconnected. An explicit starting state is also useful for one-way evolution: a model with a unique absorbing state may otherwise start in that state under its stationary default and never change. ER and SYM retain a uniform default even when states are disconnected, including when all rates are zero.

### Control the output and reproducibility

`inplace=True` stores the trait directly as feature data on the ToyTree. The Series is still returned, so you can both keep a separate variable and draw the stored feature. The default, `inplace=False`, returns the Series without adding a feature.

`name` sets both the Series name and the stored feature name; it defaults to `"X"`. Different names, such as `"state_er"` and `"state_ard"`, let us retain several simulated characters on the same tree.

Use `tips_only=True` when you want the returned observations restricted to the tips. Evolution still proceeds through the internal nodes; their states are simply omitted from the result. With `inplace=True`, internal values of that feature are overwritten as missing. Leave `tips_only=False` to retain the simulated ancestors for a drawing or an accuracy study. The returned Series is indexed by numeric node indices, with tips in tip-index order.

`seed` controls both any randomly generated rates and the state draws. Repeating an integer seed with the same inputs reproduces the simulation. You can also pass a NumPy `Generator` or `SeedSequence`; a supplied Generator advances with each call, which is useful for reproducible sequences of different replicates. One call generates one character realization.

## How rates become probabilities

Consider the three-state ER model used in the first tree example below. With unit relative rates and `rate_scalar=0.4`, each possible change has rate 0.4 Myr⁻¹. Use `toytree.pcm.get_markov_model` to construct the model and inspect its `qmatrix`. This helper takes the same rate settings as the simulator and fills in the diagonal entries automatically. It creates a model to inspect without simulating any traits on a tree. The DataFrame below adds our state labels to its rows and columns.


```python
# Construct the ER model; Q's diagonal entries are calculated automatically.
er_model = toytree.pcm.get_markov_model(
    nstates=3,
    model="ER",
    rate_scalar=0.4,
)

# Label the rows (starting states) and columns (destination states).
state_labels = ["A", "B", "C"]
pd.DataFrame(er_model.qmatrix, index=state_labels, columns=state_labels)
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
      <th>A</th>
      <th>B</th>
      <th>C</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>A</th>
      <td>-0.8</td>
      <td>0.4</td>
      <td>0.4</td>
    </tr>
    <tr>
      <th>B</th>
      <td>0.4</td>
      <td>-0.8</td>
      <td>0.4</td>
    </tr>
    <tr>
      <th>C</th>
      <td>0.4</td>
      <td>0.4</td>
      <td>-0.8</td>
    </tr>
  </tbody>
</table>
</div>



Starting in A, there are two possible destinations, each with rate 0.4. The **total exit rate** is therefore $0.4+0.4=0.8$ Myr⁻¹. The waiting time until the next change has an exponential distribution with mean $1/0.8=1.25$ Myr. This is an average waiting time, not a schedule: an individual change may occur much sooner or later. When a change occurs, B and C are equally likely destinations.

The entry $q_{AB}=0.4$ does **not** mean a 40% chance of ending a one-Myr branch in B. Rates have units of inverse time and can exceed one; probabilities have no units and must lie between zero and one. For a very short interval $\Delta t$, the probability of A→B is approximately $q_{AB}\Delta t$. Over a longer interval we must also account for paths through C, changes back to A, and repeated changes.

The model's `get_transition_probability_matrix` method calculates the **matrix exponential** $P(t)=\exp(Qt)$ for a specified branch length. Below we use a one-Myr branch. The returned matrix contains probabilities, while `qmatrix` contains rates; applying `np.exp` separately to the entries of $Q$ would not calculate these probabilities.


```python
# Rows condition on the parent state; columns give the child's state.
branch_length = 1.0  # Myr
p_er = er_model.get_transition_probability_matrix(branch_length)
pd.DataFrame(p_er, index=state_labels, columns=state_labels).round(3)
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
      <th>A</th>
      <th>B</th>
      <th>C</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>A</th>
      <td>0.534</td>
      <td>0.233</td>
      <td>0.233</td>
    </tr>
    <tr>
      <th>B</th>
      <td>0.233</td>
      <td>0.534</td>
      <td>0.233</td>
    </tr>
    <tr>
      <th>C</th>
      <td>0.233</td>
      <td>0.233</td>
      <td>0.534</td>
    </tr>
  </tbody>
</table>
</div>



Read the first row: given A at the parent, the child is in A with probability about **0.534**, and in B or C with probability about **0.233 each**. Every row sums to one, because the child must be in one of the three states.

The probability of **no event at all** on this branch is $\exp(-0.8\times1)\approx0.449$. That is smaller than the probability of ending in A (0.534): some histories leave A and return. This distinction matters when interpreting colored nodes. Matching colors do not imply an unchanged branch.

### Faster rates and longer branches

For this three-state ER model, the probability of starting in A and ending in B has a simple expression:

$$
P_{AB}(t)=\frac{1-\exp(-3rt)}{3},
$$

where $r$ is the shared off-diagonal rate. The curves below vary that rate while keeping the model and state space fixed. Each curve starts at zero because a zero-length branch must retain its parent's state.


```python
# Compare the same endpoint probability at three evolutionary speeds.
times = np.linspace(0, 5, 201)
rate_colors = {0.1: "#4477AA", 0.4: "#228833", 1.0: "#CC6677"}

# setup canvas and axes
canvas = toyplot.Canvas(width=600, height=340)
axes = canvas.cartesian(
    bounds=(65, 410, 45, 285),
    xlabel="Branch length (Myr)",
    ylabel="Probability of ending in B, given A",
    ymin=0, ymax=0.36,
    label="The same transition model at different speeds",
)

# plot the P(A->B) over branches of increasing lengths
axes.hlines(1 / 3, color="#888888", style={"stroke-dasharray": "4,4"})
legend_entries = []
for rate, color in rate_colors.items():
    probability = -np.expm1(-3 * rate * times) / 3
    curve = axes.plot(times, probability, color=color, stroke_width=2.5)
    legend_entries.append((f"r = {rate} / Myr", curve))

legend = canvas.legend(legend_entries, bounds=(400, 550, 130, 230))
```


<div class="toyplot" id="t1f3aabd7fdf9453ea50bbe698d8bb122" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="600.0px" height="340.0px" viewBox="0 0 600.0 340.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t24dbab681f0e4026a0ab0fc62a934e22"><g class="toyplot-coordinates-Cartesian" id="tde06ca414633493cba9c0fc9a171ddd8"><clipPath id="tfa3dfbcf403245af9e5a3a32d3e7cec1"><rect x="55.0" y="35.0" width="365.0" height="260.0"></rect></clipPath><g clip-path="url(#tfa3dfbcf403245af9e5a3a32d3e7cec1)"><g class="toyplot-mark-AxisLines" style="stroke-dasharray:4,4" id="tb63a7dcfd1704acb805db3fd6367ec6a"><g class="toyplot-Series"><line class="toyplot-Datum" y1="85.00000000000003" y2="85.00000000000003" x1="65.0" x2="410.0" style="opacity:1.0;stroke:rgb(53.3%,53.3%,53.3%);stroke-dasharray:4,4;stroke-opacity:1.0"></line></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t7c0a5a0d61b743fb90219669c3d1d378"><g class="toyplot-Series"><path d="M 65.0 285.0 L 66.725 283.5056109638277 L 68.44999999999999 282.0223879206125 L 70.17500000000001 280.55024743866727 L 71.89999999999999 279.08910670970164 L 73.625 277.6388835441644 L 75.35 276.19949636662 L 77.075 274.77086421116024 L 78.8 273.3529067168497 L 80.52499999999999 271.94554412320554 L 82.25 270.5486972657106 L 83.975 269.1622875713609 L 85.7 267.78623705424565 L 87.42500000000001 266.4204683111604 L 89.15 265.0649045172531 L 90.875 263.7194694217031 L 92.6 262.3840873434315 L 94.325 261.0586831668442 L 96.05 259.74318233760687 L 97.775 258.437510858451 L 99.5 257.1415952850116 L 101.22500000000001 255.85536272169588 L 102.95000000000002 254.57874081758317 L 104.67500000000001 253.31165776235466 L 106.4 252.05404228225436 L 108.125 250.80582363608008 L 109.85 249.56693161120367 L 111.575 248.33729651962216 L 113.30000000000001 247.11684919403743 L 115.025 245.90552098396557 L 116.75 244.70324375187542 L 118.475 243.5099498693556 L 120.19999999999999 242.32557221331066 L 121.92500000000001 241.1500441621851 L 123.65 239.98329959221616 L 125.375 238.82527287371406 L 127.1 237.67589886737062 L 128.825 236.53511292059488 L 130.55 235.40285086387652 L 132.275 234.27904900717633 L 134.0 233.16364413634355 L 135.72500000000002 232.05657350956014 L 137.45000000000002 230.95777485381134 L 139.175 229.86718636138315 L 140.90000000000003 228.78474668638523 L 142.625 227.7103949413005 L 144.35000000000002 226.64407069356 L 146.07500000000002 225.58571396214361 L 147.8 224.5352652142062 L 149.525 223.49266536172868 L 151.25 222.45785575819443 L 152.975 221.4307781952904 L 154.70000000000002 220.4113748996329 L 156.425 219.39958852951776 L 158.15 218.39536217169487 L 159.875 217.39863933816682 L 161.60000000000002 216.40936396301134 L 163.32500000000002 215.42748039922785 L 165.05 214.45293341560688 L 166.775 213.48566819362378 L 168.5 212.5256303243546 L 170.22500000000002 211.57276580541628 L 171.95 210.62702103792816 L 173.67500000000004 209.68834282349778 L 175.39999999999998 208.75667836122815 L 177.125 207.83197524474758 L 178.85000000000002 206.91418145926184 L 180.575 206.00324537862863 L 182.3 205.09911576245315 L 184.02500000000003 204.2017417532062 L 185.75 203.311072873363 L 187.47500000000002 202.4270590225643 L 189.2 201.54965047479794 L 190.925 200.67879787560165 L 192.64999999999998 199.81445223928716 L 194.375 198.9565649461846 L 196.10000000000002 198.10508773990742 L 197.825 197.25997272463826 L 199.55 196.4211723624348 L 201.275 195.58863947055536 L 203.0 194.76232721880527 L 204.72499999999997 193.94218912690255 L 206.45000000000002 193.1281790618633 L 208.175 192.3202512354067 L 209.9 191.51836020137944 L 211.625 190.72246085319944 L 213.35000000000002 189.9325084213186 L 215.07500000000002 189.14845847070416 L 216.80000000000004 188.37026689833985 L 218.52499999999998 187.59788993074443 L 220.25 186.83128412150984 L 221.975 186.07040634885718 L 223.70000000000002 185.31521381321107 L 225.425 184.56566403479238 L 227.15000000000003 183.8217148512283 L 228.875 183.08332441518124 L 230.60000000000002 182.35045119199432 L 232.32500000000002 181.6230539573556 L 234.05 180.90109179497878 L 235.77499999999998 180.18452409430193 L 237.5 179.47331054820293 L 239.22500000000002 178.76741115073224 L 240.95 178.0667861948627 L 242.675 177.37139627025567 L 244.4 176.68120226104472 L 246.125 175.9961653436347 L 247.85000000000002 175.31624698451844 L 249.57500000000002 174.64140893810895 L 251.3 173.97161324458824 L 253.025 173.30682222777185 L 254.75000000000003 172.64699849298984 L 256.475 171.99210492498315 L 258.20000000000005 171.34210468581594 L 259.925 170.6969612128033 L 261.65000000000003 170.05663821645481 L 263.375 169.4210996784331 L 265.1 168.7903098495278 L 266.82500000000005 168.16423324764472 L 268.55 167.54283465580994 L 270.275 166.92607912018877 L 272.0 166.31393194811977 L 273.725 165.70635870616317 L 275.45000000000005 165.10332521816377 L 277.175 164.5047975633289 L 278.9 163.9107420743202 L 280.625 163.32112533535982 L 282.3500000000001 162.73591418035062 L 284.07500000000005 162.15507569101084 L 285.79999999999995 161.57857719502238 L 287.525 161.00638626419283 L 289.25 160.43847071263139 L 290.975 159.87479859493854 L 292.70000000000005 159.31533820440913 L 294.425 158.7600580712486 L 296.15 158.2089269608031 L 297.875 157.6619138718022 L 299.6 157.11898803461565 L 301.32500000000005 156.5801189095218 L 303.05 156.04527618499026 L 304.77500000000003 155.51442977597685 L 306.5 154.98754982223105 L 308.225 154.4646066866165 L 309.95000000000005 153.945570953444 L 311.675 153.4304134268167 L 313.4 152.9191051289878 L 315.125 152.41161729873087 L 316.85 151.9079213897215 L 318.57500000000005 151.40798906893212 L 320.29999999999995 150.91179221503782 L 322.025 150.4193029168347 L 323.75 149.93049347166993 L 325.4750000000001 149.44533638388333 L 327.20000000000005 148.96380436326075 L 328.92499999999995 148.48587032349914 L 330.65 148.01150738068264 L 332.375 147.54068885177077 L 334.1 147.073388253097 L 335.82500000000005 146.6095792988795 L 337.55 146.14923589974237 L 339.275 145.6923321612479 L 341.0 145.2388423824404 L 342.725 144.78874105440022 L 344.45 144.34200285880905 L 346.175 143.8986026665255 L 347.90000000000003 143.4585155361719 L 349.625 143.02171671273103 L 351.35 142.58818162615404 L 353.075 142.15788588997793 L 354.8 141.73080529995406 L 356.52500000000003 141.30691583268668 L 358.25 140.88619364428146 L 359.975 140.4686150690044 L 361.70000000000005 140.05415661795047 L 363.42499999999995 139.64279497772256 L 365.15000000000003 139.23450700911997 L 366.875 138.82926974583677 L 368.6000000000001 138.42706039317005 L 370.32500000000005 138.02785632673772 L 372.04999999999995 137.63163509120574 L 373.77500000000003 137.23837439902513 L 375.5 136.84805212917828 L 377.225 136.46064632593462 L 378.95 136.07613519761554 L 380.675 135.69449711536868 L 382.40000000000003 135.3157106119513 L 384.125 134.9397543805227 L 385.85 134.56660727344575 L 387.575 134.19624830109726 L 389.3 133.82865663068742 L 391.02500000000003 133.4638115850878 L 392.75 133.10169264166842 L 394.475 132.74227943114323 L 396.20000000000005 132.38555173642433 L 397.925 132.03148949148493 L 399.65000000000003 131.68007278023026 L 401.375 131.33128183537775 L 403.1 130.98509703734476 L 404.825 130.64149891314514 L 406.54999999999995 130.30046813529378 L 408.27500000000003 129.96198552071945 L 410.0 129.626032029686" style="stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0;stroke-width:2.5"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tb2bfbd2754d143dcabe7ee9533e7e605"><g class="toyplot-Series"><path d="M 65.0 285.0 L 66.725 279.08910670970164 L 68.44999999999999 273.3529067168497 L 70.17500000000001 267.78623705424565 L 71.89999999999999 262.3840873434315 L 73.625 257.1415952850116 L 75.35 252.05404228225436 L 77.075 247.11684919403743 L 78.8 242.32557221331066 L 80.52499999999999 237.67589886737062 L 82.25 233.16364413634355 L 83.975 228.78474668638523 L 85.7 224.5352652142062 L 87.42500000000001 220.4113748996329 L 89.15 216.40936396301134 L 90.875 212.5256303243546 L 92.6 208.75667836122815 L 94.325 205.09911576245315 L 96.05 201.54965047479794 L 97.775 198.10508773990742 L 99.5 194.76232721880527 L 101.22500000000001 191.51836020137944 L 102.95000000000002 188.37026689833985 L 104.67500000000001 185.31521381321107 L 106.4 182.35045119199432 L 108.125 179.47331054820293 L 109.85 176.68120226104472 L 111.575 173.97161324458824 L 113.30000000000001 171.34210468581594 L 115.025 168.7903098495278 L 116.75 166.31393194811977 L 118.475 163.9107420743202 L 120.19999999999999 161.57857719502238 L 121.92500000000001 159.31533820440913 L 123.65 157.11898803461565 L 125.375 154.98754982223105 L 127.1 152.9191051289878 L 128.825 150.91179221503782 L 130.55 148.96380436326075 L 132.275 147.073388253097 L 134.0 145.2388423824404 L 135.72500000000002 143.4585155361719 L 137.45000000000002 141.73080529995406 L 139.175 140.05415661795047 L 140.90000000000003 138.42706039317005 L 142.625 136.84805212917828 L 144.35000000000002 135.3157106119513 L 146.07500000000002 133.82865663068742 L 147.8 132.38555173642433 L 149.525 130.98509703734476 L 151.25 129.626032029686 L 152.975 128.30713346320138 L 154.70000000000002 127.02721424015294 L 156.425 125.78512234684268 L 158.15 124.57973981672295 L 159.875 123.40998172415082 L 161.60000000000002 122.27479520788198 L 163.32500000000002 121.17315852342439 L 165.05 120.10408012339937 L 166.775 119.06659776508187 L 168.5 118.05977764431731 L 170.22500000000002 117.08271355503457 L 171.95 116.13452607359947 L 173.67500000000004 115.21436176727414 L 175.39999999999998 114.32139242607005 L 177.125 113.45481431730272 L 178.85000000000002 112.61384746217857 L 180.575 111.797734933761 L 182.3 111.00574217568516 L 184.02500000000003 110.23715634100776 L 185.75 109.49128565059638 L 187.47500000000002 108.76745877048194 L 189.2 108.0650242076125 L 190.925 107.38334972346576 L 192.64999999999998 106.72182176499157 L 194.375 106.07984491237283 L 196.10000000000002 105.45684134310747 L 197.825 104.85225031192911 L 199.55 104.2655276460986 L 201.275 103.6961452556117 L 203.0 103.14359065788251 L 204.72499999999997 102.60736651647451 L 206.45000000000002 102.08699019346422 L 208.175 101.58199331503457 L 209.9 101.0919213499065 L 211.625 100.61633320023063 L 213.35000000000002 100.1548008045691 L 215.07500000000002 99.70690875261141 L 216.80000000000004 99.2722539112772 L 218.52499999999998 98.8504450618692 L 220.25 98.44110254794995 L 221.975 98.0438579336255 L 223.70000000000002 97.65835367192817 L 225.425 97.28424278300002 L 227.15000000000003 96.92118854178786 L 228.875 96.56886417496771 L 230.60000000000002 96.22695256682675 L 232.32500000000002 95.89514597383797 L 234.05 95.57314574767007 L 235.77499999999998 95.2606620663838 L 237.5 94.9574136735728 L 239.22500000000002 94.66312762521358 L 240.95 94.3775390439977 L 242.675 94.10039088092432 L 244.4 93.83143368393857 L 246.125 93.57042537340804 L 247.85000000000002 93.31713102423461 L 249.57500000000002 93.07132265440623 L 251.3 92.8327790197974 L 253.025 92.60128541503488 L 254.75000000000003 92.37663348024799 L 256.475 92.1586210135311 L 258.20000000000005 91.9470517889477 L 259.925 91.74173537991447 L 261.65000000000003 91.54248698780395 L 263.375 91.3491272756136 L 265.1 91.16148220655025 L 266.82500000000005 90.97938288738528 L 268.55 90.80266541643942 L 270.275 90.63117073606004 L 272.0 90.46474448945852 L 273.725 90.30323688177884 L 275.45000000000005 90.14650254527197 L 277.175 89.99440040845522 L 278.9 89.84679356913821 L 280.625 89.70354917120184 L 282.3500000000001 89.56453828501861 L 284.07500000000005 89.42963579140746 L 285.79999999999995 89.29872026901799 L 287.525 89.17167388504294 L 289.25 89.04838228916088 L 290.975 88.92873451061305 L 292.70000000000005 88.81262285832233 L 294.425 88.69994282396384 L 296.15 88.59059298790058 L 297.875 88.4844749278987 L 299.6 88.38149313054106 L 301.32500000000005 88.28155490525856 L 303.05 88.18457030090232 L 304.77500000000003 88.09045202478191 L 306.5 87.99911536409556 L 308.225 87.9104781096832 L 309.95000000000005 87.8244604820328 L 311.675 87.74098505947299 L 313.4 87.65997670848873 L 315.125 87.58136251609598 L 316.85 87.50507172421487 L 318.57500000000005 87.431035665983 L 320.29999999999995 87.35918770395034 L 322.025 87.28946317010116 L 323.75 87.22179930764847 L 325.4750000000001 87.15613521454861 L 327.20000000000005 87.09241178868537 L 328.92499999999995 87.03057167467396 L 330.65 86.97055921223745 L 332.375 86.9123203861087 L 334.1 86.85580277741298 L 335.82500000000005 86.80095551648732 L 337.55 86.74772923709466 L 339.275 86.69607603199064 L 341.0 86.645949409804 L 342.725 86.59730425319111 L 344.45 86.55009677822734 L 346.175 86.50428449499864 L 347.90000000000003 86.45982616935771 L 349.625 86.41668178581045 L 351.35 86.37481251149924 L 353.075 86.33418066125107 L 354.8 86.2947496636579 L 356.52500000000003 86.25648402816023 L 358.25 86.21934931310312 L 359.975 86.18331209473635 L 361.70000000000005 86.14833993713087 L 363.42499999999995 86.11440136298401 L 365.15000000000003 86.08146582528819 L 366.875 86.04950367983628 L 368.6000000000001 86.01848615853984 L 370.32500000000005 85.98838534353598 L 372.04999999999995 85.95917414205928 L 373.77500000000003 85.93082626205666 L 375.5 85.90331618852252 L 377.225 85.87661916053375 L 378.95 85.85071114896304 L 380.675 85.82556883485108 L 382.40000000000003 85.80116958841813 L 384.125 85.77749144869526 L 385.85 85.75451310375846 L 387.575 85.73221387154622 L 389.3 85.71057368124428 L 391.02500000000003 85.68957305522062 L 392.75 85.66919309149426 L 394.475 85.64941544672212 L 396.20000000000005 85.6302223196889 L 397.925 85.61159643528465 L 399.65000000000003 85.59352102895619 L 401.375 85.57597983161766 L 403.1 85.5589570550074 L 404.825 85.54243737747736 L 406.54999999999995 85.52640593020266 L 408.27500000000003 85.5108482837986 L 410.0 85.49575043533326" style="stroke:rgb(13.3%,53.3%,20%);stroke-opacity:1.0;stroke-width:2.5"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t9ac37a3f22bd4876816767b7cc5b7430"><g class="toyplot-Series"><path d="M 65.0 285.0 L 66.725 270.5486972657106 L 68.44999999999999 257.1415952850116 L 70.17500000000001 244.70324375187542 L 71.89999999999999 233.16364413634355 L 73.625 222.45785575819443 L 75.35 212.5256303243546 L 77.075 203.311072873363 L 78.8 194.76232721880527 L 80.52499999999999 186.83128412150984 L 82.25 179.47331054820293 L 83.975 172.64699849298984 L 85.7 166.31393194811977 L 87.42500000000001 160.43847071263139 L 89.15 154.98754982223105 L 90.875 149.93049347166993 L 92.6 145.2388423824404 L 94.325 140.88619364428146 L 96.05 136.84805212917828 L 97.775 133.10169264166842 L 99.5 129.626032029686 L 101.22500000000001 126.40151053623052 L 102.95000000000002 123.40998172415082 L 104.67500000000001 120.6346103545797 L 106.4 118.05977764431731 L 108.125 115.67099336898572 L 109.85 113.45481431730272 L 111.575 111.39876863756602 L 113.30000000000001 109.49128565059638 L 115.025 107.72163073415277 L 116.75 106.0798449123729 L 118.475 104.55668881027002 L 120.19999999999999 103.14359065788251 L 121.92500000000001 101.83259805146207 L 123.65 100.61633320023063 L 125.375 99.4879514068503 L 127.1 98.44110254794995 L 128.825 97.4698953379347 L 130.55 96.56886417496771 L 132.275 95.73293838254605 L 134.0 94.9574136735728 L 135.72500000000002 94.23792567633603 L 137.45000000000002 93.57042537340804 L 139.175 92.95115631524425 L 140.90000000000003 92.37663348024799 L 142.625 91.84362366233319 L 144.35000000000002 91.3491272756136 L 146.07500000000002 90.89036147382146 L 147.8 90.46474448945852 L 149.525 90.06988110454498 L 151.25 89.70354917120184 L 152.975 89.36368710620854 L 154.70000000000002 89.04838228916088 L 156.425 88.75586029893688 L 158.15 88.4844749278987 L 159.875 88.23269891763319 L 161.60000000000002 87.99911536409556 L 163.32500000000002 87.78240974378753 L 165.05 87.58136251609598 L 166.775 87.39484226016074 L 168.5 87.22179930764847 L 170.22500000000002 87.06125983560017 L 171.95 86.9123203861087 L 173.67500000000004 86.77414278198565 L 175.39999999999998 86.645949409804 L 177.125 86.52701884377201 L 178.85000000000002 86.41668178581045 L 180.575 86.31431729898594 L 182.3 86.21934931310312 L 184.02500000000003 86.13124338279064 L 185.75 86.04950367983628 L 187.47500000000002 85.97367020284597 L 189.2 85.90331618852252 L 190.925 85.83804570999692 L 192.64999999999998 85.77749144869526 L 194.375 85.72131262720313 L 196.10000000000002 85.66919309149426 L 197.825 85.6208395317299 L 199.55 85.57597983161766 L 201.275 85.5343615370399 L 203.0 85.49575043533326 L 204.72499999999997 85.459929237225 L 206.45000000000002 85.42669635400753 L 208.175 85.39586476307065 L 209.9 85.36726095540578 L 211.625 85.34072395916054 L 213.35000000000002 85.31610443374723 L 215.07500000000002 85.2932638294086 L 216.80000000000004 85.2720736075096 L 218.52499999999998 85.25241451716892 L 220.25 85.23417592415825 L 221.975 85.21725518829277 L 223.70000000000002 85.20155708580972 L 225.425 85.18699327348334 L 227.15000000000003 85.17348179146143 L 228.875 85.16094660202492 L 230.60000000000002 85.14931716167536 L 232.32500000000002 85.13852802414135 L 234.05 85.12851847207114 L 235.77499999999998 85.11923217533689 L 237.5 85.11061687402955 L 239.22500000000002 85.10262408435895 L 240.95 85.09520882580446 L 242.675 85.08832936798109 L 244.4 85.08194699579596 L 246.125 85.0760257915739 L 247.85000000000002 85.07053243292566 L 249.57500000000002 85.0654360052217 L 251.3 85.0607078276158 L 253.025 85.05632129163968 L 254.75000000000003 85.05225171146033 L 256.475 85.04847618495687 L 258.20000000000005 85.04497346483579 L 259.925 85.041723839059 L 261.65000000000003 85.03870901991161 L 263.375 85.03591204108517 L 265.1 85.03331716219753 L 266.82500000000005 85.03090978021173 L 268.55 85.02867634725528 L 270.275 85.02660429437776 L 272.0 85.02468196081733 L 273.725 85.02289852837811 L 275.45000000000005 85.02124396054933 L 277.175 85.01970894602344 L 278.9 85.01828484629561 L 280.625 85.0169636470493 L 282.3500000000001 85.01573791305438 L 284.07500000000005 85.01460074632462 L 285.79999999999995 85.0135457472982 L 287.525 85.01256697882332 L 289.25 85.0116589327462 L 290.975 85.01081649891283 L 292.70000000000005 85.01003493641126 L 294.425 85.00930984689126 L 296.15 85.00863714981207 L 297.875 85.0080130594786 L 299.6 85.00743406373684 L 301.32500000000005 85.00689690420879 L 303.05 85.00639855795558 L 304.77500000000003 85.00593622046514 L 306.5 85.00550728986997 L 308.225 85.0051093523042 L 309.95000000000005 85.00474016831956 L 311.675 85.00439766028259 L 313.4 85.00407990068226 L 315.125 85.00378510128283 L 316.85 85.00351160306022 L 318.57500000000005 85.00325786686571 L 320.29999999999995 85.00302246476397 L 322.025 85.00280407199745 L 323.75 85.00260145953082 L 325.4750000000001 85.00241348713467 L 327.20000000000005 85.00223909696851 L 328.92499999999995 85.00207730762779 L 330.65 85.00192720862081 L 332.375 85.00178795524477 L 334.1 85.00165876383218 L 335.82500000000005 85.00153890734063 L 337.55 85.00142771126137 L 339.275 85.00132454982307 L 341.0 85.00122884247068 L 342.725 85.00114005059788 L 344.45 85.00105767451629 L 346.175 85.00098125064312 L 347.90000000000003 85.00091034889263 L 349.625 85.00084457025542 L 351.35 85.0007835445532 L 353.075 85.0007269283555 L 354.8 85.00067440304684 L 356.52500000000003 85.00062567303388 L 358.25 85.00058046408176 L 359.975 85.00053852177088 L 361.70000000000005 85.00049961006518 L 363.42499999999995 85.00046350998369 L 365.15000000000003 85.0004300183682 L 366.875 85.00039894674009 L 368.6000000000001 85.00037012023955 L 370.32500000000005 85.00034337664138 L 372.04999999999995 85.0003185654424 L 373.77500000000003 85.00029554701416 L 375.5 85.00027419181727 L 377.225 85.0002543796725 L 378.95 85.00023599908424 L 380.675 85.00021894661315 L 382.40000000000003 85.0002031262942 L 384.125 85.00018844909636 L 385.85 85.00017483242166 L 387.575 85.00016219964041 L 389.3 85.00015047965985 L 391.02500000000003 85.00013960652426 L 392.75 85.0001295190435 L 394.475 85.00012016044897 L 396.20000000000005 85.00011147807385 L 397.925 85.00010342305691 L 399.65000000000003 85.00009595006738 L 401.375 85.00008901705002 L 403.1 85.00008258498833 L 404.825 85.00007661768498 L 406.54999999999995 85.0000710815582 L 408.27500000000003 85.00006594545258 L 410.0 85.00006118046412" style="stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0;stroke-width:2.5"></path></g></g></g><g class="toyplot-coordinates-Axis" id="teee1f786f7e346e3a427f408aa6496d9" transform="translate(65.0,285.0)translate(0,10.0)"><line x1="0" y1="0" x2="345.0" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(69.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(138.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(207.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(276.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(345.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g></g><g transform="translate(172.5,22)"><text x="-56.669999999999995" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Branch length (Myr)</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t4358be7de9414ec6ba7effc8d0941005" transform="translate(65.0,285.0)rotate(-90.0)translate(0,-10.0)"><line x1="0" y1="0" x2="199.99993881953588" y2="0" style=""></line><g><g transform="translate(0.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.0</text></g><g transform="translate(60.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(120.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(180.00000000000003,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.3</text></g><g transform="translate(240.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.4</text></g></g><g transform="translate(120.0,-22)"><text x="-97.68599999999999" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Probability of ending in B, given A</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(237.5,37.0)"><text x="-152.87300000000002" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">The same transition model at different speeds</text></g></g><g class="toyplot-coordinates-Table" id="t5132780290494e07a66ee99c815512d1"><g transform="translate(470.0,146.66666666666669)"><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0;stroke-width:2.5" transform="translate(-5.55, -4.440892098500626e-16)"><line y1="-5.55" y2="5.55" transform="rotate(45)"></line></g></g><g transform="translate(480.0,146.66666666666669)"><text x="0" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">r = 0.1 / Myr</text></g><g transform="translate(470.0,180.0)"><g style="fill:rgb(13.3%,53.3%,20%);fill-opacity:1.0;stroke:rgb(13.3%,53.3%,20%);stroke-opacity:1.0;stroke-width:2.5" transform="translate(-5.55, -4.440892098500626e-16)"><line y1="-5.55" y2="5.55" transform="rotate(45)"></line></g></g><g transform="translate(480.0,180.0)"><text x="0" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">r = 0.4 / Myr</text></g><g transform="translate(470.0,213.33333333333334)"><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0;stroke-width:2.5" transform="translate(-5.55, -4.440892098500626e-16)"><line y1="-5.55" y2="5.55" transform="rotate(45)"></line></g></g><g transform="translate(480.0,213.33333333333334)"><text x="0" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">r = 1.0 / Myr</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t1f3aabd7fdf9453ea50bbe698d8bb122";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t24dbab681f0e4026a0ab0fc62a934e22";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t7c0a5a0d61b743fb90219669c3d1d378","data","plot data",["x", "y0"],[[0.0, 0.025, 0.05, 0.07500000000000001, 0.1, 0.125, 0.15000000000000002, 0.17500000000000002, 0.2, 0.225, 0.25, 0.275, 0.30000000000000004, 0.325, 0.35000000000000003, 0.375, 0.4, 0.42500000000000004, 0.45, 0.47500000000000003, 0.5, 0.525, 0.55, 0.5750000000000001, 0.6000000000000001, 0.625, 0.65, 0.675, 0.7000000000000001, 0.7250000000000001, 0.75, 0.775, 0.8, 0.8250000000000001, 0.8500000000000001, 0.875, 0.9, 0.925, 0.9500000000000001, 0.9750000000000001, 1.0, 1.0250000000000001, 1.05, 1.075, 1.1, 1.125, 1.1500000000000001, 1.175, 1.2000000000000002, 1.225, 1.25, 1.2750000000000001, 1.3, 1.3250000000000002, 1.35, 1.375, 1.4000000000000001, 1.425, 1.4500000000000002, 1.475, 1.5, 1.5250000000000001, 1.55, 1.5750000000000002, 1.6, 1.625, 1.6500000000000001, 1.675, 1.7000000000000002, 1.725, 1.75, 1.7750000000000001, 1.8, 1.8250000000000002, 1.85, 1.875, 1.9000000000000001, 1.925, 1.9500000000000002, 1.975, 2.0, 2.025, 2.0500000000000003, 2.075, 2.1, 2.125, 2.15, 2.1750000000000003, 2.2, 2.225, 2.25, 2.275, 2.3000000000000003, 2.325, 2.35, 2.375, 2.4000000000000004, 2.4250000000000003, 2.45, 2.475, 2.5, 2.5250000000000004, 2.5500000000000003, 2.575, 2.6, 2.625, 2.6500000000000004, 2.6750000000000003, 2.7, 2.725, 2.75, 2.7750000000000004, 2.8000000000000003, 2.825, 2.85, 2.875, 2.9000000000000004, 2.9250000000000003, 2.95, 2.975, 3.0, 3.0250000000000004, 3.0500000000000003, 3.075, 3.1, 3.125, 3.1500000000000004, 3.1750000000000003, 3.2, 3.225, 3.25, 3.2750000000000004, 3.3000000000000003, 3.325, 3.35, 3.375, 3.4000000000000004, 3.4250000000000003, 3.45, 3.475, 3.5, 3.5250000000000004, 3.5500000000000003, 3.575, 3.6, 3.625, 3.6500000000000004, 3.6750000000000003, 3.7, 3.725, 3.75, 3.7750000000000004, 3.8000000000000003, 3.825, 3.85, 3.875, 3.9000000000000004, 3.9250000000000003, 3.95, 3.975, 4.0, 4.025, 4.05, 4.075, 4.1000000000000005, 4.125, 4.15, 4.175, 4.2, 4.2250000000000005, 4.25, 4.275, 4.3, 4.325, 4.3500000000000005, 4.375, 4.4, 4.425, 4.45, 4.4750000000000005, 4.5, 4.525, 4.55, 4.575, 4.6000000000000005, 4.625, 4.65, 4.675, 4.7, 4.7250000000000005, 4.75, 4.775, 4.800000000000001, 4.825, 4.8500000000000005, 4.875, 4.9, 4.925000000000001, 4.95, 4.9750000000000005, 5.0], [0.0, 0.0024906483936205236, 0.004962686798979114, 0.0074162542688878804, 0.009851488817163943, 0.012268527426392747, 0.014667506055633368, 0.017048559648066244, 0.019411822138583768, 0.02175742646132416, 0.02408550455714904, 0.026396187381065153, 0.028689604909590615, 0.030965886148066096, 0.03322515913791147, 0.035467550963828115, 0.0376931877609475, 0.039902194721926305, 0.042094696103988534, 0.04427081523591503, 0.04643067452498074, 0.04857439546384018, 0.050702098637361394, 0.052813903729408924, 0.05490992952957601, 0.056990293939866564, 0.05905511398132721, 0.06110450580062973, 0.06313858467660431, 0.06515746502672407, 0.067161260413541, 0.06915008355107398, 0.07112404631114888, 0.07308325972969144, 0.07502783401297304, 0.07695787854380985, 0.07887350188771562, 0.08077481179900856, 0.08266191522687248, 0.08453491832137279, 0.0863939264394274, 0.08823904415073314, 0.09007037524364775, 0.09188802273102809, 0.09369208885602463, 0.09548267509783252, 0.09725988217740002, 0.09902381006309396, 0.10077455797632301, 0.10251222439711889, 0.10423690706967596, 0.10594870300784931, 0.10764770850061178, 0.10933401911747039, 0.11100772971384187, 0.11266893443638869, 0.11431772672831442, 0.11595419933462027, 0.11757844430732182, 0.11919055301062705, 0.1207906161260756, 0.12237872365763958, 0.12395496493678641, 0.12551942862750368, 0.12707220273128642, 0.1286133745920874, 0.13014303090123025, 0.13166125770228562, 0.13316814039591138, 0.13466376374465636, 0.13614821187772833, 0.13762156829572614, 0.1390839158753368, 0.14053533687399725, 0.14197591293452136, 0.14340572508969235, 0.144824853766821, 0.14623337879226952, 0.14763137939594206, 0.1490189342157411, 0.1503961213019912, 0.15176301812182905, 0.15311970156356117, 0.15446624794098887, 0.15580273299770095, 0.15712923191133424, 0.15844581929780238, 0.15975256921549305, 0.16104955516943362, 0.16233685011542598, 0.16361452646415028, 0.16488265608523808, 0.16614131031131485, 0.1673905599420127, 0.1686304752479528, 0.16986112597469796, 0.17108258134667617, 0.172294910071074, 0.17349818034170203, 0.1746924598428301, 0.1758778157529951, 0.1770543147487796, 0.17822202300856224, 0.17938100621624053, 0.18053132956492549, 0.18167305776060885, 0.1828062550258026, 0.18393098510315176, 0.18504731125901963, 0.18615529628704694, 0.18725500251168362, 0.18834649179169474, 0.1894298255236401, 0.19050506464532782, 0.19157226963924198, 0.19263150053594483, 0.1936828169174537, 0.19472627792059216, 0.19576194224031682, 0.19678986813301869, 0.19781011341980034, 0.1988227354897281, 0.19982779130306041, 0.20082533739445182, 0.201815429876133, 0.202798124441067, 0.20377347636608237, 0.20474154051498195, 0.20570237134162936, 0.206656022893012, 0.20760254881228105, 0.2085420023417691, 0.2094744363259848, 0.21039990321458568, 0.21131845506532823, 0.2122301435469963, 0.21313501994230724, 0.21403313515079703, 0.21492453969168288, 0.21580928370670524, 0.21668741696294824, 0.21755898885563915, 0.21842404841092664, 0.21928264428863886, 0.22013482478502033, 0.22098063783544855, 0.22182013101713083, 0.22265335155177982, 0.22348034630827032, 0.22430116180527548, 0.22511584421388345, 0.22592443936019446, 0.22672699272789876, 0.22752354946083478, 0.22831415436552893, 0.2290988519137154, 0.22987768624483837, 0.23065070116853414, 0.23141794016709608, 0.23217944639792018, 0.23293526269593268, 0.2336854315759996, 0.23442999523531824, 0.23516899555579082, 0.23590247410638024, 0.23663047214544827, 0.23735303062307658, 0.23807019018337014, 0.23878199116674323, 0.23948847361218886, 0.2401896772595309, 0.24088564155165937, 0.24157640563674923, 0.2422620083704624, 0.2429424883181334, 0.2436178837569387, 0.24428823267804992, 0.24495357278877047, 0.24561394151465712, 0.2462693760016248, 0.24691991311803618, 0.24756558945677565, 0.24820644133730743, 0.24884250480771888, 0.24947381564674787, 0.25010040936579553, 0.25072232121092375, 0.2513395861648379, 0.2519522389488543, 0.2525603140248537, 0.25316384559721933, 0.2537628676147613, 0.2543574137726261, 0.2549475175141918, 0.2555332120329496, 0.2561145302743704, 0.2566915049377588, 0.25726416847809147, 0.25783255310784375, 0.2583966907988009, 0.2589566132838567]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tb2bfbd2754d143dcabe7ee9533e7e605","data","plot data",["x", "y0"],[[0.0, 0.025, 0.05, 0.07500000000000001, 0.1, 0.125, 0.15000000000000002, 0.17500000000000002, 0.2, 0.225, 0.25, 0.275, 0.30000000000000004, 0.325, 0.35000000000000003, 0.375, 0.4, 0.42500000000000004, 0.45, 0.47500000000000003, 0.5, 0.525, 0.55, 0.5750000000000001, 0.6000000000000001, 0.625, 0.65, 0.675, 0.7000000000000001, 0.7250000000000001, 0.75, 0.775, 0.8, 0.8250000000000001, 0.8500000000000001, 0.875, 0.9, 0.925, 0.9500000000000001, 0.9750000000000001, 1.0, 1.0250000000000001, 1.05, 1.075, 1.1, 1.125, 1.1500000000000001, 1.175, 1.2000000000000002, 1.225, 1.25, 1.2750000000000001, 1.3, 1.3250000000000002, 1.35, 1.375, 1.4000000000000001, 1.425, 1.4500000000000002, 1.475, 1.5, 1.5250000000000001, 1.55, 1.5750000000000002, 1.6, 1.625, 1.6500000000000001, 1.675, 1.7000000000000002, 1.725, 1.75, 1.7750000000000001, 1.8, 1.8250000000000002, 1.85, 1.875, 1.9000000000000001, 1.925, 1.9500000000000002, 1.975, 2.0, 2.025, 2.0500000000000003, 2.075, 2.1, 2.125, 2.15, 2.1750000000000003, 2.2, 2.225, 2.25, 2.275, 2.3000000000000003, 2.325, 2.35, 2.375, 2.4000000000000004, 2.4250000000000003, 2.45, 2.475, 2.5, 2.5250000000000004, 2.5500000000000003, 2.575, 2.6, 2.625, 2.6500000000000004, 2.6750000000000003, 2.7, 2.725, 2.75, 2.7750000000000004, 2.8000000000000003, 2.825, 2.85, 2.875, 2.9000000000000004, 2.9250000000000003, 2.95, 2.975, 3.0, 3.0250000000000004, 3.0500000000000003, 3.075, 3.1, 3.125, 3.1500000000000004, 3.1750000000000003, 3.2, 3.225, 3.25, 3.2750000000000004, 3.3000000000000003, 3.325, 3.35, 3.375, 3.4000000000000004, 3.4250000000000003, 3.45, 3.475, 3.5, 3.5250000000000004, 3.5500000000000003, 3.575, 3.6, 3.625, 3.6500000000000004, 3.6750000000000003, 3.7, 3.725, 3.75, 3.7750000000000004, 3.8000000000000003, 3.825, 3.85, 3.875, 3.9000000000000004, 3.9250000000000003, 3.95, 3.975, 4.0, 4.025, 4.05, 4.075, 4.1000000000000005, 4.125, 4.15, 4.175, 4.2, 4.2250000000000005, 4.25, 4.275, 4.3, 4.325, 4.3500000000000005, 4.375, 4.4, 4.425, 4.45, 4.4750000000000005, 4.5, 4.525, 4.55, 4.575, 4.6000000000000005, 4.625, 4.65, 4.675, 4.7, 4.7250000000000005, 4.75, 4.775, 4.800000000000001, 4.825, 4.8500000000000005, 4.875, 4.9, 4.925000000000001, 4.95, 4.9750000000000005, 5.0], [0.0, 0.009851488817163943, 0.019411822138583768, 0.028689604909590615, 0.0376931877609475, 0.04643067452498074, 0.05490992952957601, 0.06313858467660431, 0.07112404631114888, 0.07887350188771562, 0.0863939264394274, 0.09369208885602463, 0.10077455797632301, 0.10764770850061178, 0.11431772672831442, 0.1207906161260756, 0.12707220273128642, 0.13316814039591138, 0.1390839158753368, 0.144824853766821, 0.1503961213019912, 0.15580273299770095, 0.16104955516943362, 0.16614131031131485, 0.17108258134667617, 0.1758778157529951, 0.18053132956492549, 0.18504731125901963, 0.1894298255236401, 0.1936828169174537, 0.19781011341980034, 0.201815429876133, 0.20570237134162936, 0.2094744363259848, 0.21313501994230724, 0.21668741696294824, 0.22013482478502033, 0.22348034630827032, 0.22672699272789876, 0.22987768624483837, 0.23293526269593268, 0.23590247410638024, 0.23878199116674323, 0.24157640563674923, 0.24428823267804992, 0.24691991311803618, 0.24947381564674787, 0.2519522389488543, 0.2543574137726261, 0.2566915049377588, 0.2589566132838567, 0.26115477756133104, 0.26328797626641176, 0.2653581294219289, 0.2673671003054618, 0.2693166971264153, 0.27120867465353005, 0.27304473579429267, 0.27482653312766775, 0.27655567039153023, 0.27823370392613783, 0.2798621440749424, 0.2814424565440009, 0.28297606372120976, 0.28446434595654996, 0.28590864280449546, 0.2873102542297024, 0.288670441777065, 0.2899904297071914, 0.2912714060983204, 0.29251452391567273, 0.2937209020491968, 0.29489162632064586, 0.2960277504608904, 0.29713029705834737, 0.2982002584793786, 0.29923859776148753, 0.30024624948011813, 0.30122412058983566, 0.30217309124064723, 0.30309401557019583, 0.30398772247254247, 0.3048550163442263, 0.30569667780827575, 0.30651346441682253, 0.30730611133294894, 0.30807533199238485, 0.3088218187456477, 0.3095462434812047, 0.31024925823021804, 0.3109314957534168, 0.31159357011062416, 0.3122360772134531, 0.31285959536166663, 0.3134646857636869, 0.3140518930417205, 0.31462174572195545, 0.31517475671027007, 0.3157114237538832, 0.31623222988936034, 0.3167376438773787, 0.31722812062464406, 0.3177041015933372, 0.3181660151984595, 0.3186142771934357, 0.31904929104431995, 0.31947144829294233, 0.31988112890932296, 0.320278701633671, 0.32066452430827525, 0.3210389441995867, 0.32140229831078154, 0.3217549136850872, 0.32209710770014255, 0.3224291883536601, 0.322751454540644, 0.3230641963224163, 0.3233676951876912, 0.32366222430593433, 0.3239480487732333, 0.32422542585090247, 0.32449460519703527, 0.32475582909121337, 0.32500933265257465, 0.3252553440514363, 0.3254940847146636, 0.325725769524969, 0.32595060701432094, 0.3261687995516367, 0.32638054352492846, 0.3265860295180652, 0.32678544248231156, 0.32697896190279613, 0.3271667619600603, 0.3273490116868324, 0.32752587512016884, 0.32769751144909826, 0.32786407515790245, 0.3280257161651628, 0.3281825799586968, 0.3283348077265074, 0.32848253648386133, 0.328625899196612, 0.3287650249008784, 0.32890003881918545, 0.3290310624731734, 0.3291582137929752, 0.3292816072233617, 0.32940135382674945, 0.32951756138316474, 0.3296303344872526, 0.329739774642419, 0.3298459803521911, 0.32994904720887674, 0.33004906797960426, 0.33014613268981885, 0.33024032870431175, 0.3303317408058545, 0.33042045127150893, 0.3305065399466823, 0.3305900843169933, 0.33067115957801485, 0.33074983870295444, 0.3308261925083356, 0.33090028971773716, 0.3309721970236493, 0.3310419791475013, 0.3311096988979149, 0.33117541722723687, 0.3312391932863996, 0.3313010844781615, 0.33136114650877274, 0.33141943343811525, 0.33147599772836, 0.3315308902911864, 0.33158416053360623, 0.3316358564024336, 0.33168602442744005, 0.33173470976323455, 0.3317819562299056, 0.33182780635246245, 0.33187230139911045, 0.33191548141839494, 0.3319573852752482, 0.3319980506859698, 0.3320375142521746, 0.33207581149373594, 0.3321129768807563, 0.3321490438645929, 0.33218404490796566, 0.33221801151417624, 0.3322509742554631, 0.33228296280051856, 0.33231400594119226, 0.33234413161840637, 0.3323733669473039, 0.33240173824165437, 0.3324292710375378, 0.3324559901163289, 0.33248191952700235, 0.3325070826077779]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t9ac37a3f22bd4876816767b7cc5b7430","data","plot data",["x", "y0"],[[0.0, 0.025, 0.05, 0.07500000000000001, 0.1, 0.125, 0.15000000000000002, 0.17500000000000002, 0.2, 0.225, 0.25, 0.275, 0.30000000000000004, 0.325, 0.35000000000000003, 0.375, 0.4, 0.42500000000000004, 0.45, 0.47500000000000003, 0.5, 0.525, 0.55, 0.5750000000000001, 0.6000000000000001, 0.625, 0.65, 0.675, 0.7000000000000001, 0.7250000000000001, 0.75, 0.775, 0.8, 0.8250000000000001, 0.8500000000000001, 0.875, 0.9, 0.925, 0.9500000000000001, 0.9750000000000001, 1.0, 1.0250000000000001, 1.05, 1.075, 1.1, 1.125, 1.1500000000000001, 1.175, 1.2000000000000002, 1.225, 1.25, 1.2750000000000001, 1.3, 1.3250000000000002, 1.35, 1.375, 1.4000000000000001, 1.425, 1.4500000000000002, 1.475, 1.5, 1.5250000000000001, 1.55, 1.5750000000000002, 1.6, 1.625, 1.6500000000000001, 1.675, 1.7000000000000002, 1.725, 1.75, 1.7750000000000001, 1.8, 1.8250000000000002, 1.85, 1.875, 1.9000000000000001, 1.925, 1.9500000000000002, 1.975, 2.0, 2.025, 2.0500000000000003, 2.075, 2.1, 2.125, 2.15, 2.1750000000000003, 2.2, 2.225, 2.25, 2.275, 2.3000000000000003, 2.325, 2.35, 2.375, 2.4000000000000004, 2.4250000000000003, 2.45, 2.475, 2.5, 2.5250000000000004, 2.5500000000000003, 2.575, 2.6, 2.625, 2.6500000000000004, 2.6750000000000003, 2.7, 2.725, 2.75, 2.7750000000000004, 2.8000000000000003, 2.825, 2.85, 2.875, 2.9000000000000004, 2.9250000000000003, 2.95, 2.975, 3.0, 3.0250000000000004, 3.0500000000000003, 3.075, 3.1, 3.125, 3.1500000000000004, 3.1750000000000003, 3.2, 3.225, 3.25, 3.2750000000000004, 3.3000000000000003, 3.325, 3.35, 3.375, 3.4000000000000004, 3.4250000000000003, 3.45, 3.475, 3.5, 3.5250000000000004, 3.5500000000000003, 3.575, 3.6, 3.625, 3.6500000000000004, 3.6750000000000003, 3.7, 3.725, 3.75, 3.7750000000000004, 3.8000000000000003, 3.825, 3.85, 3.875, 3.9000000000000004, 3.9250000000000003, 3.95, 3.975, 4.0, 4.025, 4.05, 4.075, 4.1000000000000005, 4.125, 4.15, 4.175, 4.2, 4.2250000000000005, 4.25, 4.275, 4.3, 4.325, 4.3500000000000005, 4.375, 4.4, 4.425, 4.45, 4.4750000000000005, 4.5, 4.525, 4.55, 4.575, 4.6000000000000005, 4.625, 4.65, 4.675, 4.7, 4.7250000000000005, 4.75, 4.775, 4.800000000000001, 4.825, 4.8500000000000005, 4.875, 4.9, 4.925000000000001, 4.95, 4.9750000000000005, 5.0], [0.0, 0.02408550455714904, 0.04643067452498074, 0.067161260413541, 0.0863939264394274, 0.10423690706967592, 0.1207906161260756, 0.13614821187772833, 0.1503961213019912, 0.16361452646415028, 0.1758778157529951, 0.1872550025116836, 0.19781011341980034, 0.20760254881228105, 0.21668741696294824, 0.22511584421388342, 0.23293526269593268, 0.2401896772595309, 0.24691991311803618, 0.25316384559721933, 0.2589566132838567, 0.26433081577294915, 0.2693166971264153, 0.2739423160757005, 0.27823370392613783, 0.2822150110516905, 0.28590864280449546, 0.28933538560405664, 0.29251452391567273, 0.2954639487764121, 0.29820025847937853, 0.3007388519828833, 0.30309401557019583, 0.30527900324756324, 0.30730611133294894, 0.3091867476552495, 0.3109314957534168, 0.3125501744367755, 0.3140518930417205, 0.3154451026957566, 0.3167376438773787, 0.31793679053943996, 0.31904929104431995, 0.3200814061412596, 0.3210389441995867, 0.32192729389611136, 0.322751454540644, 0.3235160642102976, 0.32422542585090247, 0.32488353149242505, 0.3254940847146636, 0.3260605214896524, 0.3265860295180652, 0.3270735661684385, 0.32752587512016884, 0.3279455018039447, 0.3283348077265074, 0.32869598376035414, 0.3290310624731734, 0.3293419295663988, 0.3296303344872526, 0.32989790027399973, 0.33014613268981885, 0.3303764286966906, 0.3305900843169933, 0.33078830192704667, 0.3309721970236493, 0.33114280450169015, 0.3313010844781615, 0.331447927695349, 0.33158416053360623, 0.3317105496619234, 0.33182780635246245, 0.33193659048333846, 0.3320375142521746, 0.3321311456213281, 0.33221801151417624, 0.3322986007804502, 0.3323733669473039, 0.3324427307716002, 0.3325070826077779, 0.332566784604625, 0.3326221727433208, 0.33267355872821563, 0.3327212317409904, 0.3327654600680658, 0.3328064926104213, 0.332844560284319, 0.33287987732081736, 0.33291264247138513, 0.3329430401264029, 0.3329712413528454, 0.3329974048569838, 0.3330216778775278, 0.333044197014231, 0.3330650889966251, 0.33308447139720776, 0.33310245329309773, 0.33311913587988146, 0.3331346130411052, 0.3331489718766174, 0.3331622931927351, 0.3331746519569926, 0.33318611772003154, 0.33319675500700674, 0.3332066236807102, 0.33321577927845725, 0.3332242733246305, 0.33323215362064035, 0.3332394645139339, 0.3332462471475661, 0.33325253969173857, 0.33325837755860704, 0.3332637936015683, 0.3332688183001473, 0.33327347993152473, 0.3332778047296708, 0.3332818170329805, 0.33328553942124123, 0.33328899284270375, 0.33329219673197114, 0.33329516911936985, 0.3332979267324178, 0.33330048508996096, 0.3333028585895073, 0.3333050605882512, 0.3333071034782427, 0.3333089987561257, 0.33331075708783636, 0.3333123883686278, 0.33331390177875636, 0.3333153058351453, 0.3333166084393146, 0.3333178169218479, 0.33331893808364654, 0.33331997823420234, 0.3333209432271053, 0.33332183849298536, 0.3333226690700741, 0.3333234396325581, 0.3333241545168834, 0.3333248177461597, 0.33332543305280077, 0.33332600389952904, 0.33332653349886293, 0.3333270248311953, 0.3333274806615663, 0.33332790355522385, 0.33332829589206003, 0.33332865988000426, 0.33332899756744866, 0.3333293108547756, 0.3333296015050525, 0.3333298711539537, 0.33333012131896533, 0.33333035340792544, 0.3333305687269464, 0.3333307684877656, 0.3333309538145644, 0.3333311257502949, 0.3333312852625489, 0.33333143324900355, 0.33333157054247287, 0.3333316979155948, 0.333331816085179, 0.333331925716241, 0.3333320274257447, 0.3333321217860742, 0.3333322093282553, 0.33333229054494357, 0.3333323658931971, 0.3333324357970486, 0.3333325006498914, 0.3333325608166939, 0.333332616636053, 0.33333266842209985, 0.33333271646626744, 0.33333276103893106, 0.3333328023909294, 0.33333284075497643, 0.33333287634697123, 0.33333290936721255, 0.3333329400015263, 0.3333329684223114, 0.3333329947895097, 0.3333330192515061, 0.3333330419459639, 0.33333306300059934, 0.33333308253390026, 0.3333331006557929, 0.33333311746826083, 0.3333331330659184, 0.3333331475365436, 0.33333316096157184, 0.3333331734165544, 0.3333331849715833, 0.3333331956916861, 0.3333332056371917, 0.3333332148640697, 0.3333332234242457, 0.33333323136589316]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"teee1f786f7e346e3a427f408aa6496d9",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 5.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 345.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t4358be7de9414ec6ba7effc8d0941005",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.4, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 240.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


Faster rates move the endpoint probabilities toward their long-time values sooner. Here every curve approaches 1/3 (the dashed line), because the ER stationary distribution is uniform. A very fast rate therefore does not make B certain: the process also keeps moving out of B. The probability of ending in C approaches the same limit, while the probability of retaining A declines toward it.

Rates and branch lengths act together through the product $Qt$. Doubling all rates has the same effect on branch endpoint probabilities as doubling all branch lengths. If you convert a tree from Myr to years, divide the rates by a million to preserve the same model. In an ARD model the long-time probabilities can be unequal, but multiplying all rates by one common scalar still changes the speed without changing that limiting distribution.

## Example: 3-state ER model

We now simulate A, B, and C on our tree with off-diagonal rates of 0.4 per Myr. This is the rate matrix examined above: each state has a total exit rate of 0.8 per Myr and a mean waiting time of 1.25 Myr. Because we use the default root prior, the root is sampled uniformly from the three states.

Set `inplace=True` and give this character its own name so that the drawing can read its states directly from the tree.


```python
# generate data and store it directly to the tree
states_er = tree.pcm.simulate_discrete_trait(
    nstates=3,
    model="ER",
    rate_scalar=0.4,
    state_labels=["A", "B", "C"],
    name="state_er",
    inplace=True,
    seed=123,
)
```

Draw the simulated trait on the tree. `mask=False` shows both tip and internal node states, and the legend retrieves the colors used by the node markers. The internal colors are known here because we generated them; in an empirical dataset they usually need to be inferred.


```python
# draw the traits on the tips of the tree
canvas, axes, mark = tree.draw(
    width=600, height=350,
    layout="d",
    scale_bar=True,
    tip_labels_style={"font-size": 12},
    label="3-state trait simulated under the ER model",
)

# add node markers
mark_er = tree.annotate.add_node_markers(axes, size=9, color="state_er", mask=False)

# add a legend for node colors
mark_legend = tree.annotate.add_legend_from_annotation_marker(axes, mark_er)
```


<div class="toyplot" id="t126f3dacac434c0f9e7d31e96d6609eb" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="600.0px" height="350.0px" viewBox="0 0 600.0 350.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t81e38ad8426b4b18bbbe467d65261e70"><g class="toyplot-coordinates-Cartesian" id="t9361612c1b764cb4886c24d8f7b5448b"><clipPath id="te838dab446f24fd38281d8054dcd2584"><rect x="34.97900593767179" y="50.0" width="500.0" height="250.0"></rect></clipPath><g clip-path="url(#te838dab446f24fd38281d8054dcd2584)"></g><g class="toyplot-coordinates-Axis" id="t2fe67b5a76f4444dad28aa7b0254f046" transform="translate(34.97900593767179,300.0)rotate(-90.0)"><line x1="32.24118670126948" y1="0" x2="244.01833270848434" y2="0" style=""></line><g><line x1="32.24118670126948" y1="0" x2="32.24118670126948" y2="5.0" style=""></line><line x1="102.83356870367443" y1="0" x2="102.83356870367443" y2="5.0" style=""></line><line x1="173.42595070607936" y1="0" x2="173.42595070607936" y2="5.0" style=""></line><line x1="244.0183327084843" y1="0" x2="244.0183327084843" y2="5.0" style=""></line></g><g><g transform="translate(32.24118670126948,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(102.83356870367443,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(173.42595070607936,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(244.0183327084843,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t2bed67225d7846258a496caa7d682b00"><clipPath id="t5c7708d739a54ce4b3bef9069e6ebc6e"><rect x="35.0" y="35.0" width="530.0" height="280.0"></rect></clipPath><g clip-path="url(#t5c7708d739a54ce4b3bef9069e6ebc6e)"><g class="toytree-mark-Toytree" id="te2d57215a1cd4cd39a262d968cfef4bc"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 66.5 233.0 L 57.2 233.0 L 57.2 267.8" id="36,0" style=""></path><path d="M 75.9 248.5 L 69.7 248.5 L 69.7 267.8" id="35,1" style=""></path><path d="M 75.9 248.5 L 82.2 248.5 L 82.2 267.8" id="35,2" style=""></path><path d="M 100.9 237.4 L 94.7 237.4 L 94.7 267.8" id="37,3" style=""></path><path d="M 100.9 237.4 L 107.2 237.4 L 107.2 267.8" id="37,4" style=""></path><path d="M 101.7 172.2 L 119.6 172.2 L 119.6 267.8" id="39,5" style=""></path><path d="M 138.4 240.2 L 132.1 240.2 L 132.1 267.8" id="40,6" style=""></path><path d="M 138.4 240.2 L 144.6 240.2 L 144.6 267.8" id="40,7" style=""></path><path d="M 147.8 193.9 L 157.1 193.9 L 157.1 267.8" id="41,8" style=""></path><path d="M 175.9 236.1 L 169.6 236.1 L 169.6 267.8" id="42,9" style=""></path><path d="M 175.9 236.1 L 182.1 236.1 L 182.1 267.8" id="42,10" style=""></path><path d="M 185.2 150.5 L 194.6 150.5 L 194.6 267.8" id="43,11" style=""></path><path d="M 213.4 200.4 L 207.1 200.4 L 207.1 267.8" id="45,12" style=""></path><path d="M 213.4 200.4 L 219.6 200.4 L 219.6 267.8" id="45,13" style=""></path><path d="M 241.5 209.6 L 232.1 209.6 L 232.1 267.8" id="47,14" style=""></path><path d="M 250.8 253.9 L 244.6 253.9 L 244.6 267.8" id="46,15" style=""></path><path d="M 250.8 253.9 L 257.1 253.9 L 257.1 267.8" id="46,16" style=""></path><path d="M 255.5 134.9 L 269.6 134.9 L 269.6 267.8" id="48,17" style=""></path><path d="M 288.3 235.6 L 282.1 235.6 L 282.1 267.8" id="50,18" style=""></path><path d="M 288.3 235.6 L 294.6 235.6 L 294.6 267.8" id="50,19" style=""></path><path d="M 297.7 234.0 L 307.1 234.0 L 307.1 267.8" id="51,20" style=""></path><path d="M 341.4 185.2 L 319.6 185.2 L 319.6 267.8" id="57,21" style=""></path><path d="M 338.3 263.0 L 332.0 263.0 L 332.0 267.8" id="52,22" style=""></path><path d="M 338.3 263.0 L 344.5 263.0 L 344.5 267.8" id="52,23" style=""></path><path d="M 347.7 251.4 L 357.0 251.4 L 357.0 267.8" id="53,24" style=""></path><path d="M 378.9 250.6 L 369.5 250.6 L 369.5 267.8" id="55,25" style=""></path><path d="M 388.3 256.0 L 382.0 256.0 L 382.0 267.8" id="54,26" style=""></path><path d="M 388.3 256.0 L 394.5 256.0 L 394.5 267.8" id="54,27" style=""></path><path d="M 413.3 176.5 L 407.0 176.5 L 407.0 267.8" id="58,28" style=""></path><path d="M 413.3 176.5 L 419.5 176.5 L 419.5 267.8" id="58,29" style=""></path><path d="M 438.2 198.3 L 432.0 198.3 L 432.0 267.8" id="59,30" style=""></path><path d="M 438.2 198.3 L 444.5 198.3 L 444.5 267.8" id="59,31" style=""></path><path d="M 463.2 233.2 L 457.0 233.2 L 457.0 267.8" id="63,32" style=""></path><path d="M 463.2 233.2 L 469.5 233.2 L 469.5 267.8" id="63,33" style=""></path><path d="M 327.0 56.0 L 482.0 56.0 L 482.0 267.8" id="68,34" style=""></path><path d="M 66.5 233.0 L 75.9 233.0 L 75.9 248.5" id="36,35" style=""></path><path d="M 83.7 224.3 L 66.5 224.3 L 66.5 233.0" id="38,36" style=""></path><path d="M 83.7 224.3 L 100.9 224.3 L 100.9 237.4" id="38,37" style=""></path><path d="M 101.7 172.2 L 83.7 172.2 L 83.7 224.3" id="39,38" style=""></path><path d="M 172.0 68.7 L 101.7 68.7 L 101.7 172.2" id="67,39" style=""></path><path d="M 147.8 193.9 L 138.4 193.9 L 138.4 240.2" id="41,40" style=""></path><path d="M 166.5 127.4 L 147.8 127.4 L 147.8 193.9" id="44,41" style=""></path><path d="M 185.2 150.5 L 175.9 150.5 L 175.9 236.1" id="43,42" style=""></path><path d="M 166.5 127.4 L 185.2 127.4 L 185.2 150.5" id="44,43" style=""></path><path d="M 242.3 94.5 L 166.5 94.5 L 166.5 127.4" id="66,44" style=""></path><path d="M 234.4 119.7 L 213.4 119.7 L 213.4 200.4" id="49,45" style=""></path><path d="M 241.5 209.6 L 250.8 209.6 L 250.8 253.9" id="47,46" style=""></path><path d="M 255.5 134.9 L 241.5 134.9 L 241.5 209.6" id="48,47" style=""></path><path d="M 234.4 119.7 L 255.5 119.7 L 255.5 134.9" id="49,48" style=""></path><path d="M 318.2 97.3 L 234.4 97.3 L 234.4 119.7" id="65,49" style=""></path><path d="M 297.7 234.0 L 288.3 234.0 L 288.3 235.6" id="51,50" style=""></path><path d="M 340.6 131.1 L 297.7 131.1 L 297.7 234.0" id="62,51" style=""></path><path d="M 347.7 251.4 L 338.3 251.4 L 338.3 263.0" id="53,52" style=""></path><path d="M 363.3 214.7 L 347.7 214.7 L 347.7 251.4" id="56,53" style=""></path><path d="M 378.9 250.6 L 388.3 250.6 L 388.3 256.0" id="55,54" style=""></path><path d="M 363.3 214.7 L 378.9 214.7 L 378.9 250.6" id="56,55" style=""></path><path d="M 341.4 185.2 L 363.3 185.2 L 363.3 214.7" id="57,56" style=""></path><path d="M 383.6 173.7 L 341.4 173.7 L 341.4 185.2" id="61,57" style=""></path><path d="M 425.8 175.2 L 413.3 175.2 L 413.3 176.5" id="60,58" style=""></path><path d="M 425.8 175.2 L 438.2 175.2 L 438.2 198.3" id="60,59" style=""></path><path d="M 383.6 173.7 L 425.8 173.7 L 425.8 175.2" id="61,60" style=""></path><path d="M 340.6 131.1 L 383.6 131.1 L 383.6 173.7" id="62,61" style=""></path><path d="M 401.9 130.8 L 340.6 130.8 L 340.6 131.1" id="64,62" style=""></path><path d="M 401.9 130.8 L 463.2 130.8 L 463.2 233.2" id="64,63" style=""></path><path d="M 318.2 97.3 L 401.9 97.3 L 401.9 130.8" id="65,64" style=""></path><path d="M 242.3 94.5 L 318.2 94.5 L 318.2 97.3" id="66,65" style=""></path><path d="M 172.0 68.7 L 242.3 68.7 L 242.3 94.5" id="67,66" style=""></path><path d="M 327.0 56.0 L 172.0 56.0 L 172.0 68.7" id="68,67" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(57.179,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(69.6731,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(82.1672,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(94.6614,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(107.155,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(119.65,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(132.144,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(144.638,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(157.132,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(169.626,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(182.12,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(194.614,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r34</text></g><g class="toytree-TipLabel" transform="translate(207.108,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(219.603,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r33</text></g><g class="toytree-TipLabel" transform="translate(232.097,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r32</text></g><g class="toytree-TipLabel" transform="translate(244.591,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(257.085,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(269.579,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(282.073,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(294.567,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r30</text></g><g class="toytree-TipLabel" transform="translate(307.061,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(319.555,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(332.05,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r28</text></g><g class="toytree-TipLabel" transform="translate(344.544,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(357.038,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(369.532,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(382.026,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(394.52,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r29</text></g><g class="toytree-TipLabel" transform="translate(407.014,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(419.508,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(432.002,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(444.497,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r31</text></g><g class="toytree-TipLabel" transform="translate(456.991,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(469.485,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(481.979,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g></g></g><g class="toytree-Annotation-Markers" id="t0c36b0c3548a4ef5ab5d19a561ffa25d" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Mark-0" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(57.179,267.759)"><circle r="4.5"></circle></g><g id="Mark-1" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(69.6731,267.759)"><circle r="4.5"></circle></g><g id="Mark-2" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(82.1672,267.759)"><circle r="4.5"></circle></g><g id="Mark-3" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(94.6614,267.759)"><circle r="4.5"></circle></g><g id="Mark-4" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(107.155,267.759)"><circle r="4.5"></circle></g><g id="Mark-5" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(119.65,267.759)"><circle r="4.5"></circle></g><g id="Mark-6" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(132.144,267.759)"><circle r="4.5"></circle></g><g id="Mark-7" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(144.638,267.759)"><circle r="4.5"></circle></g><g id="Mark-8" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(157.132,267.759)"><circle r="4.5"></circle></g><g id="Mark-9" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(169.626,267.759)"><circle r="4.5"></circle></g><g id="Mark-10" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(182.12,267.759)"><circle r="4.5"></circle></g><g id="Mark-11" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(194.614,267.759)"><circle r="4.5"></circle></g><g id="Mark-12" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(207.108,267.759)"><circle r="4.5"></circle></g><g id="Mark-13" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(219.603,267.759)"><circle r="4.5"></circle></g><g id="Mark-14" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(232.097,267.759)"><circle r="4.5"></circle></g><g id="Mark-15" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(244.591,267.759)"><circle r="4.5"></circle></g><g id="Mark-16" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(257.085,267.759)"><circle r="4.5"></circle></g><g id="Mark-17" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(269.579,267.759)"><circle r="4.5"></circle></g><g id="Mark-18" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(282.073,267.759)"><circle r="4.5"></circle></g><g id="Mark-19" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(294.567,267.759)"><circle r="4.5"></circle></g><g id="Mark-20" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(307.061,267.759)"><circle r="4.5"></circle></g><g id="Mark-21" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(319.555,267.759)"><circle r="4.5"></circle></g><g id="Mark-22" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(332.05,267.759)"><circle r="4.5"></circle></g><g id="Mark-23" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(344.544,267.759)"><circle r="4.5"></circle></g><g id="Mark-24" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(357.038,267.759)"><circle r="4.5"></circle></g><g id="Mark-25" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(369.532,267.759)"><circle r="4.5"></circle></g><g id="Mark-26" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(382.026,267.759)"><circle r="4.5"></circle></g><g id="Mark-27" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(394.52,267.759)"><circle r="4.5"></circle></g><g id="Mark-28" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(407.014,267.759)"><circle r="4.5"></circle></g><g id="Mark-29" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(419.508,267.759)"><circle r="4.5"></circle></g><g id="Mark-30" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(432.002,267.759)"><circle r="4.5"></circle></g><g id="Mark-31" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(444.497,267.759)"><circle r="4.5"></circle></g><g id="Mark-32" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(456.991,267.759)"><circle r="4.5"></circle></g><g id="Mark-33" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(469.485,267.759)"><circle r="4.5"></circle></g><g id="Mark-34" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(481.979,267.759)"><circle r="4.5"></circle></g><g id="Mark-35" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(75.9202,248.533)"><circle r="4.5"></circle></g><g id="Mark-36" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(66.5496,233.035)"><circle r="4.5"></circle></g><g id="Mark-37" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(100.908,237.446)"><circle r="4.5"></circle></g><g id="Mark-38" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(83.729,224.343)"><circle r="4.5"></circle></g><g id="Mark-39" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(101.689,172.175)"><circle r="4.5"></circle></g><g id="Mark-40" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(138.391,240.203)"><circle r="4.5"></circle></g><g id="Mark-41" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(147.761,193.855)"><circle r="4.5"></circle></g><g id="Mark-42" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(175.873,236.058)"><circle r="4.5"></circle></g><g id="Mark-43" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(185.244,150.495)"><circle r="4.5"></circle></g><g id="Mark-44" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(166.503,127.393)"><circle r="4.5"></circle></g><g id="Mark-45" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(213.355,200.398)"><circle r="4.5"></circle></g><g id="Mark-46" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(250.838,253.871)"><circle r="4.5"></circle></g><g id="Mark-47" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(241.467,209.635)"><circle r="4.5"></circle></g><g id="Mark-48" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(255.523,134.94)"><circle r="4.5"></circle></g><g id="Mark-49" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(234.439,119.739)"><circle r="4.5"></circle></g><g id="Mark-50" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(288.32,235.647)"><circle r="4.5"></circle></g><g id="Mark-51" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(297.691,233.993)"><circle r="4.5"></circle></g><g id="Mark-52" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(338.297,262.986)"><circle r="4.5"></circle></g><g id="Mark-53" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(347.667,251.373)"><circle r="4.5"></circle></g><g id="Mark-54" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(388.273,255.981)"><circle r="4.5"></circle></g><g id="Mark-55" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(378.902,250.626)"><circle r="4.5"></circle></g><g id="Mark-56" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(363.285,214.732)"><circle r="4.5"></circle></g><g id="Mark-57" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(341.42,185.243)"><circle r="4.5"></circle></g><g id="Mark-58" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(413.261,176.534)"><circle r="4.5"></circle></g><g id="Mark-59" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(438.25,198.337)"><circle r="4.5"></circle></g><g id="Mark-60" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(425.755,175.191)"><circle r="4.5"></circle></g><g id="Mark-61" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(383.588,173.661)"><circle r="4.5"></circle></g><g id="Mark-62" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(340.639,131.083)"><circle r="4.5"></circle></g><g id="Mark-63" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(463.238,233.225)"><circle r="4.5"></circle></g><g id="Mark-64" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(401.938,130.82)"><circle r="4.5"></circle></g><g id="Mark-65" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(318.189,97.301)"><circle r="4.5"></circle></g><g id="Mark-66" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(242.346,94.5159)"><circle r="4.5"></circle></g><g id="Mark-67" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(172.017,68.7125)"><circle r="4.5"></circle></g><g id="Mark-68" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(326.998,55.9817)"><circle r="4.5"></circle></g></g><g id="te76ea82fbb904bccb794152bc90d9ea9" class="toytree-Annotation-Legend" transform="translate(514.2319187405598,143.4702402951231)"><g transform="translate(5.0,7.199999999999999)" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,7.199999999999999)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">A</text></g><g transform="translate(5.0,29.599999999999998)" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,29.599999999999998)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">B</text></g><g transform="translate(5.0,52.0)" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,52.0)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">C</text></g><g transform="translate(12.957,-15.2)"><text x="-23.01" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">state_er</text></g></g></g><g transform="translate(300.0,42.0)"><text x="-140.42" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">3-state trait simulated under the ER model</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t81e38ad8426b4b18bbbe467d65261e70";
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
        })(modules["toyplot.coordinates.Axis"],"t2fe67b5a76f4444dad28aa7b0254f046",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0847353088512004, "min": -0.45672331470796784}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Example: 3-state ARD model with root prior

The ARD example below specifies every transition rate. The entered matrix is directional: A→B has rate 2.0, while B→A has rate 1.0. With `rate_scalar=1.0`, these are direct per-Myr rates. The total exit rate from A is 2.5, giving a mean waiting time of 0.4 Myr. Given that a change out of A occurs, its destination is B with probability 2.0/2.5 = 0.8 and C with probability 0.5/2.5 = 0.2. Those are **next-event destination probabilities**, distinct from the branch endpoint probabilities calculated above.

The diagonal of $Q$ is reconstructed from the exits. The exit rates from B and C are 2.2 and 1.1 per Myr, respectively, so their mean waiting times also differ. Compared with ER, this model can change both how long a lineage remains in a state and which state it visits next.

The vector `[0.5, 0.3, 0.2]` controls **only the initial root draw**. It does not set stationary frequencies or multiply the entries of $Q$. Stationary frequencies are determined by $Q$ itself.


```python
# define a rate matrix (invalid matrices will raise error)
rates = np.array([
    [0.0, 2.0, 0.5],
    [1.0, 0.0, 1.2],
    [0.8, 0.3, 0.0],
])

# define root state probabilities for each state
root_prior = np.array([0.5, 0.3, 0.2])

# simulate data under the ARD model
states_ard = tree.pcm.simulate_discrete_trait(
    nstates=3,
    model="ARD",
    relative_rates=rates,
    rate_scalar=1.0,
    root_prior=root_prior,
    state_labels=["A", "B", "C"],
    name="state_ard",
    inplace=True,
    seed=11,
)

# draw the traits on the tree
canvas, axes, mark = tree.draw(
    layout="d",
    width=600, height=350,
    tip_labels_style={"font-size": 10},
    label="Directional ARD evolution",
)

# draw node markers for the ARD simulated trait
mark_ard = tree.annotate.add_node_markers(axes, size=9, color="state_ard", mask=False)

# draw a legend for node colors
mark_legend = tree.annotate.add_legend_from_annotation_marker(axes, mark_ard)
```


<div class="toyplot" id="tdc5ab17139ef44299752fae8a4ea0bc6" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="600.0px" height="350.0px" viewBox="0 0 600.0 350.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t6662986187634974a85b5a6859730db7"><g class="toyplot-coordinates-Cartesian" id="tbef28f8b6a674cf3941fbe9b388fe643"><clipPath id="ta40ad4b4a9ce4bceb955ac759576412a"><rect x="35.0" y="35.0" width="530.0" height="280.0"></rect></clipPath><g clip-path="url(#ta40ad4b4a9ce4bceb955ac759576412a)"><g class="toytree-mark-Toytree" id="tae21838a4cf84b1e9033c2864eb0d874"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 65.2 235.4 L 56.0 235.4 L 56.0 270.6" id="36,0" style=""></path><path d="M 74.5 251.1 L 68.3 251.1 L 68.3 270.6" id="35,1" style=""></path><path d="M 74.5 251.1 L 80.7 251.1 L 80.7 270.6" id="35,2" style=""></path><path d="M 99.2 239.9 L 93.0 239.9 L 93.0 270.6" id="37,3" style=""></path><path d="M 99.2 239.9 L 105.4 239.9 L 105.4 270.6" id="37,4" style=""></path><path d="M 100.0 173.7 L 117.7 173.7 L 117.7 270.6" id="39,5" style=""></path><path d="M 136.3 242.7 L 130.1 242.7 L 130.1 270.6" id="40,6" style=""></path><path d="M 136.3 242.7 L 142.4 242.7 L 142.4 270.6" id="40,7" style=""></path><path d="M 145.5 195.7 L 154.8 195.7 L 154.8 270.6" id="41,8" style=""></path><path d="M 173.3 238.5 L 167.1 238.5 L 167.1 270.6" id="42,9" style=""></path><path d="M 173.3 238.5 L 179.5 238.5 L 179.5 270.6" id="42,10" style=""></path><path d="M 182.6 151.8 L 191.8 151.8 L 191.8 270.6" id="43,11" style=""></path><path d="M 210.4 202.4 L 204.2 202.4 L 204.2 270.6" id="45,12" style=""></path><path d="M 210.4 202.4 L 216.5 202.4 L 216.5 270.6" id="45,13" style=""></path><path d="M 238.2 211.7 L 228.9 211.7 L 228.9 270.6" id="47,14" style=""></path><path d="M 247.4 256.5 L 241.2 256.5 L 241.2 270.6" id="46,15" style=""></path><path d="M 247.4 256.5 L 253.6 256.5 L 253.6 270.6" id="46,16" style=""></path><path d="M 252.0 136.0 L 265.9 136.0 L 265.9 270.6" id="48,17" style=""></path><path d="M 284.5 238.1 L 278.3 238.1 L 278.3 270.6" id="50,18" style=""></path><path d="M 284.5 238.1 L 290.6 238.1 L 290.6 270.6" id="50,19" style=""></path><path d="M 293.7 236.4 L 303.0 236.4 L 303.0 270.6" id="51,20" style=""></path><path d="M 337.0 187.0 L 315.3 187.0 L 315.3 270.6" id="57,21" style=""></path><path d="M 333.9 265.8 L 327.7 265.8 L 327.7 270.6" id="52,22" style=""></path><path d="M 333.9 265.8 L 340.0 265.8 L 340.0 270.6" id="52,23" style=""></path><path d="M 343.1 254.0 L 352.4 254.0 L 352.4 270.6" id="53,24" style=""></path><path d="M 374.0 253.3 L 364.7 253.3 L 364.7 270.6" id="55,25" style=""></path><path d="M 383.3 258.7 L 377.1 258.7 L 377.1 270.6" id="54,26" style=""></path><path d="M 383.3 258.7 L 389.5 258.7 L 389.5 270.6" id="54,27" style=""></path><path d="M 408.0 178.2 L 401.8 178.2 L 401.8 270.6" id="58,28" style=""></path><path d="M 408.0 178.2 L 414.2 178.2 L 414.2 270.6" id="58,29" style=""></path><path d="M 432.7 200.3 L 426.5 200.3 L 426.5 270.6" id="59,30" style=""></path><path d="M 432.7 200.3 L 438.9 200.3 L 438.9 270.6" id="59,31" style=""></path><path d="M 457.4 235.6 L 451.2 235.6 L 451.2 270.6" id="63,32" style=""></path><path d="M 457.4 235.6 L 463.6 235.6 L 463.6 270.6" id="63,33" style=""></path><path d="M 322.7 56.0 L 475.9 56.0 L 475.9 270.6" id="68,34" style=""></path><path d="M 65.2 235.4 L 74.5 235.4 L 74.5 251.1" id="36,35" style=""></path><path d="M 82.2 226.6 L 65.2 226.6 L 65.2 235.4" id="38,36" style=""></path><path d="M 82.2 226.6 L 99.2 226.6 L 99.2 239.9" id="38,37" style=""></path><path d="M 100.0 173.7 L 82.2 173.7 L 82.2 226.6" id="39,38" style=""></path><path d="M 169.5 68.9 L 100.0 68.9 L 100.0 173.7" id="67,39" style=""></path><path d="M 145.5 195.7 L 136.3 195.7 L 136.3 242.7" id="41,40" style=""></path><path d="M 164.0 128.4 L 145.5 128.4 L 145.5 195.7" id="44,41" style=""></path><path d="M 182.6 151.8 L 173.3 151.8 L 173.3 238.5" id="43,42" style=""></path><path d="M 164.0 128.4 L 182.6 128.4 L 182.6 151.8" id="44,43" style=""></path><path d="M 239.0 95.0 L 164.0 95.0 L 164.0 128.4" id="66,44" style=""></path><path d="M 231.2 120.6 L 210.4 120.6 L 210.4 202.4" id="49,45" style=""></path><path d="M 238.2 211.7 L 247.4 211.7 L 247.4 256.5" id="47,46" style=""></path><path d="M 252.0 136.0 L 238.2 136.0 L 238.2 211.7" id="48,47" style=""></path><path d="M 231.2 120.6 L 252.0 120.6 L 252.0 136.0" id="49,48" style=""></path><path d="M 314.0 97.9 L 231.2 97.9 L 231.2 120.6" id="65,49" style=""></path><path d="M 293.7 236.4 L 284.5 236.4 L 284.5 238.1" id="51,50" style=""></path><path d="M 336.2 132.1 L 293.7 132.1 L 293.7 236.4" id="62,51" style=""></path><path d="M 343.1 254.0 L 333.9 254.0 L 333.9 265.8" id="53,52" style=""></path><path d="M 358.6 216.9 L 343.1 216.9 L 343.1 254.0" id="56,53" style=""></path><path d="M 374.0 253.3 L 383.3 253.3 L 383.3 258.7" id="55,54" style=""></path><path d="M 358.6 216.9 L 374.0 216.9 L 374.0 253.3" id="56,55" style=""></path><path d="M 337.0 187.0 L 358.6 187.0 L 358.6 216.9" id="57,56" style=""></path><path d="M 378.6 175.3 L 337.0 175.3 L 337.0 187.0" id="61,57" style=""></path><path d="M 420.3 176.8 L 408.0 176.8 L 408.0 178.2" id="60,58" style=""></path><path d="M 420.3 176.8 L 432.7 176.8 L 432.7 200.3" id="60,59" style=""></path><path d="M 378.6 175.3 L 420.3 175.3 L 420.3 176.8" id="61,60" style=""></path><path d="M 336.2 132.1 L 378.6 132.1 L 378.6 175.3" id="62,61" style=""></path><path d="M 396.8 131.8 L 336.2 131.8 L 336.2 132.1" id="64,62" style=""></path><path d="M 396.8 131.8 L 457.4 131.8 L 457.4 235.6" id="64,63" style=""></path><path d="M 314.0 97.9 L 396.8 97.9 L 396.8 131.8" id="65,64" style=""></path><path d="M 239.0 95.0 L 314.0 95.0 L 314.0 97.9" id="66,65" style=""></path><path d="M 169.5 68.9 L 239.0 68.9 L 239.0 95.0" id="67,66" style=""></path><path d="M 322.7 56.0 L 169.5 56.0 L 169.5 68.9" id="68,67" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(55.9791,270.622)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(68.3299,270.622)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(80.6807,270.622)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(93.0316,270.622)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(105.382,270.622)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(117.733,270.622)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(130.084,270.622)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(142.435,270.622)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(154.786,270.622)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(167.137,270.622)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(179.487,270.622)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(191.838,270.622)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r34</text></g><g class="toytree-TipLabel" transform="translate(204.189,270.622)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(216.54,270.622)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r33</text></g><g class="toytree-TipLabel" transform="translate(228.891,270.622)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r32</text></g><g class="toytree-TipLabel" transform="translate(241.241,270.622)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(253.592,270.622)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(265.943,270.622)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(278.294,270.622)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(290.645,270.622)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r30</text></g><g class="toytree-TipLabel" transform="translate(302.996,270.622)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(315.346,270.622)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(327.697,270.622)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r28</text></g><g class="toytree-TipLabel" transform="translate(340.048,270.622)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(352.399,270.622)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(364.75,270.622)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(377.101,270.622)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(389.451,270.622)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r29</text></g><g class="toytree-TipLabel" transform="translate(401.802,270.622)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(414.153,270.622)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(426.504,270.622)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(438.855,270.622)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r31</text></g><g class="toytree-TipLabel" transform="translate(451.206,270.622)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(463.556,270.622)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(475.907,270.622)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g></g></g><g class="toytree-Annotation-Markers" id="tfaa8924f40ff4a579e565b51fec8ab8f" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Mark-0" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(55.9791,270.622)"><circle r="4.5"></circle></g><g id="Mark-1" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(68.3299,270.622)"><circle r="4.5"></circle></g><g id="Mark-2" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(80.6807,270.622)"><circle r="4.5"></circle></g><g id="Mark-3" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(93.0316,270.622)"><circle r="4.5"></circle></g><g id="Mark-4" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(105.382,270.622)"><circle r="4.5"></circle></g><g id="Mark-5" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(117.733,270.622)"><circle r="4.5"></circle></g><g id="Mark-6" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(130.084,270.622)"><circle r="4.5"></circle></g><g id="Mark-7" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(142.435,270.622)"><circle r="4.5"></circle></g><g id="Mark-8" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(154.786,270.622)"><circle r="4.5"></circle></g><g id="Mark-9" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(167.137,270.622)"><circle r="4.5"></circle></g><g id="Mark-10" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(179.487,270.622)"><circle r="4.5"></circle></g><g id="Mark-11" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(191.838,270.622)"><circle r="4.5"></circle></g><g id="Mark-12" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(204.189,270.622)"><circle r="4.5"></circle></g><g id="Mark-13" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(216.54,270.622)"><circle r="4.5"></circle></g><g id="Mark-14" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(228.891,270.622)"><circle r="4.5"></circle></g><g id="Mark-15" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(241.241,270.622)"><circle r="4.5"></circle></g><g id="Mark-16" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(253.592,270.622)"><circle r="4.5"></circle></g><g id="Mark-17" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(265.943,270.622)"><circle r="4.5"></circle></g><g id="Mark-18" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(278.294,270.622)"><circle r="4.5"></circle></g><g id="Mark-19" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(290.645,270.622)"><circle r="4.5"></circle></g><g id="Mark-20" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(302.996,270.622)"><circle r="4.5"></circle></g><g id="Mark-21" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(315.346,270.622)"><circle r="4.5"></circle></g><g id="Mark-22" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(327.697,270.622)"><circle r="4.5"></circle></g><g id="Mark-23" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(340.048,270.622)"><circle r="4.5"></circle></g><g id="Mark-24" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(352.399,270.622)"><circle r="4.5"></circle></g><g id="Mark-25" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(364.75,270.622)"><circle r="4.5"></circle></g><g id="Mark-26" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(377.101,270.622)"><circle r="4.5"></circle></g><g id="Mark-27" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(389.451,270.622)"><circle r="4.5"></circle></g><g id="Mark-28" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(401.802,270.622)"><circle r="4.5"></circle></g><g id="Mark-29" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(414.153,270.622)"><circle r="4.5"></circle></g><g id="Mark-30" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(426.504,270.622)"><circle r="4.5"></circle></g><g id="Mark-31" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(438.855,270.622)"><circle r="4.5"></circle></g><g id="Mark-32" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(451.206,270.622)"><circle r="4.5"></circle></g><g id="Mark-33" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(463.556,270.622)"><circle r="4.5"></circle></g><g id="Mark-34" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(475.907,270.622)"><circle r="4.5"></circle></g><g id="Mark-35" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(74.5053,251.137)"><circle r="4.5"></circle></g><g id="Mark-36" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(65.2422,235.43)"><circle r="4.5"></circle></g><g id="Mark-37" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(99.207,239.9)"><circle r="4.5"></circle></g><g id="Mark-38" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(82.2246,226.62)"><circle r="4.5"></circle></g><g id="Mark-39" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(99.9789,173.748)"><circle r="4.5"></circle></g><g id="Mark-40" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(136.259,242.694)"><circle r="4.5"></circle></g><g id="Mark-41" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(145.523,195.721)"><circle r="4.5"></circle></g><g id="Mark-42" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(173.312,238.493)"><circle r="4.5"></circle></g><g id="Mark-43" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(182.575,151.775)"><circle r="4.5"></circle></g><g id="Mark-44" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(164.049,128.36)"><circle r="4.5"></circle></g><g id="Mark-45" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(210.364,202.351)"><circle r="4.5"></circle></g><g id="Mark-46" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(247.417,256.547)"><circle r="4.5"></circle></g><g id="Mark-47" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(238.154,211.713)"><circle r="4.5"></circle></g><g id="Mark-48" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(252.048,136.01)"><circle r="4.5"></circle></g><g id="Mark-49" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(231.206,120.603)"><circle r="4.5"></circle></g><g id="Mark-50" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(284.469,238.076)"><circle r="4.5"></circle></g><g id="Mark-51" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(293.732,236.401)"><circle r="4.5"></circle></g><g id="Mark-52" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(333.873,265.785)"><circle r="4.5"></circle></g><g id="Mark-53" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(343.136,254.015)"><circle r="4.5"></circle></g><g id="Mark-54" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(383.276,258.685)"><circle r="4.5"></circle></g><g id="Mark-55" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(374.013,253.258)"><circle r="4.5"></circle></g><g id="Mark-56" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(358.574,216.88)"><circle r="4.5"></circle></g><g id="Mark-57" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(336.96,186.992)"><circle r="4.5"></circle></g><g id="Mark-58" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(407.978,178.166)"><circle r="4.5"></circle></g><g id="Mark-59" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(432.679,200.263)"><circle r="4.5"></circle></g><g id="Mark-60" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(420.328,176.805)"><circle r="4.5"></circle></g><g id="Mark-61" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(378.644,175.254)"><circle r="4.5"></circle></g><g id="Mark-62" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(336.188,132.101)"><circle r="4.5"></circle></g><g id="Mark-63" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(457.381,235.622)"><circle r="4.5"></circle></g><g id="Mark-64" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(396.785,131.834)"><circle r="4.5"></circle></g><g id="Mark-65" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(313.996,97.8626)"><circle r="4.5"></circle></g><g id="Mark-66" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0" transform="translate(239.022,95.0399)"><circle r="4.5"></circle></g><g id="Mark-67" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(169.501,68.888)"><circle r="4.5"></circle></g><g id="Mark-68" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(322.704,55.9853)"><circle r="4.5"></circle></g></g><g id="te7a5436f7b114c55a87aa8001678a355" class="toytree-Annotation-Legend" transform="translate(510.62616576192465,144.90370157143468)"><g transform="translate(5.0,7.199999999999999)" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,7.199999999999999)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">A</text></g><g transform="translate(5.0,29.599999999999998)" style="fill:rgb(100.0%,100.0%,74.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,29.599999999999998)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">B</text></g><g transform="translate(5.0,52.0)" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,52.0)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">C</text></g><g transform="translate(12.957,-15.2)"><text x="-26.676" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">state_ard</text></g></g></g><g transform="translate(300.0,42.0)"><text x="-86.34500000000001" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Directional ARD evolution</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


## Keep state identities with the data

The returned Series carries the complete state order as metadata, including
states that happen not to appear in a simulation. With `inplace=True`, the same
labels are stored once under `tree.feature_metadata[feature_name]`. Passing the
Series to `set_node_data`, or fetching a feature with `get_node_data`, preserves
that information. The CTMC fitter can therefore discover the order without
requiring you to enter `state_labels` again, and categorical drawings can retain
a consistent color for each state.

Keep the Series when transferring observations: converting it to a plain
array or dictionary discards its metadata. For empirical imports you can
supply `metadata={"state_labels": (...)}` through the data setters; see
[feature metadata](core-data.md#feature-metadata). Copies and native binary
transport preserve labels; Newick/NHX text export does not yet carry them.


## Applications

Now that you've simulated discrete data, what should you do with it?

- [Fit discrete CTMC models](pcm-fit-discrete.md) to estimate rates and compare ER, SYM, and ARD. That page also uses irreversible evolution to explore Dollo's law.
- [Reconstruct ancestral states](pcm-asr-discrete-ctmc.md) from the tips, then compare the estimates with the internal states retained by your simulation. Supply only tip observations for this exercise, so the known ancestors remain a reference for checking accuracy.
- [Sample stochastic maps](pcm-stochastic-mapping.md) when you want complete branch histories conditional on observations and a fitted model, including changes that leave the same state at both endpoints.
- Explore [correlated binary traits](pcm-fit-discrete-correlated.md) with `simulate_discrete_correlated_trait`, or [hidden rate regimes](pcm-fit-discrete-hidden.md) with `simulate_discrete_hidden_trait`. These pages pair their generative methods with fitting and reconstruction examples.

## Validation

This simulator is rigorously tested at three complementary levels: the mathematical model, the complete process of drawing states on a tree, and its use with downstream inference methods. The checks include independent analytic expectations, so agreement does not depend only on the simulator and fitter sharing the same calculations.

- **The specified CTMC is constructed correctly.** Tests check explicit rate matrices, known stationary distributions, ER/SYM constraints, and the separation of root probabilities from transition rates. They also check state-label order, reproducibility, invalid inputs, and the returned or stored observations.
- **Complete simulations reproduce independent probability laws.** A [recorded analytic study](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_simulation/results-discrete-analytic.json) checks **100,000 complete tree simulations** against independently derived ER, SYM, and ARD probabilities. For each small tree, it enumerates every possible combination of states at the root, internal nodes, and tips. This checks the entire root-to-tip simulation path, including the frequencies of a nonuniform root prior and the dependence among descendants caused by shared ancestry. Separate node and node-pair comparisons make the checks sensitive to errors that could be hidden among rare combinations.
- **Evolutionary boundaries behave as expected.** The study includes asymmetric trees, a polytomy, custom state order, zero-length branches, and long branches approaching stationary probabilities. A directional ARD model checks unequal forward and backward rates; a three-state irreversible model checks one-way transitions and an absorbing state. Additional tests confirm that zero rates preserve the root state throughout the tree and that reciprocal changes to branch and rate units preserve simulations.

All **1,474 probability comparisons** in the analytic study passed. Their tolerances are derived from the exact sampling distribution and account for the number of comparisons; they are not selected after seeing the results. The largest observed discrepancy was less than 0.01 in absolute probability. These checks establish that the framework reliably samples the specified node-state distribution across the tested models and tree structures. They concern the states produced by this method; complete event histories within branches are generated by the separate stochastic-mapping method.

As a complementary check of practical use, the [confirmation study](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_simulation/results-confirmation.json) simulates and refits two-state ER and ARD characters on **100 independent 128-tip trees**. The entered state order is preserved in every replicate, and both models pass the predeclared median-rate recovery checks. This supports using simulated traits with the fitting methods linked above, while the independent probability tests directly establish the correctness of the generative process.

The [simulator regression tests](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/tests/pcm/test_sim_discrete.py) and [independent analytic tests](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/tests/pcm/test_sim_discrete_analytic.py) retain these checks as protection against future changes.


## References

- Lewis, P. O. (2001). [A likelihood approach to estimating phylogeny from discrete morphological character data](https://pubmed.ncbi.nlm.nih.gov/12116640/). *Systematic Biology*, 50, 913–925. Discrete-character Markov modeling; its phylogeny-estimation context differs from simulating on a supplied tree here.
