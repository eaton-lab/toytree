<div class="nb-md-page-hook" aria-hidden="true"></div>

# Simulate PGLM responses

`simulate_pglm_trait` generates a response from supplied predictors while allowing relatives to share unmeasured influences. Use it for questions involving binary occurrence, species counts, positive measurements, or proportions, where a Gaussian response can be inappropriate. For example, we can ask how a count analysis behaves when a measured ecological predictor explains some variation but related species also share an unobserved tendency toward higher counts.

This page develops a Poisson example, then shows how to generate binary observations, overdispersed counts, positive measurements, and proportions. The [simulation overview](pcm-simulate-traits.md) helps choose a generator; [PGLS simulation](pcm-simulate-pgls.md) covers Gaussian responses. Phylogenetic regression and the covariance transformation have roots in [Grafen (1989) and Pagel (1999)](#references). The precise latent observation model used by this simulator is described below.


```python
import numpy as np
import pandas as pd
import toyplot
import toytree

# Use the same dated tree as the continuous and discrete examples.
tree = toytree.rtree.birth_death_conditioned_tree(
    ntips=35,
    crown_age=3,
    seed=321,
)

# Minimal example: an intercept-only binary response using the defaults.
# expit(0) = 0.5 before adding the default phylogenetic latent variation.
binary = tree.pcm.simulate_pglm_trait(
    formula="present ~ 1",
    betas={"Intercept": 0.0},
    seed=123,
)
binary.head()
```




    name
    r19    0
    r16    1
    r0     1
    r21    0
    r22    0
    Name: present, dtype: int64



## From predictors to observations

A PGLM simulation has three steps. First, the supplied predictors and regression coefficients define a linear predictor. Second, phylogenetic Gaussian variation is added. Third, an observation is sampled after translating that latent value to the response scale:

$$
\eta=X\beta+\epsilon,\qquad \epsilon\sim N(0,\sigma^2 V_\lambda),
\qquad \mu=g^{-1}(\eta),\qquad Y\mid\mu\sim\text{chosen family}.
$$

Here, $X\beta$ describes measured influences, and $\epsilon$ represents additional variation shared through ancestry. The **link** $g$ connects the mean response to the latent scale. A log link gives $\mu=e^\eta$, ensuring positive means. A logit link gives $\mu=1/(1+e^{-\eta})$, ensuring means between zero and one.

The **family** determines what can be observed and how observations vary around their conditional means. With a Poisson family, a species with $\mu=2.4$ produces an integer count, which might be 0, 2, 5, or another nonnegative integer. Its latent value $\eta$, conditional mean $\mu$, and observed count $Y$ are three different quantities.

There are consequently two sources of randomness: Gaussian variation in $\eta$ and sampling of $Y$ given $\mu$. Setting `sigma2=0` removes the first source. It does **not** remove observation sampling.

## Parameters and returned data

### Formula and coefficients

`formula` specifies the response name and predictors, using Patsy syntax such as `"count ~ size + habitat"`. The response name labels the generated output; no observed response column is needed. `betas` supplies one coefficient for every expanded design column, including `"Intercept"` unless the formula removes it.

For a categorical predictor, use its expanded name, for example `"habitat[T.open]"`. That coefficient is the difference from the reference category on the link scale. The examples below set the category order explicitly so the reference is known. Predictor values can come from tip features on the tree or a `data` table; supplied table columns override matching tree features. Tables align by tip identity, and formula-based filtering drops rows with missing predictors. Returned observations use the retained tip names as their index.

### Phylogenetic variation

`lambda_` scales shared latent covariance while preserving the individual tip variances. At zero the latent deviations are independent; at one they have BM shared-path covariance. Values must lie in the tree's valid interval. This is **Pagel's covariance lambda**, not the smoothing parameter used by penalized-likelihood dating.

`sigma2` is the nonnegative Gaussian variance scale on a working copy of the tree normalized to root height one. For an ultrametric tree, each tip's latent variance is therefore `sigma2`; non-ultrametric tips can have different variances. Uniformly changing branch units leaves this simulation distribution unchanged. The latent process begins at a fixed zero root residual, so the intercept belongs to $X\beta$, rather than being a randomly sampled root value.

### Family, link, and dispersion

| `family` | `link` | Observations | Conditional variance |
| --- | --- | --- | --- |
| `binomial` or `bernoulli` | `logit` | One 0/1 observation per species | $\mu(1-\mu)$ |
| `poisson` | `log` | Nonnegative integer count | $\mu$ |
| `negative_binomial` | `log` | Overdispersed integer count | $\mu+\alpha\mu^2$ |
| `gamma` | `log` or `inverse` | Positive continuous measurement | $d\mu^2$ |
| `beta` | `logit` | Continuous proportion in $(0,1)$ | $\mu(1-\mu)/(1+\phi)$ |

Supply the additional positive parameters with `family_params={"alpha": ...}`, `{"dispersion": ...}`, or `{"phi": ...}`. Larger negative-binomial `alpha` and Gamma `dispersion` increase conditional variation. Larger Beta `phi` decreases it. These describe observation variation, separately from latent `sigma2`.

The default return is a response Series. `return_latent=True` instead returns a DataFrame with the response, `eta`, and `mu`, which is useful for inspecting known simulation truth. Results are not automatically stored on the tree. Repeating an integer `seed` with the same inputs reproduces a realization; a supplied NumPy `Generator` advances between calls, and `SeedSequence` is also accepted.

## Example: species counts with shared ancestry

Imagine recording the number of resource types used by each species. We generate a centered continuous predictor, called `size`, and a categorical `habitat` predictor. Their values are supplied inputs to the response model. Simulating them on the same phylogeny gives a more useful comparative example than independently drawing every species' predictors.

The size coefficient is 0.5 under a log link: increasing size by one unit multiplies the conditional expected count by $e^{0.5}\approx1.65$, with habitat and the latent deviation held fixed. The open-habitat coefficient is −0.4 relative to closed habitat, multiplying the mean by $e^{-0.4}\approx0.67$. The intercept 0.8 corresponds to $e^{0.8}\approx2.23$ resources for size zero, closed habitat, and zero latent deviation.


```python
# Generate and store the predictors so we can annotate them on the tree.
size = tree.pcm.simulate_continuous_trait(
    params=0.7,
    name="size",
    inplace=True,
    seed=456,
)
habitat = tree.pcm.simulate_discrete_trait(
    nstates=2,
    model="ER",
    state_labels=["closed", "open"],
    name="habitat",
    inplace=True,
    seed=14,
)

# Regression tables use tip names rather than numeric node indices.
predictors = pd.DataFrame(
    {
        "size": size.iloc[:tree.ntips].to_numpy(),
        "habitat": pd.Categorical(
            habitat.iloc[:tree.ntips],
            categories=["closed", "open"],
        ),
    },
    index=tree.get_tip_labels(),
)

# Retain the latent values to distinguish means from sampled counts.
poisson_sample = tree.pcm.simulate_pglm_trait(
    formula="count ~ size + habitat",
    betas={"Intercept": 0.8, "size": 0.5, "habitat[T.open]": -0.4},
    family="poisson",
    link="log",
    lambda_=0.7,
    sigma2=0.3,
    data=predictors,
    return_latent=True,
    seed=16,
)
tree.set_node_data("count", poisson_sample["count"], inplace=True);
```

Before examining a fit, draw the observations with their predictors. Node colors show size, tip tiles show habitat, and bars show observed counts. Separate keys distinguish a quantitative predictor from a categorical one. These resource counts are the simulated response, not the number of transitions in the habitat history.


```python
# Draw the predictors and count response together on the same Cartesian.
canvas, axes, mark = tree.draw(
    width=680,
    height=470,
    layout="d",
    scale_bar=True,
    tip_labels_style={"font-size": 12},
    label="Resource counts depend on size, habitat, and latent variation",
)
# A rounded, zero-centered domain keeps the quantitative key easy to read.
size_map = toyplot.color.brewer.map("BlueRed", domain_min=-4, domain_max=4)
size_mark = tree.annotate.add_node_markers(
    axes,
    color=("size", size_map),
    size=8,
    mask=False,
)
habitat_mark = tree.annotate.add_tip_tiles(
    axes,
    color="habitat",
    depth=38,
)
count_mark = tree.annotate.add_tip_bars(
    axes,
    data="count",
    depth=85,
    color="darkcyan",
    offset=48,
)

# Place one key on each height side to keep the figure legible.
size_scale = tree.annotate.add_color_scale_from_annotation_marker(
    axes,
    size_mark,
    side="height",
    ticks=[-4, -2, 0, 2, 4],
    label="Centered size",
)
habitat_legend = tree.annotate.add_legend_from_annotation_marker(
    axes,
    habitat_mark,
    side="height-",
    gap=35,
    label="Habitat",
)
count_scale = tree.annotate.add_axes_scale_bar_to_mark(
    axes,
    count_mark,
    label="Observed count",
)
```


<div class="toyplot" id="tbe46609625ca466a9308263db0c5fc8f" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="680.0px" height="470.0px" viewBox="0 0 680.0 470.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tabd2010434524524bf2a721617993fd0"><defs><linearGradient x1="0%" y1="100%" x2="0%" y2="0%" id="t52c5117e6ef648849d6396f254403938-gradient-0"><stop offset="0.0%" stop-color="rgb(2.0%,18.8%,38.0%)" stop-opacity="1.0"></stop><stop offset="0.39215686274509803%" stop-color="rgb(2.4%,19.7%,39.2%)" stop-opacity="1.0"></stop><stop offset="0.7843137254901961%" stop-color="rgb(2.8%,20.5%,40.3%)" stop-opacity="1.0"></stop><stop offset="1.1764705882352942%" stop-color="rgb(3.3%,21.3%,41.5%)" stop-opacity="1.0"></stop><stop offset="1.5686274509803921%" stop-color="rgb(3.7%,22.1%,42.7%)" stop-opacity="1.0"></stop><stop offset="1.9607843137254901%" stop-color="rgb(4.1%,23.0%,43.8%)" stop-opacity="1.0"></stop><stop offset="2.3529411764705883%" stop-color="rgb(4.5%,23.8%,45.0%)" stop-opacity="1.0"></stop><stop offset="2.7450980392156863%" stop-color="rgb(5.0%,24.6%,46.1%)" stop-opacity="1.0"></stop><stop offset="3.1372549019607843%" stop-color="rgb(5.4%,25.5%,47.3%)" stop-opacity="1.0"></stop><stop offset="3.5294117647058822%" stop-color="rgb(5.8%,26.3%,48.4%)" stop-opacity="1.0"></stop><stop offset="3.9215686274509802%" stop-color="rgb(6.3%,27.1%,49.6%)" stop-opacity="1.0"></stop><stop offset="4.313725490196078%" stop-color="rgb(6.7%,28.0%,50.7%)" stop-opacity="1.0"></stop><stop offset="4.705882352941177%" stop-color="rgb(7.1%,28.8%,51.9%)" stop-opacity="1.0"></stop><stop offset="5.098039215686274%" stop-color="rgb(7.6%,29.6%,53.0%)" stop-opacity="1.0"></stop><stop offset="5.490196078431373%" stop-color="rgb(8.0%,30.4%,54.2%)" stop-opacity="1.0"></stop><stop offset="5.88235294117647%" stop-color="rgb(8.4%,31.3%,55.3%)" stop-opacity="1.0"></stop><stop offset="6.2745098039215685%" stop-color="rgb(8.9%,32.1%,56.5%)" stop-opacity="1.0"></stop><stop offset="6.666666666666667%" stop-color="rgb(9.3%,32.9%,57.6%)" stop-opacity="1.0"></stop><stop offset="7.0588235294117645%" stop-color="rgb(9.7%,33.8%,58.8%)" stop-opacity="1.0"></stop><stop offset="7.450980392156863%" stop-color="rgb(10.1%,34.6%,60.0%)" stop-opacity="1.0"></stop><stop offset="7.8431372549019605%" stop-color="rgb(10.6%,35.4%,61.1%)" stop-opacity="1.0"></stop><stop offset="8.235294117647058%" stop-color="rgb(11.0%,36.3%,62.3%)" stop-opacity="1.0"></stop><stop offset="8.627450980392156%" stop-color="rgb(11.4%,37.1%,63.4%)" stop-opacity="1.0"></stop><stop offset="9.019607843137255%" stop-color="rgb(11.9%,37.9%,64.6%)" stop-opacity="1.0"></stop><stop offset="9.411764705882353%" stop-color="rgb(12.3%,38.8%,65.7%)" stop-opacity="1.0"></stop><stop offset="9.803921568627452%" stop-color="rgb(12.7%,39.6%,66.9%)" stop-opacity="1.0"></stop><stop offset="10.196078431372548%" stop-color="rgb(13.2%,40.3%,67.6%)" stop-opacity="1.0"></stop><stop offset="10.588235294117647%" stop-color="rgb(13.7%,41.0%,68.0%)" stop-opacity="1.0"></stop><stop offset="10.980392156862745%" stop-color="rgb(14.2%,41.7%,68.3%)" stop-opacity="1.0"></stop><stop offset="11.372549019607844%" stop-color="rgb(14.8%,42.4%,68.7%)" stop-opacity="1.0"></stop><stop offset="11.76470588235294%" stop-color="rgb(15.3%,43.1%,69.0%)" stop-opacity="1.0"></stop><stop offset="12.156862745098039%" stop-color="rgb(15.8%,43.8%,69.4%)" stop-opacity="1.0"></stop><stop offset="12.549019607843137%" stop-color="rgb(16.3%,44.5%,69.8%)" stop-opacity="1.0"></stop><stop offset="12.941176470588236%" stop-color="rgb(16.9%,45.2%,70.1%)" stop-opacity="1.0"></stop><stop offset="13.333333333333334%" stop-color="rgb(17.4%,45.9%,70.5%)" stop-opacity="1.0"></stop><stop offset="13.72549019607843%" stop-color="rgb(17.9%,46.6%,70.8%)" stop-opacity="1.0"></stop><stop offset="14.117647058823529%" stop-color="rgb(18.4%,47.3%,71.2%)" stop-opacity="1.0"></stop><stop offset="14.509803921568627%" stop-color="rgb(19.0%,48.0%,71.5%)" stop-opacity="1.0"></stop><stop offset="14.901960784313726%" stop-color="rgb(19.5%,48.7%,71.9%)" stop-opacity="1.0"></stop><stop offset="15.294117647058822%" stop-color="rgb(20.0%,49.3%,72.2%)" stop-opacity="1.0"></stop><stop offset="15.686274509803921%" stop-color="rgb(20.5%,50.0%,72.6%)" stop-opacity="1.0"></stop><stop offset="16.07843137254902%" stop-color="rgb(21.0%,50.7%,72.9%)" stop-opacity="1.0"></stop><stop offset="16.470588235294116%" stop-color="rgb(21.6%,51.4%,73.3%)" stop-opacity="1.0"></stop><stop offset="16.862745098039216%" stop-color="rgb(22.1%,52.1%,73.6%)" stop-opacity="1.0"></stop><stop offset="17.254901960784313%" stop-color="rgb(22.6%,52.8%,74.0%)" stop-opacity="1.0"></stop><stop offset="17.647058823529413%" stop-color="rgb(23.1%,53.5%,74.3%)" stop-opacity="1.0"></stop><stop offset="18.03921568627451%" stop-color="rgb(23.7%,54.2%,74.7%)" stop-opacity="1.0"></stop><stop offset="18.431372549019606%" stop-color="rgb(24.2%,54.9%,75.1%)" stop-opacity="1.0"></stop><stop offset="18.823529411764707%" stop-color="rgb(24.7%,55.6%,75.4%)" stop-opacity="1.0"></stop><stop offset="19.215686274509803%" stop-color="rgb(25.2%,56.3%,75.8%)" stop-opacity="1.0"></stop><stop offset="19.607843137254903%" stop-color="rgb(25.8%,57.0%,76.1%)" stop-opacity="1.0"></stop><stop offset="20.0%" stop-color="rgb(26.3%,57.6%,76.5%)" stop-opacity="1.0"></stop><stop offset="20.392156862745097%" stop-color="rgb(27.5%,58.4%,76.9%)" stop-opacity="1.0"></stop><stop offset="20.784313725490197%" stop-color="rgb(28.7%,59.2%,77.3%)" stop-opacity="1.0"></stop><stop offset="21.176470588235293%" stop-color="rgb(29.9%,60.0%,77.7%)" stop-opacity="1.0"></stop><stop offset="21.56862745098039%" stop-color="rgb(31.1%,60.7%,78.1%)" stop-opacity="1.0"></stop><stop offset="21.96078431372549%" stop-color="rgb(32.3%,61.5%,78.5%)" stop-opacity="1.0"></stop><stop offset="22.352941176470587%" stop-color="rgb(33.6%,62.3%,79.0%)" stop-opacity="1.0"></stop><stop offset="22.745098039215687%" stop-color="rgb(34.8%,63.0%,79.4%)" stop-opacity="1.0"></stop><stop offset="23.137254901960784%" stop-color="rgb(36.0%,63.8%,79.8%)" stop-opacity="1.0"></stop><stop offset="23.52941176470588%" stop-color="rgb(37.2%,64.6%,80.2%)" stop-opacity="1.0"></stop><stop offset="23.92156862745098%" stop-color="rgb(38.4%,65.3%,80.6%)" stop-opacity="1.0"></stop><stop offset="24.313725490196077%" stop-color="rgb(39.6%,66.1%,81.0%)" stop-opacity="1.0"></stop><stop offset="24.705882352941178%" stop-color="rgb(40.9%,66.9%,81.5%)" stop-opacity="1.0"></stop><stop offset="25.098039215686274%" stop-color="rgb(42.1%,67.6%,81.9%)" stop-opacity="1.0"></stop><stop offset="25.49019607843137%" stop-color="rgb(43.3%,68.4%,82.3%)" stop-opacity="1.0"></stop><stop offset="25.88235294117647%" stop-color="rgb(44.5%,69.2%,82.7%)" stop-opacity="1.0"></stop><stop offset="26.274509803921568%" stop-color="rgb(45.7%,70.0%,83.1%)" stop-opacity="1.0"></stop><stop offset="26.666666666666668%" stop-color="rgb(46.9%,70.7%,83.5%)" stop-opacity="1.0"></stop><stop offset="27.058823529411764%" stop-color="rgb(48.1%,71.5%,83.9%)" stop-opacity="1.0"></stop><stop offset="27.45098039215686%" stop-color="rgb(49.4%,72.3%,84.4%)" stop-opacity="1.0"></stop><stop offset="27.84313725490196%" stop-color="rgb(50.6%,73.0%,84.8%)" stop-opacity="1.0"></stop><stop offset="28.235294117647058%" stop-color="rgb(51.8%,73.8%,85.2%)" stop-opacity="1.0"></stop><stop offset="28.627450980392158%" stop-color="rgb(53.0%,74.6%,85.6%)" stop-opacity="1.0"></stop><stop offset="29.019607843137255%" stop-color="rgb(54.2%,75.3%,86.0%)" stop-opacity="1.0"></stop><stop offset="29.41176470588235%" stop-color="rgb(55.4%,76.1%,86.4%)" stop-opacity="1.0"></stop><stop offset="29.80392156862745%" stop-color="rgb(56.6%,76.9%,86.9%)" stop-opacity="1.0"></stop><stop offset="30.19607843137255%" stop-color="rgb(57.7%,77.5%,87.2%)" stop-opacity="1.0"></stop><stop offset="30.588235294117645%" stop-color="rgb(58.7%,78.0%,87.5%)" stop-opacity="1.0"></stop><stop offset="30.980392156862745%" stop-color="rgb(59.7%,78.5%,87.8%)" stop-opacity="1.0"></stop><stop offset="31.372549019607842%" stop-color="rgb(60.6%,79.0%,88.0%)" stop-opacity="1.0"></stop><stop offset="31.764705882352942%" stop-color="rgb(61.6%,79.5%,88.3%)" stop-opacity="1.0"></stop><stop offset="32.15686274509804%" stop-color="rgb(62.6%,80.0%,88.6%)" stop-opacity="1.0"></stop><stop offset="32.549019607843135%" stop-color="rgb(63.6%,80.5%,88.9%)" stop-opacity="1.0"></stop><stop offset="32.94117647058823%" stop-color="rgb(64.5%,80.9%,89.1%)" stop-opacity="1.0"></stop><stop offset="33.333333333333336%" stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0"></stop><stop offset="33.72549019607843%" stop-color="rgb(66.5%,81.9%,89.7%)" stop-opacity="1.0"></stop><stop offset="34.11764705882353%" stop-color="rgb(67.4%,82.4%,90.0%)" stop-opacity="1.0"></stop><stop offset="34.509803921568626%" stop-color="rgb(68.4%,82.9%,90.2%)" stop-opacity="1.0"></stop><stop offset="34.90196078431372%" stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0"></stop><stop offset="35.294117647058826%" stop-color="rgb(70.3%,83.9%,90.8%)" stop-opacity="1.0"></stop><stop offset="35.68627450980392%" stop-color="rgb(71.3%,84.4%,91.1%)" stop-opacity="1.0"></stop><stop offset="36.07843137254902%" stop-color="rgb(72.3%,84.9%,91.3%)" stop-opacity="1.0"></stop><stop offset="36.470588235294116%" stop-color="rgb(73.2%,85.4%,91.6%)" stop-opacity="1.0"></stop><stop offset="36.86274509803921%" stop-color="rgb(74.2%,85.9%,91.9%)" stop-opacity="1.0"></stop><stop offset="37.254901960784316%" stop-color="rgb(75.2%,86.4%,92.2%)" stop-opacity="1.0"></stop><stop offset="37.64705882352941%" stop-color="rgb(76.1%,86.9%,92.5%)" stop-opacity="1.0"></stop><stop offset="38.03921568627451%" stop-color="rgb(77.1%,87.3%,92.7%)" stop-opacity="1.0"></stop><stop offset="38.431372549019606%" stop-color="rgb(78.1%,87.8%,93.0%)" stop-opacity="1.0"></stop><stop offset="38.8235294117647%" stop-color="rgb(79.1%,88.3%,93.3%)" stop-opacity="1.0"></stop><stop offset="39.21568627450981%" stop-color="rgb(80.0%,88.8%,93.6%)" stop-opacity="1.0"></stop><stop offset="39.6078431372549%" stop-color="rgb(81.0%,89.3%,93.8%)" stop-opacity="1.0"></stop><stop offset="40.0%" stop-color="rgb(82.0%,89.8%,94.1%)" stop-opacity="1.0"></stop><stop offset="40.3921568627451%" stop-color="rgb(82.5%,90.1%,94.2%)" stop-opacity="1.0"></stop><stop offset="40.78431372549019%" stop-color="rgb(83.1%,90.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="41.1764705882353%" stop-color="rgb(83.7%,90.6%,94.4%)" stop-opacity="1.0"></stop><stop offset="41.568627450980394%" stop-color="rgb(84.3%,90.9%,94.5%)" stop-opacity="1.0"></stop><stop offset="41.96078431372549%" stop-color="rgb(84.9%,91.2%,94.7%)" stop-opacity="1.0"></stop><stop offset="42.35294117647059%" stop-color="rgb(85.5%,91.5%,94.8%)" stop-opacity="1.0"></stop><stop offset="42.745098039215684%" stop-color="rgb(86.1%,91.7%,94.9%)" stop-opacity="1.0"></stop><stop offset="43.13725490196078%" stop-color="rgb(86.6%,92.0%,95.0%)" stop-opacity="1.0"></stop><stop offset="43.529411764705884%" stop-color="rgb(87.2%,92.3%,95.1%)" stop-opacity="1.0"></stop><stop offset="43.92156862745098%" stop-color="rgb(87.8%,92.6%,95.2%)" stop-opacity="1.0"></stop><stop offset="44.31372549019608%" stop-color="rgb(88.4%,92.8%,95.3%)" stop-opacity="1.0"></stop><stop offset="44.705882352941174%" stop-color="rgb(89.0%,93.1%,95.4%)" stop-opacity="1.0"></stop><stop offset="45.09803921568627%" stop-color="rgb(89.6%,93.4%,95.5%)" stop-opacity="1.0"></stop><stop offset="45.490196078431374%" stop-color="rgb(90.1%,93.7%,95.6%)" stop-opacity="1.0"></stop><stop offset="45.88235294117647%" stop-color="rgb(90.7%,94.0%,95.7%)" stop-opacity="1.0"></stop><stop offset="46.27450980392157%" stop-color="rgb(91.3%,94.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="46.666666666666664%" stop-color="rgb(91.9%,94.5%,95.9%)" stop-opacity="1.0"></stop><stop offset="47.05882352941176%" stop-color="rgb(92.5%,94.8%,96.1%)" stop-opacity="1.0"></stop><stop offset="47.450980392156865%" stop-color="rgb(93.1%,95.1%,96.2%)" stop-opacity="1.0"></stop><stop offset="47.84313725490196%" stop-color="rgb(93.6%,95.3%,96.3%)" stop-opacity="1.0"></stop><stop offset="48.23529411764706%" stop-color="rgb(94.2%,95.6%,96.4%)" stop-opacity="1.0"></stop><stop offset="48.627450980392155%" stop-color="rgb(94.8%,95.9%,96.5%)" stop-opacity="1.0"></stop><stop offset="49.01960784313725%" stop-color="rgb(95.4%,96.2%,96.6%)" stop-opacity="1.0"></stop><stop offset="49.411764705882355%" stop-color="rgb(96.0%,96.4%,96.7%)" stop-opacity="1.0"></stop><stop offset="49.80392156862745%" stop-color="rgb(96.6%,96.7%,96.8%)" stop-opacity="1.0"></stop><stop offset="50.19607843137255%" stop-color="rgb(96.9%,96.6%,96.5%)" stop-opacity="1.0"></stop><stop offset="50.588235294117645%" stop-color="rgb(97.0%,96.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="50.98039215686274%" stop-color="rgb(97.1%,95.8%,95.0%)" stop-opacity="1.0"></stop><stop offset="51.372549019607845%" stop-color="rgb(97.2%,95.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="51.76470588235294%" stop-color="rgb(97.3%,94.9%,93.5%)" stop-opacity="1.0"></stop><stop offset="52.15686274509804%" stop-color="rgb(97.4%,94.5%,92.8%)" stop-opacity="1.0"></stop><stop offset="52.549019607843135%" stop-color="rgb(97.5%,94.1%,92.1%)" stop-opacity="1.0"></stop><stop offset="52.94117647058823%" stop-color="rgb(97.6%,93.6%,91.3%)" stop-opacity="1.0"></stop><stop offset="53.333333333333336%" stop-color="rgb(97.6%,93.2%,90.6%)" stop-opacity="1.0"></stop><stop offset="53.72549019607843%" stop-color="rgb(97.7%,92.8%,89.9%)" stop-opacity="1.0"></stop><stop offset="54.11764705882353%" stop-color="rgb(97.8%,92.3%,89.1%)" stop-opacity="1.0"></stop><stop offset="54.509803921568626%" stop-color="rgb(97.9%,91.9%,88.4%)" stop-opacity="1.0"></stop><stop offset="54.90196078431372%" stop-color="rgb(98.0%,91.5%,87.6%)" stop-opacity="1.0"></stop><stop offset="55.294117647058826%" stop-color="rgb(98.1%,91.0%,86.9%)" stop-opacity="1.0"></stop><stop offset="55.68627450980392%" stop-color="rgb(98.2%,90.6%,86.2%)" stop-opacity="1.0"></stop><stop offset="56.07843137254902%" stop-color="rgb(98.3%,90.2%,85.4%)" stop-opacity="1.0"></stop><stop offset="56.470588235294116%" stop-color="rgb(98.4%,89.8%,84.7%)" stop-opacity="1.0"></stop><stop offset="56.86274509803921%" stop-color="rgb(98.5%,89.3%,83.9%)" stop-opacity="1.0"></stop><stop offset="57.254901960784316%" stop-color="rgb(98.6%,88.9%,83.2%)" stop-opacity="1.0"></stop><stop offset="57.64705882352941%" stop-color="rgb(98.7%,88.5%,82.5%)" stop-opacity="1.0"></stop><stop offset="58.03921568627451%" stop-color="rgb(98.8%,88.0%,81.7%)" stop-opacity="1.0"></stop><stop offset="58.431372549019606%" stop-color="rgb(98.8%,87.6%,81.0%)" stop-opacity="1.0"></stop><stop offset="58.8235294117647%" stop-color="rgb(98.9%,87.2%,80.3%)" stop-opacity="1.0"></stop><stop offset="59.2156862745098%" stop-color="rgb(99.0%,86.7%,79.5%)" stop-opacity="1.0"></stop><stop offset="59.6078431372549%" stop-color="rgb(99.1%,86.3%,78.8%)" stop-opacity="1.0"></stop><stop offset="60.0%" stop-color="rgb(99.2%,85.9%,78.0%)" stop-opacity="1.0"></stop><stop offset="60.3921568627451%" stop-color="rgb(99.1%,85.1%,77.0%)" stop-opacity="1.0"></stop><stop offset="60.78431372549019%" stop-color="rgb(98.9%,84.2%,75.9%)" stop-opacity="1.0"></stop><stop offset="61.17647058823529%" stop-color="rgb(98.8%,83.4%,74.9%)" stop-opacity="1.0"></stop><stop offset="61.568627450980394%" stop-color="rgb(98.7%,82.6%,73.8%)" stop-opacity="1.0"></stop><stop offset="61.96078431372549%" stop-color="rgb(98.5%,81.7%,72.7%)" stop-opacity="1.0"></stop><stop offset="62.35294117647059%" stop-color="rgb(98.4%,80.9%,71.7%)" stop-opacity="1.0"></stop><stop offset="62.745098039215684%" stop-color="rgb(98.2%,80.1%,70.6%)" stop-opacity="1.0"></stop><stop offset="63.13725490196078%" stop-color="rgb(98.1%,79.2%,69.6%)" stop-opacity="1.0"></stop><stop offset="63.529411764705884%" stop-color="rgb(98.0%,78.4%,68.5%)" stop-opacity="1.0"></stop><stop offset="63.92156862745098%" stop-color="rgb(97.8%,77.6%,67.4%)" stop-opacity="1.0"></stop><stop offset="64.31372549019608%" stop-color="rgb(97.7%,76.7%,66.4%)" stop-opacity="1.0"></stop><stop offset="64.70588235294117%" stop-color="rgb(97.6%,75.9%,65.3%)" stop-opacity="1.0"></stop><stop offset="65.09803921568627%" stop-color="rgb(97.4%,75.1%,64.2%)" stop-opacity="1.0"></stop><stop offset="65.49019607843137%" stop-color="rgb(97.3%,74.3%,63.2%)" stop-opacity="1.0"></stop><stop offset="65.88235294117646%" stop-color="rgb(97.1%,73.4%,62.1%)" stop-opacity="1.0"></stop><stop offset="66.27450980392157%" stop-color="rgb(97.0%,72.6%,61.1%)" stop-opacity="1.0"></stop><stop offset="66.66666666666667%" stop-color="rgb(96.9%,71.8%,60.0%)" stop-opacity="1.0"></stop><stop offset="67.05882352941177%" stop-color="rgb(96.7%,70.9%,58.9%)" stop-opacity="1.0"></stop><stop offset="67.45098039215686%" stop-color="rgb(96.6%,70.1%,57.9%)" stop-opacity="1.0"></stop><stop offset="67.84313725490196%" stop-color="rgb(96.4%,69.3%,56.8%)" stop-opacity="1.0"></stop><stop offset="68.23529411764706%" stop-color="rgb(96.3%,68.4%,55.8%)" stop-opacity="1.0"></stop><stop offset="68.62745098039215%" stop-color="rgb(96.2%,67.6%,54.7%)" stop-opacity="1.0"></stop><stop offset="69.01960784313725%" stop-color="rgb(96.0%,66.8%,53.6%)" stop-opacity="1.0"></stop><stop offset="69.41176470588235%" stop-color="rgb(95.9%,66.0%,52.6%)" stop-opacity="1.0"></stop><stop offset="69.80392156862744%" stop-color="rgb(95.8%,65.1%,51.5%)" stop-opacity="1.0"></stop><stop offset="70.19607843137254%" stop-color="rgb(95.5%,64.2%,50.6%)" stop-opacity="1.0"></stop><stop offset="70.58823529411765%" stop-color="rgb(95.0%,63.1%,49.8%)" stop-opacity="1.0"></stop><stop offset="70.98039215686275%" stop-color="rgb(94.5%,62.1%,48.9%)" stop-opacity="1.0"></stop><stop offset="71.37254901960785%" stop-color="rgb(94.1%,61.0%,48.1%)" stop-opacity="1.0"></stop><stop offset="71.76470588235294%" stop-color="rgb(93.6%,59.9%,47.3%)" stop-opacity="1.0"></stop><stop offset="72.15686274509804%" stop-color="rgb(93.1%,58.9%,46.5%)" stop-opacity="1.0"></stop><stop offset="72.54901960784314%" stop-color="rgb(92.7%,57.8%,45.7%)" stop-opacity="1.0"></stop><stop offset="72.94117647058823%" stop-color="rgb(92.2%,56.7%,44.9%)" stop-opacity="1.0"></stop><stop offset="73.33333333333333%" stop-color="rgb(91.8%,55.7%,44.1%)" stop-opacity="1.0"></stop><stop offset="73.72549019607843%" stop-color="rgb(91.3%,54.6%,43.2%)" stop-opacity="1.0"></stop><stop offset="74.11764705882352%" stop-color="rgb(90.8%,53.6%,42.4%)" stop-opacity="1.0"></stop><stop offset="74.50980392156863%" stop-color="rgb(90.4%,52.5%,41.6%)" stop-opacity="1.0"></stop><stop offset="74.90196078431373%" stop-color="rgb(89.9%,51.4%,40.8%)" stop-opacity="1.0"></stop><stop offset="75.29411764705883%" stop-color="rgb(89.5%,50.4%,40.0%)" stop-opacity="1.0"></stop><stop offset="75.68627450980392%" stop-color="rgb(89.0%,49.3%,39.2%)" stop-opacity="1.0"></stop><stop offset="76.07843137254902%" stop-color="rgb(88.5%,48.3%,38.3%)" stop-opacity="1.0"></stop><stop offset="76.47058823529412%" stop-color="rgb(88.1%,47.2%,37.5%)" stop-opacity="1.0"></stop><stop offset="76.86274509803921%" stop-color="rgb(87.6%,46.1%,36.7%)" stop-opacity="1.0"></stop><stop offset="77.25490196078431%" stop-color="rgb(87.2%,45.1%,35.9%)" stop-opacity="1.0"></stop><stop offset="77.6470588235294%" stop-color="rgb(86.7%,44.0%,35.1%)" stop-opacity="1.0"></stop><stop offset="78.0392156862745%" stop-color="rgb(86.2%,43.0%,34.3%)" stop-opacity="1.0"></stop><stop offset="78.43137254901961%" stop-color="rgb(85.8%,41.9%,33.5%)" stop-opacity="1.0"></stop><stop offset="78.82352941176471%" stop-color="rgb(85.3%,40.8%,32.6%)" stop-opacity="1.0"></stop><stop offset="79.2156862745098%" stop-color="rgb(84.8%,39.8%,31.8%)" stop-opacity="1.0"></stop><stop offset="79.6078431372549%" stop-color="rgb(84.4%,38.7%,31.0%)" stop-opacity="1.0"></stop><stop offset="80.0%" stop-color="rgb(83.9%,37.6%,30.2%)" stop-opacity="1.0"></stop><stop offset="80.3921568627451%" stop-color="rgb(83.4%,36.5%,29.7%)" stop-opacity="1.0"></stop><stop offset="80.7843137254902%" stop-color="rgb(82.8%,35.4%,29.2%)" stop-opacity="1.0"></stop><stop offset="81.17647058823529%" stop-color="rgb(82.3%,34.3%,28.6%)" stop-opacity="1.0"></stop><stop offset="81.56862745098039%" stop-color="rgb(81.7%,33.2%,28.1%)" stop-opacity="1.0"></stop><stop offset="81.96078431372548%" stop-color="rgb(81.2%,32.1%,27.6%)" stop-opacity="1.0"></stop><stop offset="82.3529411764706%" stop-color="rgb(80.6%,31.0%,27.1%)" stop-opacity="1.0"></stop><stop offset="82.74509803921569%" stop-color="rgb(80.0%,29.9%,26.5%)" stop-opacity="1.0"></stop><stop offset="83.13725490196079%" stop-color="rgb(79.5%,28.8%,26.0%)" stop-opacity="1.0"></stop><stop offset="83.52941176470588%" stop-color="rgb(78.9%,27.7%,25.5%)" stop-opacity="1.0"></stop><stop offset="83.92156862745098%" stop-color="rgb(78.4%,26.6%,25.0%)" stop-opacity="1.0"></stop><stop offset="84.31372549019608%" stop-color="rgb(77.8%,25.5%,24.4%)" stop-opacity="1.0"></stop><stop offset="84.70588235294117%" stop-color="rgb(77.3%,24.4%,23.9%)" stop-opacity="1.0"></stop><stop offset="85.09803921568627%" stop-color="rgb(76.7%,23.3%,23.4%)" stop-opacity="1.0"></stop><stop offset="85.49019607843137%" stop-color="rgb(76.2%,22.1%,22.9%)" stop-opacity="1.0"></stop><stop offset="85.88235294117646%" stop-color="rgb(75.6%,21.0%,22.4%)" stop-opacity="1.0"></stop><stop offset="86.27450980392156%" stop-color="rgb(75.1%,19.9%,21.8%)" stop-opacity="1.0"></stop><stop offset="86.66666666666667%" stop-color="rgb(74.5%,18.8%,21.3%)" stop-opacity="1.0"></stop><stop offset="87.05882352941177%" stop-color="rgb(74.0%,17.7%,20.8%)" stop-opacity="1.0"></stop><stop offset="87.45098039215686%" stop-color="rgb(73.4%,16.6%,20.3%)" stop-opacity="1.0"></stop><stop offset="87.84313725490196%" stop-color="rgb(72.8%,15.5%,19.7%)" stop-opacity="1.0"></stop><stop offset="88.23529411764706%" stop-color="rgb(72.3%,14.4%,19.2%)" stop-opacity="1.0"></stop><stop offset="88.62745098039215%" stop-color="rgb(71.7%,13.3%,18.7%)" stop-opacity="1.0"></stop><stop offset="89.01960784313725%" stop-color="rgb(71.2%,12.2%,18.2%)" stop-opacity="1.0"></stop><stop offset="89.41176470588235%" stop-color="rgb(70.6%,11.1%,17.6%)" stop-opacity="1.0"></stop><stop offset="89.80392156862744%" stop-color="rgb(70.1%,10.0%,17.1%)" stop-opacity="1.0"></stop><stop offset="90.19607843137254%" stop-color="rgb(69.2%,9.2%,16.8%)" stop-opacity="1.0"></stop><stop offset="90.58823529411765%" stop-color="rgb(68.1%,8.9%,16.6%)" stop-opacity="1.0"></stop><stop offset="90.98039215686275%" stop-color="rgb(66.9%,8.5%,16.4%)" stop-opacity="1.0"></stop><stop offset="91.37254901960785%" stop-color="rgb(65.8%,8.1%,16.2%)" stop-opacity="1.0"></stop><stop offset="91.76470588235294%" stop-color="rgb(64.6%,7.8%,16.0%)" stop-opacity="1.0"></stop><stop offset="92.15686274509804%" stop-color="rgb(63.5%,7.4%,15.8%)" stop-opacity="1.0"></stop><stop offset="92.54901960784314%" stop-color="rgb(62.3%,7.0%,15.7%)" stop-opacity="1.0"></stop><stop offset="92.94117647058823%" stop-color="rgb(61.2%,6.6%,15.5%)" stop-opacity="1.0"></stop><stop offset="93.33333333333333%" stop-color="rgb(60.0%,6.3%,15.3%)" stop-opacity="1.0"></stop><stop offset="93.72549019607843%" stop-color="rgb(58.8%,5.9%,15.1%)" stop-opacity="1.0"></stop><stop offset="94.11764705882352%" stop-color="rgb(57.7%,5.5%,14.9%)" stop-opacity="1.0"></stop><stop offset="94.50980392156863%" stop-color="rgb(56.5%,5.2%,14.7%)" stop-opacity="1.0"></stop><stop offset="94.90196078431373%" stop-color="rgb(55.4%,4.8%,14.6%)" stop-opacity="1.0"></stop><stop offset="95.29411764705883%" stop-color="rgb(54.2%,4.4%,14.4%)" stop-opacity="1.0"></stop><stop offset="95.68627450980392%" stop-color="rgb(53.1%,4.1%,14.2%)" stop-opacity="1.0"></stop><stop offset="96.07843137254902%" stop-color="rgb(51.9%,3.7%,14.0%)" stop-opacity="1.0"></stop><stop offset="96.47058823529412%" stop-color="rgb(50.8%,3.3%,13.8%)" stop-opacity="1.0"></stop><stop offset="96.86274509803921%" stop-color="rgb(49.6%,3.0%,13.6%)" stop-opacity="1.0"></stop><stop offset="97.25490196078431%" stop-color="rgb(48.5%,2.6%,13.4%)" stop-opacity="1.0"></stop><stop offset="97.6470588235294%" stop-color="rgb(47.3%,2.2%,13.3%)" stop-opacity="1.0"></stop><stop offset="98.0392156862745%" stop-color="rgb(46.2%,1.8%,13.1%)" stop-opacity="1.0"></stop><stop offset="98.43137254901961%" stop-color="rgb(45.0%,1.5%,12.9%)" stop-opacity="1.0"></stop><stop offset="98.82352941176471%" stop-color="rgb(43.9%,1.1%,12.7%)" stop-opacity="1.0"></stop><stop offset="99.2156862745098%" stop-color="rgb(42.7%,0.7%,12.5%)" stop-opacity="1.0"></stop><stop offset="99.6078431372549%" stop-color="rgb(41.5%,0.4%,12.3%)" stop-opacity="1.0"></stop><stop offset="100.0%" stop-color="rgb(40.4%,0.0%,12.2%)" stop-opacity="1.0"></stop></linearGradient></defs><g class="toyplot-coordinates-Cartesian" id="teddba3bd95194a0181b64066c23c35ad"><clipPath id="t85abd9c9a99e441696e7dc4607316331"><rect x="122.72646839534491" y="50.0" width="580.0" height="370.0"></rect></clipPath><g clip-path="url(#t85abd9c9a99e441696e7dc4607316331)"></g><g class="toyplot-coordinates-Axis" id="teab42fd1be2247dcae605f2b362500b3" transform="translate(122.72646839534491,420.0)rotate(-90.0)"><line x1="132.99119786163467" y1="0" x2="340.40195897214744" y2="0" style=""></line><g><line x1="132.99119786163467" y1="0" x2="132.99119786163467" y2="5.0" style=""></line><line x1="202.12811823180562" y1="0" x2="202.12811823180562" y2="5.0" style=""></line><line x1="271.2650386019765" y1="0" x2="271.2650386019765" y2="5.0" style=""></line><line x1="340.40195897214744" y1="0" x2="340.40195897214744" y2="5.0" style=""></line></g><g><g transform="translate(132.99119786163467,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(202.12811823180562,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(271.2650386019765,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(340.40195897214744,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tb45371c6fc2c4e2b955d21c2155d099d"><clipPath id="t0be6b1efa5a24dd8a804b09388170f1a"><rect x="122.72646839534491" y="335.00880213836535" width="394.39259280052954" height="85.0"></rect></clipPath><g clip-path="url(#t0be6b1efa5a24dd8a804b09388170f1a)"></g><g class="toyplot-coordinates-Axis" id="teb139c460206447da4b689b983b62e74" transform="translate(122.72646839534491,420.00880213836535)rotate(-90.0)"><line x1="0" y1="0" x2="85.0" y2="0" style=""></line><g><line x1="85.0" y1="0" x2="85.0" y2="5.0" style=""></line><line x1="56.666666666666664" y1="0" x2="56.666666666666664" y2="5.0" style=""></line><line x1="28.333333333333332" y1="0" x2="28.333333333333332" y2="5.0" style=""></line><line x1="0.0" y1="0" x2="0.0" y2="5.0" style=""></line></g><g><g transform="translate(85.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(56.666666666666664,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(28.333333333333332,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">8</text></g><g transform="translate(0.0,-6.0)"><text x="-5.56" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">12</text></g></g><g transform="translate(42.5,-22)"><text x="-45.678000000000004" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Observed count</text></g></g></g><g class="toyplot-coordinates-Cartesian" id="ta5ac26df7ff44352b63dd8a3c093d3b3"><clipPath id="t99fdfe8783bb44678064773bdb3b09ba"><rect x="35.0" y="35.0" width="610.0" height="400.0"></rect></clipPath><g clip-path="url(#t99fdfe8783bb44678064773bdb3b09ba)"><g class="toytree-Annotation-TipTiles" id="t2f864b4a4cca436f8fc8a225456c1825" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 139.25991 287.0088 L 150.59303 287.0088 L 150.59303 325.0088 L 139.25991 325.0088 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 150.59303 287.0088 L 161.92615 287.0088 L 161.92615 325.0088 L 150.59303 325.0088 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 161.92615 287.0088 L 173.25927 287.0088 L 173.25927 325.0088 L 161.92615 325.0088 Z" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 173.25927 287.0088 L 184.59239 287.0088 L 184.59239 325.0088 L 173.25927 325.0088 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 184.59239 287.0088 L 195.92551 287.0088 L 195.92551 325.0088 L 184.59239 325.0088 Z" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 195.92551 287.0088 L 207.25863 287.0088 L 207.25863 325.0088 L 195.92551 325.0088 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 207.25863 287.0088 L 218.59175 287.0088 L 218.59175 325.0088 L 207.25863 325.0088 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 218.59175 287.0088 L 229.92487 287.0088 L 229.92487 325.0088 L 218.59175 325.0088 Z" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 229.92487 287.0088 L 241.25799 287.0088 L 241.25799 325.0088 L 229.92487 325.0088 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 241.25799 287.0088 L 252.59111 287.0088 L 252.59111 325.0088 L 241.25799 325.0088 Z" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 252.59111 287.0088 L 263.92423 287.0088 L 263.92423 325.0088 L 252.59111 325.0088 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 263.92423 287.0088 L 275.25735 287.0088 L 275.25735 325.0088 L 263.92423 325.0088 Z" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 275.25735 287.0088 L 286.59047 287.0088 L 286.59047 325.0088 L 275.25735 325.0088 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 286.59047 287.0088 L 297.92359 287.0088 L 297.92359 325.0088 L 286.59047 325.0088 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 297.92359 287.0088 L 309.25672 287.0088 L 309.25672 325.0088 L 297.92359 325.0088 Z" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 309.25672 287.0088 L 320.58984 287.0088 L 320.58984 325.0088 L 309.25672 325.0088 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 320.58984 287.0088 L 331.92296 287.0088 L 331.92296 325.0088 L 320.58984 325.0088 Z" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 331.92296 287.0088 L 343.25608 287.0088 L 343.25608 325.0088 L 331.92296 325.0088 Z" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 343.25608 287.0088 L 354.5892 287.0088 L 354.5892 325.0088 L 343.25608 325.0088 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 354.5892 287.0088 L 365.92232 287.0088 L 365.92232 325.0088 L 354.5892 325.0088 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 365.92232 287.0088 L 377.25544 287.0088 L 377.25544 325.0088 L 365.92232 325.0088 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 377.25544 287.0088 L 388.58856 287.0088 L 388.58856 325.0088 L 377.25544 325.0088 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 388.58856 287.0088 L 399.92168 287.0088 L 399.92168 325.0088 L 388.58856 325.0088 Z" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 399.92168 287.0088 L 411.2548 287.0088 L 411.2548 325.0088 L 399.92168 325.0088 Z" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 411.2548 287.0088 L 422.58792 287.0088 L 422.58792 325.0088 L 411.2548 325.0088 Z" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 422.58792 287.0088 L 433.92104 287.0088 L 433.92104 325.0088 L 422.58792 325.0088 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 433.92104 287.0088 L 445.25416 287.0088 L 445.25416 325.0088 L 433.92104 325.0088 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 445.25416 287.0088 L 456.58728 287.0088 L 456.58728 325.0088 L 445.25416 325.0088 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 456.58728 287.0088 L 467.9204 287.0088 L 467.9204 325.0088 L 456.58728 325.0088 Z" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 467.9204 287.0088 L 479.25352 287.0088 L 479.25352 325.0088 L 467.9204 325.0088 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 479.25352 287.0088 L 490.58664 287.0088 L 490.58664 325.0088 L 479.25352 325.0088 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 490.58664 287.0088 L 501.91976 287.0088 L 501.91976 325.0088 L 490.58664 325.0088 Z" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-32" d="M 501.91976 287.0088 L 513.25288 287.0088 L 513.25288 325.0088 L 501.91976 325.0088 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-33" d="M 513.25288 287.0088 L 524.586 287.0088 L 524.586 325.0088 L 513.25288 325.0088 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-34" d="M 524.586 287.0088 L 535.91913 287.0088 L 535.91913 325.0088 L 524.586 325.0088 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-Annotation-TipBars" id="t3641f1cae0ea488699f7422e87ee337e" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipBar-0" d="M 140.39322 335.0088 L 149.45972 335.0088 L 149.45972 342.09214 L 140.39322 342.09214 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r19: 1</title></path><path id="TipBar-1" d="M 151.72634 335.0088 L 160.79284 335.0088 L 160.79284 349.17547 L 151.72634 349.17547 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r16: 2</title></path><path id="TipBar-2" d="M 163.05946 335.0088 L 172.12596 335.0088 L 172.12596 349.17547 L 163.05946 349.17547 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r0: 2</title></path><path id="TipBar-3" d="M 174.39258 335.0088 L 183.45908 335.0088 L 183.45908 335.0088 L 174.39258 335.0088 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r21: 0</title></path><path id="TipBar-4" d="M 185.7257 335.0088 L 194.7922 335.0088 L 194.7922 420.0088 L 185.7257 420.0088 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r22: 12</title></path><path id="TipBar-5" d="M 197.05882 335.0088 L 206.12532 335.0088 L 206.12532 342.09214 L 197.05882 342.09214 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r1: 1</title></path><path id="TipBar-6" d="M 208.39194 335.0088 L 217.45844 335.0088 L 217.45844 335.0088 L 208.39194 335.0088 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r14: 0</title></path><path id="TipBar-7" d="M 219.72506 335.0088 L 228.79156 335.0088 L 228.79156 370.42547 L 219.72506 370.42547 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r12: 5</title></path><path id="TipBar-8" d="M 231.05818 335.0088 L 240.12468 335.0088 L 240.12468 342.09214 L 231.05818 342.09214 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r23: 1</title></path><path id="TipBar-9" d="M 242.3913 335.0088 L 251.4578 335.0088 L 251.4578 356.2588 L 242.3913 356.2588 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r9: 3</title></path><path id="TipBar-10" d="M 253.72443 335.0088 L 262.79092 335.0088 L 262.79092 356.2588 L 253.72443 356.2588 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r7: 3</title></path><path id="TipBar-11" d="M 265.05755 335.0088 L 274.12404 335.0088 L 274.12404 349.17547 L 265.05755 349.17547 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r34: 2</title></path><path id="TipBar-12" d="M 276.39067 335.0088 L 285.45716 335.0088 L 285.45716 342.09214 L 276.39067 342.09214 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r27: 1</title></path><path id="TipBar-13" d="M 287.72379 335.0088 L 296.79028 335.0088 L 296.79028 349.17547 L 287.72379 349.17547 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r33: 2</title></path><path id="TipBar-14" d="M 299.05691 335.0088 L 308.1234 335.0088 L 308.1234 342.09214 L 299.05691 342.09214 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r32: 1</title></path><path id="TipBar-15" d="M 310.39003 335.0088 L 319.45652 335.0088 L 319.45652 349.17547 L 310.39003 349.17547 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r6: 2</title></path><path id="TipBar-16" d="M 321.72315 335.0088 L 330.78964 335.0088 L 330.78964 370.42547 L 321.72315 370.42547 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r26: 5</title></path><path id="TipBar-17" d="M 333.05627 335.0088 L 342.12276 335.0088 L 342.12276 349.17547 L 333.05627 349.17547 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r13: 2</title></path><path id="TipBar-18" d="M 344.38939 335.0088 L 353.45589 335.0088 L 353.45589 363.34214 L 344.38939 363.34214 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r24: 4</title></path><path id="TipBar-19" d="M 355.72251 335.0088 L 364.78901 335.0088 L 364.78901 391.67547 L 355.72251 391.67547 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r30: 8</title></path><path id="TipBar-20" d="M 367.05563 335.0088 L 376.12213 335.0088 L 376.12213 363.34214 L 367.05563 363.34214 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r8: 4</title></path><path id="TipBar-21" d="M 378.38875 335.0088 L 387.45525 335.0088 L 387.45525 356.2588 L 378.38875 356.2588 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r2: 3</title></path><path id="TipBar-22" d="M 389.72187 335.0088 L 398.78837 335.0088 L 398.78837 377.5088 L 389.72187 377.5088 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r28: 6</title></path><path id="TipBar-23" d="M 401.05499 335.0088 L 410.12149 335.0088 L 410.12149 370.42547 L 401.05499 370.42547 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r18: 5</title></path><path id="TipBar-24" d="M 412.38811 335.0088 L 421.45461 335.0088 L 421.45461 363.34214 L 412.38811 363.34214 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r5: 4</title></path><path id="TipBar-25" d="M 423.72123 335.0088 L 432.78773 335.0088 L 432.78773 335.0088 L 423.72123 335.0088 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r10: 0</title></path><path id="TipBar-26" d="M 435.05435 335.0088 L 444.12085 335.0088 L 444.12085 342.09214 L 435.05435 342.09214 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r3: 1</title></path><path id="TipBar-27" d="M 446.38747 335.0088 L 455.45397 335.0088 L 455.45397 342.09214 L 446.38747 342.09214 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r29: 1</title></path><path id="TipBar-28" d="M 457.72059 335.0088 L 466.78709 335.0088 L 466.78709 335.0088 L 457.72059 335.0088 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r20: 0</title></path><path id="TipBar-29" d="M 469.05371 335.0088 L 478.12021 335.0088 L 478.12021 349.17547 L 469.05371 349.17547 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r17: 2</title></path><path id="TipBar-30" d="M 480.38683 335.0088 L 489.45333 335.0088 L 489.45333 342.09214 L 480.38683 342.09214 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r4: 1</title></path><path id="TipBar-31" d="M 491.71996 335.0088 L 500.78645 335.0088 L 500.78645 370.42547 L 491.71996 370.42547 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r31: 5</title></path><path id="TipBar-32" d="M 503.05308 335.0088 L 512.11957 335.0088 L 512.11957 342.09214 L 503.05308 342.09214 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r11: 1</title></path><path id="TipBar-33" d="M 514.3862 335.0088 L 523.45269 335.0088 L 523.45269 342.09214 L 514.3862 342.09214 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r25: 1</title></path><path id="TipBar-34" d="M 525.71932 335.0088 L 534.78581 335.0088 L 534.78581 335.0088 L 525.71932 335.0088 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r15: 0</title></path></g><g class="toytree-mark-Toytree" id="t29b6eba09b7744e68b86a08d21588470"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 153.4 253.0 L 144.9 253.0 L 144.9 287.0" id="36,0" style=""></path><path d="M 161.9 268.2 L 156.3 268.2 L 156.3 287.0" id="35,1" style=""></path><path d="M 161.9 268.2 L 167.6 268.2 L 167.6 287.0" id="35,2" style=""></path><path d="M 184.6 257.3 L 178.9 257.3 L 178.9 287.0" id="37,3" style=""></path><path d="M 184.6 257.3 L 190.3 257.3 L 190.3 287.0" id="37,4" style=""></path><path d="M 185.3 193.4 L 201.6 193.4 L 201.6 287.0" id="39,5" style=""></path><path d="M 218.6 260.0 L 212.9 260.0 L 212.9 287.0" id="40,6" style=""></path><path d="M 218.6 260.0 L 224.3 260.0 L 224.3 287.0" id="40,7" style=""></path><path d="M 227.1 214.6 L 235.6 214.6 L 235.6 287.0" id="41,8" style=""></path><path d="M 252.6 256.0 L 246.9 256.0 L 246.9 287.0" id="42,9" style=""></path><path d="M 252.6 256.0 L 258.3 256.0 L 258.3 287.0" id="42,10" style=""></path><path d="M 261.1 172.2 L 269.6 172.2 L 269.6 287.0" id="43,11" style=""></path><path d="M 286.6 221.0 L 280.9 221.0 L 280.9 287.0" id="45,12" style=""></path><path d="M 286.6 221.0 L 292.3 221.0 L 292.3 287.0" id="45,13" style=""></path><path d="M 312.1 230.1 L 303.6 230.1 L 303.6 287.0" id="47,14" style=""></path><path d="M 320.6 273.4 L 314.9 273.4 L 314.9 287.0" id="46,15" style=""></path><path d="M 320.6 273.4 L 326.3 273.4 L 326.3 287.0" id="46,16" style=""></path><path d="M 324.8 156.9 L 337.6 156.9 L 337.6 287.0" id="48,17" style=""></path><path d="M 354.6 255.6 L 348.9 255.6 L 348.9 287.0" id="50,18" style=""></path><path d="M 354.6 255.6 L 360.3 255.6 L 360.3 287.0" id="50,19" style=""></path><path d="M 363.1 253.9 L 371.6 253.9 L 371.6 287.0" id="51,20" style=""></path><path d="M 402.8 206.2 L 382.9 206.2 L 382.9 287.0" id="57,21" style=""></path><path d="M 399.9 282.3 L 394.3 282.3 L 394.3 287.0" id="52,22" style=""></path><path d="M 399.9 282.3 L 405.6 282.3 L 405.6 287.0" id="52,23" style=""></path><path d="M 408.4 271.0 L 416.9 271.0 L 416.9 287.0" id="53,24" style=""></path><path d="M 436.8 270.2 L 428.3 270.2 L 428.3 287.0" id="55,25" style=""></path><path d="M 445.3 275.5 L 439.6 275.5 L 439.6 287.0" id="54,26" style=""></path><path d="M 445.3 275.5 L 450.9 275.5 L 450.9 287.0" id="54,27" style=""></path><path d="M 467.9 197.7 L 462.3 197.7 L 462.3 287.0" id="58,28" style=""></path><path d="M 467.9 197.7 L 473.6 197.7 L 473.6 287.0" id="58,29" style=""></path><path d="M 490.6 219.0 L 484.9 219.0 L 484.9 287.0" id="59,30" style=""></path><path d="M 490.6 219.0 L 496.3 219.0 L 496.3 287.0" id="59,31" style=""></path><path d="M 513.3 253.2 L 507.6 253.2 L 507.6 287.0" id="63,32" style=""></path><path d="M 513.3 253.2 L 518.9 253.2 L 518.9 287.0" id="63,33" style=""></path><path d="M 389.7 79.6 L 530.3 79.6 L 530.3 287.0" id="68,34" style=""></path><path d="M 153.4 253.0 L 161.9 253.0 L 161.9 268.2" id="36,35" style=""></path><path d="M 169.0 244.5 L 153.4 244.5 L 153.4 253.0" id="38,36" style=""></path><path d="M 169.0 244.5 L 184.6 244.5 L 184.6 257.3" id="38,37" style=""></path><path d="M 185.3 193.4 L 169.0 193.4 L 169.0 244.5" id="39,38" style=""></path><path d="M 249.1 92.1 L 185.3 92.1 L 185.3 193.4" id="67,39" style=""></path><path d="M 227.1 214.6 L 218.6 214.6 L 218.6 260.0" id="41,40" style=""></path><path d="M 244.1 149.5 L 227.1 149.5 L 227.1 214.6" id="44,41" style=""></path><path d="M 261.1 172.2 L 252.6 172.2 L 252.6 256.0" id="43,42" style=""></path><path d="M 244.1 149.5 L 261.1 149.5 L 261.1 172.2" id="44,43" style=""></path><path d="M 312.9 117.3 L 244.1 117.3 L 244.1 149.5" id="66,44" style=""></path><path d="M 305.7 142.0 L 286.6 142.0 L 286.6 221.0" id="49,45" style=""></path><path d="M 312.1 230.1 L 320.6 230.1 L 320.6 273.4" id="47,46" style=""></path><path d="M 324.8 156.9 L 312.1 156.9 L 312.1 230.1" id="48,47" style=""></path><path d="M 305.7 142.0 L 324.8 142.0 L 324.8 156.9" id="49,48" style=""></path><path d="M 381.7 120.1 L 305.7 120.1 L 305.7 142.0" id="65,49" style=""></path><path d="M 363.1 253.9 L 354.6 253.9 L 354.6 255.6" id="51,50" style=""></path><path d="M 402.0 153.2 L 363.1 153.2 L 363.1 253.9" id="62,51" style=""></path><path d="M 408.4 271.0 L 399.9 271.0 L 399.9 282.3" id="53,52" style=""></path><path d="M 422.6 235.1 L 408.4 235.1 L 408.4 271.0" id="56,53" style=""></path><path d="M 436.8 270.2 L 445.3 270.2 L 445.3 275.5" id="55,54" style=""></path><path d="M 422.6 235.1 L 436.8 235.1 L 436.8 270.2" id="56,55" style=""></path><path d="M 402.8 206.2 L 422.6 206.2 L 422.6 235.1" id="57,56" style=""></path><path d="M 441.0 194.9 L 402.8 194.9 L 402.8 206.2" id="61,57" style=""></path><path d="M 479.3 196.3 L 467.9 196.3 L 467.9 197.7" id="60,58" style=""></path><path d="M 479.3 196.3 L 490.6 196.3 L 490.6 219.0" id="60,59" style=""></path><path d="M 441.0 194.9 L 479.3 194.9 L 479.3 196.3" id="61,60" style=""></path><path d="M 402.0 153.2 L 441.0 153.2 L 441.0 194.9" id="62,61" style=""></path><path d="M 457.6 152.9 L 402.0 152.9 L 402.0 153.2" id="64,62" style=""></path><path d="M 457.6 152.9 L 513.3 152.9 L 513.3 253.2" id="64,63" style=""></path><path d="M 381.7 120.1 L 457.6 120.1 L 457.6 152.9" id="65,64" style=""></path><path d="M 312.9 117.3 L 381.7 117.3 L 381.7 120.1" id="66,65" style=""></path><path d="M 249.1 92.1 L 312.9 92.1 L 312.9 117.3" id="67,66" style=""></path><path d="M 389.7 79.6 L 249.1 79.6 L 249.1 92.1" id="68,67" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(144.926,287.009)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(156.26,287.009)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(167.593,287.009)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(178.926,287.009)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(190.259,287.009)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(201.592,287.009)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(212.925,287.009)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(224.258,287.009)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(235.591,287.009)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(246.925,287.009)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(258.258,287.009)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(269.591,287.009)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r34</text></g><g class="toytree-TipLabel" transform="translate(280.924,287.009)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(292.257,287.009)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r33</text></g><g class="toytree-TipLabel" transform="translate(303.59,287.009)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r32</text></g><g class="toytree-TipLabel" transform="translate(314.923,287.009)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(326.256,287.009)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(337.59,287.009)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(348.923,287.009)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(360.256,287.009)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r30</text></g><g class="toytree-TipLabel" transform="translate(371.589,287.009)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(382.922,287.009)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(394.255,287.009)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r28</text></g><g class="toytree-TipLabel" transform="translate(405.588,287.009)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(416.921,287.009)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(428.254,287.009)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(439.588,287.009)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(450.921,287.009)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r29</text></g><g class="toytree-TipLabel" transform="translate(462.254,287.009)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(473.587,287.009)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(484.92,287.009)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(496.253,287.009)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r31</text></g><g class="toytree-TipLabel" transform="translate(507.586,287.009)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(518.919,287.009)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(530.253,287.009)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g></g></g><g class="toytree-Annotation-Markers" id="ta4d5fdec8d4c401186c308837ea47ec5" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Mark-0" style="fill:rgb(98.8%,83.6%,75.1%);fill-opacity:1.0" transform="translate(144.926,287.009)"><circle r="4.0"></circle></g><g id="Mark-1" style="fill:rgb(96.7%,70.7%,58.6%);fill-opacity:1.0" transform="translate(156.26,287.009)"><circle r="4.0"></circle></g><g id="Mark-2" style="fill:rgb(98.4%,80.9%,71.7%);fill-opacity:1.0" transform="translate(167.593,287.009)"><circle r="4.0"></circle></g><g id="Mark-3" style="fill:rgb(97.5%,75.6%,64.9%);fill-opacity:1.0" transform="translate(178.926,287.009)"><circle r="4.0"></circle></g><g id="Mark-4" style="fill:rgb(88.6%,48.3%,38.4%);fill-opacity:1.0" transform="translate(190.259,287.009)"><circle r="4.0"></circle></g><g id="Mark-5" style="fill:rgb(98.5%,81.9%,72.9%);fill-opacity:1.0" transform="translate(201.592,287.009)"><circle r="4.0"></circle></g><g id="Mark-6" style="fill:rgb(70.4%,83.9%,90.8%);fill-opacity:1.0" transform="translate(212.925,287.009)"><circle r="4.0"></circle></g><g id="Mark-7" style="fill:rgb(83.1%,90.3%,94.3%);fill-opacity:1.0" transform="translate(224.258,287.009)"><circle r="4.0"></circle></g><g id="Mark-8" style="fill:rgb(96.9%,96.5%,96.2%);fill-opacity:1.0" transform="translate(235.591,287.009)"><circle r="4.0"></circle></g><g id="Mark-9" style="fill:rgb(65.7%,81.5%,89.5%);fill-opacity:1.0" transform="translate(246.925,287.009)"><circle r="4.0"></circle></g><g id="Mark-10" style="fill:rgb(84.8%,91.1%,94.6%);fill-opacity:1.0" transform="translate(258.258,287.009)"><circle r="4.0"></circle></g><g id="Mark-11" style="fill:rgb(97.6%,93.5%,91.1%);fill-opacity:1.0" transform="translate(269.591,287.009)"><circle r="4.0"></circle></g><g id="Mark-12" style="fill:rgb(99.1%,85.0%,76.9%);fill-opacity:1.0" transform="translate(280.924,287.009)"><circle r="4.0"></circle></g><g id="Mark-13" style="fill:rgb(94.8%,62.7%,49.4%);fill-opacity:1.0" transform="translate(292.257,287.009)"><circle r="4.0"></circle></g><g id="Mark-14" style="fill:rgb(92.8%,94.9%,96.1%);fill-opacity:1.0" transform="translate(303.59,287.009)"><circle r="4.0"></circle></g><g id="Mark-15" style="fill:rgb(97.7%,76.6%,66.2%);fill-opacity:1.0" transform="translate(314.923,287.009)"><circle r="4.0"></circle></g><g id="Mark-16" style="fill:rgb(96.9%,72.0%,60.3%);fill-opacity:1.0" transform="translate(326.256,287.009)"><circle r="4.0"></circle></g><g id="Mark-17" style="fill:rgb(98.3%,80.7%,71.4%);fill-opacity:1.0" transform="translate(337.59,287.009)"><circle r="4.0"></circle></g><g id="Mark-18" style="fill:rgb(97.6%,93.6%,91.2%);fill-opacity:1.0" transform="translate(348.923,287.009)"><circle r="4.0"></circle></g><g id="Mark-19" style="fill:rgb(97.3%,94.8%,93.3%);fill-opacity:1.0" transform="translate(360.256,287.009)"><circle r="4.0"></circle></g><g id="Mark-20" style="fill:rgb(98.4%,89.9%,85.0%);fill-opacity:1.0" transform="translate(371.589,287.009)"><circle r="4.0"></circle></g><g id="Mark-21" style="fill:rgb(92.1%,94.6%,96.0%);fill-opacity:1.0" transform="translate(382.922,287.009)"><circle r="4.0"></circle></g><g id="Mark-22" style="fill:rgb(97.4%,74.8%,63.9%);fill-opacity:1.0" transform="translate(394.255,287.009)"><circle r="4.0"></circle></g><g id="Mark-23" style="fill:rgb(97.2%,74.0%,62.9%);fill-opacity:1.0" transform="translate(405.588,287.009)"><circle r="4.0"></circle></g><g id="Mark-24" style="fill:rgb(97.6%,93.5%,91.1%);fill-opacity:1.0" transform="translate(416.921,287.009)"><circle r="4.0"></circle></g><g id="Mark-25" style="fill:rgb(84.3%,90.9%,94.5%);fill-opacity:1.0" transform="translate(428.254,287.009)"><circle r="4.0"></circle></g><g id="Mark-26" style="fill:rgb(91.3%,94.2%,95.8%);fill-opacity:1.0" transform="translate(439.588,287.009)"><circle r="4.0"></circle></g><g id="Mark-27" style="fill:rgb(90.4%,93.8%,95.7%);fill-opacity:1.0" transform="translate(450.921,287.009)"><circle r="4.0"></circle></g><g id="Mark-28" style="fill:rgb(38.3%,65.2%,80.6%);fill-opacity:1.0" transform="translate(462.254,287.009)"><circle r="4.0"></circle></g><g id="Mark-29" style="fill:rgb(76.6%,87.1%,92.6%);fill-opacity:1.0" transform="translate(473.587,287.009)"><circle r="4.0"></circle></g><g id="Mark-30" style="fill:rgb(67.8%,82.6%,90.1%);fill-opacity:1.0" transform="translate(484.92,287.009)"><circle r="4.0"></circle></g><g id="Mark-31" style="fill:rgb(97.4%,94.3%,92.4%);fill-opacity:1.0" transform="translate(496.253,287.009)"><circle r="4.0"></circle></g><g id="Mark-32" style="fill:rgb(11.7%,37.6%,64.1%);fill-opacity:1.0" transform="translate(507.586,287.009)"><circle r="4.0"></circle></g><g id="Mark-33" style="fill:rgb(6.5%,27.6%,50.3%);fill-opacity:1.0" transform="translate(518.919,287.009)"><circle r="4.0"></circle></g><g id="Mark-34" style="fill:rgb(97.4%,94.2%,92.2%);fill-opacity:1.0" transform="translate(530.253,287.009)"><circle r="4.0"></circle></g><g id="Mark-35" style="fill:rgb(98.9%,87.2%,80.2%);fill-opacity:1.0" transform="translate(161.926,268.179)"><circle r="4.0"></circle></g><g id="Mark-36" style="fill:rgb(98.2%,80.0%,70.5%);fill-opacity:1.0" transform="translate(153.426,253.001)"><circle r="4.0"></circle></g><g id="Mark-37" style="fill:rgb(96.5%,69.3%,56.9%);fill-opacity:1.0" transform="translate(184.592,257.321)"><circle r="4.0"></circle></g><g id="Mark-38" style="fill:rgb(98.3%,80.5%,71.2%);fill-opacity:1.0" transform="translate(169.009,244.488)"><circle r="4.0"></circle></g><g id="Mark-39" style="fill:rgb(97.7%,92.9%,90.1%);fill-opacity:1.0" transform="translate(185.301,193.396)"><circle r="4.0"></circle></g><g id="Mark-40" style="fill:rgb(84.4%,91.0%,94.6%);fill-opacity:1.0" transform="translate(218.592,260.021)"><circle r="4.0"></circle></g><g id="Mark-41" style="fill:rgb(86.2%,91.8%,94.9%);fill-opacity:1.0" transform="translate(227.092,214.629)"><circle r="4.0"></circle></g><g id="Mark-42" style="fill:rgb(80.8%,89.2%,93.8%);fill-opacity:1.0" transform="translate(252.591,255.962)"><circle r="4.0"></circle></g><g id="Mark-43" style="fill:rgb(78.5%,88.1%,93.1%);fill-opacity:1.0" transform="translate(261.091,172.163)"><circle r="4.0"></circle></g><g id="Mark-44" style="fill:rgb(83.9%,90.7%,94.5%);fill-opacity:1.0" transform="translate(244.091,149.537)"><circle r="4.0"></circle></g><g id="Mark-45" style="fill:rgb(99.2%,85.9%,78.1%);fill-opacity:1.0" transform="translate(286.59,221.036)"><circle r="4.0"></circle></g><g id="Mark-46" style="fill:rgb(96.9%,72.1%,60.4%);fill-opacity:1.0" transform="translate(320.59,273.408)"><circle r="4.0"></circle></g><g id="Mark-47" style="fill:rgb(99.0%,84.4%,76.2%);fill-opacity:1.0" transform="translate(312.09,230.083)"><circle r="4.0"></circle></g><g id="Mark-48" style="fill:rgb(98.3%,90.2%,85.4%);fill-opacity:1.0" transform="translate(324.84,156.928)"><circle r="4.0"></circle></g><g id="Mark-49" style="fill:rgb(97.9%,92.2%,88.9%);fill-opacity:1.0" transform="translate(305.715,142.041)"><circle r="4.0"></circle></g><g id="Mark-50" style="fill:rgb(97.4%,94.2%,92.3%);fill-opacity:1.0" transform="translate(354.589,255.559)"><circle r="4.0"></circle></g><g id="Mark-51" style="fill:rgb(97.8%,92.7%,89.7%);fill-opacity:1.0" transform="translate(363.089,253.939)"><circle r="4.0"></circle></g><g id="Mark-52" style="fill:rgb(97.7%,76.7%,66.3%);fill-opacity:1.0" transform="translate(399.922,282.334)"><circle r="4.0"></circle></g><g id="Mark-53" style="fill:rgb(99.2%,85.8%,77.9%);fill-opacity:1.0" transform="translate(408.422,270.96)"><circle r="4.0"></circle></g><g id="Mark-54" style="fill:rgb(89.3%,93.3%,95.5%);fill-opacity:1.0" transform="translate(445.254,275.473)"><circle r="4.0"></circle></g><g id="Mark-55" style="fill:rgb(86.8%,92.1%,95.0%);fill-opacity:1.0" transform="translate(436.754,270.229)"><circle r="4.0"></circle></g><g id="Mark-56" style="fill:rgb(91.0%,94.1%,95.8%);fill-opacity:1.0" transform="translate(422.588,235.076)"><circle r="4.0"></circle></g><g id="Mark-57" style="fill:rgb(85.6%,91.5%,94.8%);fill-opacity:1.0" transform="translate(402.755,206.194)"><circle r="4.0"></circle></g><g id="Mark-58" style="fill:rgb(82.5%,90.1%,94.2%);fill-opacity:1.0" transform="translate(467.92,197.665)"><circle r="4.0"></circle></g><g id="Mark-59" style="fill:rgb(71.6%,84.5%,91.2%);fill-opacity:1.0" transform="translate(490.587,219.018)"><circle r="4.0"></circle></g><g id="Mark-60" style="fill:rgb(75.9%,86.7%,92.4%);fill-opacity:1.0" transform="translate(479.254,196.35)"><circle r="4.0"></circle></g><g id="Mark-61" style="fill:rgb(77.5%,87.5%,92.8%);fill-opacity:1.0" transform="translate(441.004,194.851)"><circle r="4.0"></circle></g><g id="Mark-62" style="fill:rgb(87.3%,92.3%,95.1%);fill-opacity:1.0" transform="translate(402.047,153.151)"><circle r="4.0"></circle></g><g id="Mark-63" style="fill:rgb(14.2%,41.6%,68.3%);fill-opacity:1.0" transform="translate(513.253,253.187)"><circle r="4.0"></circle></g><g id="Mark-64" style="fill:rgb(87.5%,92.4%,95.1%);fill-opacity:1.0" transform="translate(457.65,152.894)"><circle r="4.0"></circle></g><g id="Mark-65" style="fill:rgb(87.9%,92.6%,95.2%);fill-opacity:1.0" transform="translate(381.682,120.065)"><circle r="4.0"></circle></g><g id="Mark-66" style="fill:rgb(82.8%,90.2%,94.3%);fill-opacity:1.0" transform="translate(312.887,117.338)"><circle r="4.0"></circle></g><g id="Mark-67" style="fill:rgb(97.8%,92.5%,89.4%);fill-opacity:1.0" transform="translate(249.094,92.0664)"><circle r="4.0"></circle></g><g id="Mark-68" style="fill:rgb(96.9%,96.9%,96.9%);fill-opacity:1.0" transform="translate(389.673,79.598)"><circle r="4.0"></circle></g></g><g id="t52c5117e6ef648849d6396f254403938" class="toytree-Annotation-ColorScale" transform="translate(585.4645648096554,79.59804102785253)"><rect style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.75;fill:url(#t52c5117e6ef648849d6396f254403938-gradient-0)" x="0" y="0.0" width="12.0" height="207.41076111051282"></rect><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="207.41076111051282" x2="17.0" y2="207.41076111051282"></line><g transform="translate(17.0,207.41076111051282)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-4</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="155.5580708328846" x2="17.0" y2="155.5580708328846"></line><g transform="translate(17.0,155.5580708328846)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-2</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="103.70538055525637" x2="17.0" y2="103.70538055525637"></line><g transform="translate(17.0,103.70538055525637)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="51.85269027762823" x2="17.0" y2="51.85269027762823"></line><g transform="translate(17.0,51.85269027762823)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="0.0" x2="17.0" y2="0.0"></line><g transform="translate(17.0,0.0)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(6.0,-22.4)"><text x="-39.012" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Centered size</text></g></g><g id="t5dd0a28ba01a491e96240ad7bdbf291a" class="toytree-Annotation-Legend" transform="translate(50.0464683953449,176.1034215831089)"><g transform="translate(5.0,7.199999999999999)" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,7.199999999999999)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">closed</text></g><g transform="translate(5.0,29.599999999999998)" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,29.599999999999998)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">open</text></g><g transform="translate(26.09,-15.2)"><text x="-20.334" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Habitat</text></g></g></g><g transform="translate(340.0,42.0)"><text x="-204.218" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Resource counts depend on size, habitat, and latent variation</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tabd2010434524524bf2a721617993fd0";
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
        })(modules["toyplot.coordinates.Axis"],"teab42fd1be2247dcae605f2b362500b3",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.4281075996642545, "min": -1.923591579572492}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 370.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"teb139c460206447da4b689b983b62e74",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.0, "min": -12.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 85.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The returned latent columns help explain each count. `eta` includes both the measured predictor effects and the simulated Gaussian deviation. `mu` is the expected count conditional on that particular deviation. It is not the count itself, nor is it the mean obtained by averaging over all possible latent deviations.

For a log link, averaging over the Gaussian deviation gives $E[Y_i\mid X]=\exp(X_i\beta+V_{ii}\sigma^2/2)$, where $V_{ii}$ is the normalized tip variance before multiplying by `sigma2`. This exceeds $\exp(X_i\beta)$ when latent variance is positive. The nonlinear link makes this distinction consequential for interpretation.


```python
# Inspect known simulation truth for a few species.
poisson_sample.head().round(3)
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
      <th>count</th>
      <th>eta</th>
      <th>mu</th>
    </tr>
    <tr>
      <th>name</th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>r19</th>
      <td>1</td>
      <td>0.259</td>
      <td>1.296</td>
    </tr>
    <tr>
      <th>r16</th>
      <td>2</td>
      <td>0.859</td>
      <td>2.361</td>
    </tr>
    <tr>
      <th>r0</th>
      <td>2</td>
      <td>0.931</td>
      <td>2.536</td>
    </tr>
    <tr>
      <th>r21</th>
      <td>0</td>
      <td>0.554</td>
      <td>1.741</td>
    </tr>
    <tr>
      <th>r22</th>
      <td>12</td>
      <td>2.485</td>
      <td>12.004</td>
    </tr>
  </tbody>
</table>
</div>




```python
# A one-to-one line would describe observations exactly equal to their means.
canvas = toyplot.Canvas(width=600, height=330)
axes = canvas.cartesian(
    xlabel="Conditional expected count (mu)",
    ylabel="Observed resource count",
    label="Observation sampling around the conditional mean",
    xmin=0,
    ymin=0,
)
upper = max(poisson_sample["mu"].max(), poisson_sample["count"].max()) + 1
axes.plot([0, upper], [0, upper], color="#888888", style={"stroke-dasharray": "4,4"})
axes.scatterplot(poisson_sample["mu"], poisson_sample["count"], color="darkcyan", size=7);
```


<div class="toyplot" id="td112b3546f314b8f9d29dcddd3eb47bd" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="600.0px" height="330.0px" viewBox="0 0 600.0 330.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t0c411dc5ac6e402b8b1ee102549fdaa3"><g class="toyplot-coordinates-Cartesian" id="t66975ceee6a64a6ba0b45d9dd5f4a997"><clipPath id="t53a7543fff1f4d4ebb81512b1aed4784"><rect x="40.0" y="40.0" width="520.0" height="250.0"></rect></clipPath><g clip-path="url(#t53a7543fff1f4d4ebb81512b1aed4784)"><g class="toyplot-mark-Plot" style="fill:none;stroke-dasharray:4,4" id="tf7ea6f825d3b443b85e86b59a541b62b"><g class="toyplot-Series"><path d="M 50.0 280.0 L 483.4583915670159 80.60913987917269" style="stroke:rgb(53.3%,53.3%,53.3%);stroke-dasharray:4,4;stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Point" id="td9edcac33818440eaaceb26bc0182b92"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(93.20851069687103, 264.66666666666663)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(128.7007456912519, 249.33333333333334)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(134.54142699853918, 249.33333333333334)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(108.03354590279994, 280.0)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(450.1250582336825, 95.99999999999999)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(133.92943224661377, 264.66666666666663)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(78.27350025861236, 280.0)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(162.9151910833191, 203.33333333333334)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(94.0280005694668, 264.66666666666663)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(99.53765075189378, 234.0)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(81.75924695325077, 234.0)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(133.93504432484528, 249.33333333333334)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(124.8819290842786, 264.66666666666663)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(111.27201136070795, 249.33333333333334)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(70.4014893379141, 264.66666666666663)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(96.58174525432045, 249.33333333333334)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(168.28211466702632, 203.33333333333334)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(158.63519128075598, 249.33333333333334)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(122.19341016381692, 218.66666666666669)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(167.15399729610564, 157.33333333333331)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(215.3694418694266, 218.66666666666669)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(135.95110379799092, 234.0)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(266.01916385070973, 188.0)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(333.28149629704706, 203.33333333333334)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(171.704169268417, 218.66666666666669)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(97.42289386318026, 280.0)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(108.977587629634, 264.66666666666663)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(115.52766332737428, 264.66666666666663)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(97.51663318782255, 280.0)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(126.64396779299751, 249.33333333333334)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(94.13451044941328, 264.66666666666663)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(169.2865519459072, 203.33333333333334)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(70.20897174634824, 264.66666666666663)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(58.73010864113324, 264.66666666666663)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(175.2969929041704, 280.0)"><circle r="3.5"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="tc08beb0e9d864bb2b2bf298fb05fd5fa" transform="translate(50.0,280.0)translate(0,10.0)"><line x1="0" y1="0" x2="433.4583915670159" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(166.66666666666666,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(333.3333333333333,6)"><text x="-5.56" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text></g><g transform="translate(500.0,6)"><text x="-5.56" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">15</text></g></g><g transform="translate(250.0,22)"><text x="-93.342" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Conditional expected count (mu)</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t0c7d91fdd0824274920c9c02ce31226d" transform="translate(50.0,280.0)rotate(-90.0)translate(0,-10.0)"><line x1="0" y1="0" x2="199.3908601208273" y2="0" style=""></line><g><g transform="translate(0.0,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(76.66666666666666,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(153.33333333333331,-6)"><text x="-5.56" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text></g><g transform="translate(230.0,-6)"><text x="-5.56" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">15</text></g></g><g transform="translate(115.0,-22)"><text x="-72.69" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Observed resource count</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(300.0,42.0)"><text x="-171.14999999999998" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Observation sampling around the conditional mean</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "td112b3546f314b8f9d29dcddd3eb47bd";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t0c411dc5ac6e402b8b1ee102549fdaa3";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tf7ea6f825d3b443b85e86b59a541b62b","data","plot data",["x", "y0"],[[0.0, 13.003751747010476], [0.0, 13.003751747010476]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"td9edcac33818440eaaceb26bc0182b92","data","point",["x", "y0"],[[1.2962553209061312, 2.3610223707375577, 2.536242809956175, 1.7410063770839985, 12.003751747010476, 2.517882967398413, 0.8482050077583709, 3.387455732499573, 1.320840017084004, 1.486129522556813, 0.9527774085975229, 2.518051329745359, 2.246457872528358, 1.8381603408212384, 0.612044680137423, 1.3974523576296134, 3.54846344001079, 3.2590557384226795, 2.1658023049145076, 3.5146199188831693, 4.961083256082798, 2.5785331139397276, 6.4805749155212915, 8.498444888911411, 3.6511250780525093, 1.422686815895408, 1.7693276288890196, 1.9658298998212282, 1.4254989956346764, 2.299319033789925, 1.3240353134823983, 3.5785965583772166, 0.6062691523904472, 0.2619032592339972, 3.7589097871251114], [1.0, 2.0, 2.0, 0.0, 12.0, 1.0, 0.0, 5.0, 1.0, 3.0, 3.0, 2.0, 1.0, 2.0, 1.0, 2.0, 5.0, 2.0, 4.0, 8.0, 4.0, 3.0, 6.0, 5.0, 4.0, 0.0, 1.0, 1.0, 0.0, 2.0, 1.0, 5.0, 1.0, 1.0, 0.0]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tc08beb0e9d864bb2b2bf298fb05fd5fa",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 15.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 500.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t0c7d91fdd0824274920c9c02ce31226d",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 15.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 230.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


### A handoff to analysis

The [PGLM analysis notebook](pcm-pglm.md) explains fitting and diagnostics. The current fitter uses approximate pruning/IRLS updates; its objective is not the exact integrated likelihood of the latent generator above. This simulation is useful for measuring how that approximation behaves, but coefficient recovery is an empirical question rather than an algebraic guarantee.

The small handoff below examines convergence diagnostics after the simulated traits have been visualized. A recovery study would repeat the entire experiment over independent realizations and retain failures as well as successful fits.


```python
# Combine generated observations with the predictor table for analysis.
count_data = predictors.assign(count=poisson_sample["count"])
count_fit = tree.pcm.pglm(
    "count ~ size + habitat",
    data=count_data,
    family="poisson",
    link="log",
    lambda_=0.7,
)
pd.Series({
    "converged": count_fit.converged,
    "iterations": count_fit.irls_iterations,
    "message": count_fit.optimizer_message,
})
```




    converged                                                 False
    iterations                                                    3
    message       IRLS stalled: no improving step; approximate s...
    dtype: object



This realization reports a stalled IRLS update (`converged=False`). The diagnostic is part of the result: these coefficients should not be treated as a successfully converged fit. The simulator still supplies known, valid generative values, making such outcomes useful evidence when assessing the current approximation. See the analysis page for the objective and the meaning of its stopping diagnostics.

## Smaller example: binary occurrence

Use `binomial` (or its alias `bernoulli`) for one presence/absence observation per species. This interface does not specify a number of binomial trials. With a logit link, a coefficient of 0.8 multiplies the odds by $e^{0.8}\approx2.23$ per predictor unit; it does not add 0.8 to the probability.

Here, larger size raises the probability of occurrence. We set `sigma2=0` so the curve is the fixed predictor-to-probability relationship. The points remain random zeros and ones. The tree legend identifies observed occurrence, while the plot explains the probability used to sample each observation.


```python
occurrence = tree.pcm.simulate_pglm_trait(
    "present ~ size",
    betas={"Intercept": -0.2, "size": 0.8},
    family="binomial",
    link="logit",
    sigma2=0,
    data=predictors,
    return_latent=True,
    seed=61,
)
tree.set_node_data("occurrence", occurrence["present"].map({0: "absent", 1: "present"}), inplace=True)

canvas, axes, mark = tree.draw(
    width=600,
    height=350,
    layout="d",
    scale_bar=True,
    tip_labels_style={"font-size": 12},
    label="Binary occurrence sampled from size-dependent probabilities",
)
occurrence_mark = tree.annotate.add_tip_markers(axes, color="occurrence", size=9)
occurrence_legend = tree.annotate.add_legend_from_annotation_marker(
    axes,
    occurrence_mark,
    label="Occurrence",
)
```


<div class="toyplot" id="tfb527095360d49efa450b312de09fb5d" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="600.0px" height="350.0px" viewBox="0 0 600.0 350.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t0a655c8a27104b36b940495e4b710642"><g class="toyplot-coordinates-Cartesian" id="tddea7615e6ce49459195b1575f1666dd"><clipPath id="t06190bc4d62b49d4bb3f0c0808346da1"><rect x="34.99206228010679" y="50.0" width="500.0" height="250.0"></rect></clipPath><g clip-path="url(#t06190bc4d62b49d4bb3f0c0808346da1)"></g><g class="toyplot-coordinates-Axis" id="t7bb22a31c7714ac0a0b0b19b4b2f655b" transform="translate(34.99206228010679,300.0)rotate(-90.0)"><line x1="32.331134578006555" y1="0" x2="249.00027413178714" y2="0" style=""></line><g><line x1="32.331134578006555" y1="0" x2="32.331134578006555" y2="5.0" style=""></line><line x1="104.5541810959334" y1="0" x2="104.5541810959334" y2="5.0" style=""></line><line x1="176.77722761386022" y1="0" x2="176.77722761386022" y2="5.0" style=""></line><line x1="249.00027413178705" y1="0" x2="249.00027413178705" y2="5.0" style=""></line></g><g><g transform="translate(32.331134578006555,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(104.5541810959334,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(176.77722761386022,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(249.00027413178705,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t005daf81b6e340a68e23215d93c5d74f"><clipPath id="t9e431d5df15a4eaea31bbc0bc20f8228"><rect x="35.0" y="35.0" width="530.0" height="280.0"></rect></clipPath><g clip-path="url(#t9e431d5df15a4eaea31bbc0bc20f8228)"><g class="toytree-mark-Toytree" id="td31396eadb7b4764ba61e8606f1f4f78"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 66.1 232.1 L 57.2 232.1 L 57.2 267.7" id="36,0" style=""></path><path d="M 75.0 248.0 L 69.1 248.0 L 69.1 267.7" id="35,1" style=""></path><path d="M 75.0 248.0 L 81.0 248.0 L 81.0 267.7" id="35,2" style=""></path><path d="M 98.8 236.7 L 92.8 236.7 L 92.8 267.7" id="37,3" style=""></path><path d="M 98.8 236.7 L 104.7 236.7 L 104.7 267.7" id="37,4" style=""></path><path d="M 99.5 169.9 L 116.6 169.9 L 116.6 267.7" id="39,5" style=""></path><path d="M 134.4 239.5 L 128.5 239.5 L 128.5 267.7" id="40,6" style=""></path><path d="M 134.4 239.5 L 140.4 239.5 L 140.4 267.7" id="40,7" style=""></path><path d="M 143.3 192.1 L 152.3 192.1 L 152.3 267.7" id="41,8" style=""></path><path d="M 170.1 235.2 L 164.1 235.2 L 164.1 267.7" id="42,9" style=""></path><path d="M 170.1 235.2 L 176.0 235.2 L 176.0 267.7" id="42,10" style=""></path><path d="M 179.0 147.7 L 187.9 147.7 L 187.9 267.7" id="43,11" style=""></path><path d="M 205.7 198.8 L 199.8 198.8 L 199.8 267.7" id="45,12" style=""></path><path d="M 205.7 198.8 L 211.7 198.8 L 211.7 267.7" id="45,13" style=""></path><path d="M 232.5 208.2 L 223.5 208.2 L 223.5 267.7" id="47,14" style=""></path><path d="M 241.4 253.5 L 235.4 253.5 L 235.4 267.7" id="46,15" style=""></path><path d="M 241.4 253.5 L 247.3 253.5 L 247.3 267.7" id="46,16" style=""></path><path d="M 245.8 131.8 L 259.2 131.8 L 259.2 267.7" id="48,17" style=""></path><path d="M 277.0 234.8 L 271.1 234.8 L 271.1 267.7" id="50,18" style=""></path><path d="M 277.0 234.8 L 283.0 234.8 L 283.0 267.7" id="50,19" style=""></path><path d="M 285.9 233.1 L 294.8 233.1 L 294.8 267.7" id="51,20" style=""></path><path d="M 327.5 183.2 L 306.7 183.2 L 306.7 267.7" id="57,21" style=""></path><path d="M 324.6 262.8 L 318.6 262.8 L 318.6 267.7" id="52,22" style=""></path><path d="M 324.6 262.8 L 330.5 262.8 L 330.5 267.7" id="52,23" style=""></path><path d="M 333.5 250.9 L 342.4 250.9 L 342.4 267.7" id="53,24" style=""></path><path d="M 363.2 250.1 L 354.3 250.1 L 354.3 267.7" id="55,25" style=""></path><path d="M 372.1 255.6 L 366.1 255.6 L 366.1 267.7" id="54,26" style=""></path><path d="M 372.1 255.6 L 378.0 255.6 L 378.0 267.7" id="54,27" style=""></path><path d="M 395.8 174.3 L 389.9 174.3 L 389.9 267.7" id="58,28" style=""></path><path d="M 395.8 174.3 L 401.8 174.3 L 401.8 267.7" id="58,29" style=""></path><path d="M 419.6 196.6 L 413.7 196.6 L 413.7 267.7" id="59,30" style=""></path><path d="M 419.6 196.6 L 425.6 196.6 L 425.6 267.7" id="59,31" style=""></path><path d="M 443.4 232.3 L 437.4 232.3 L 437.4 267.7" id="63,32" style=""></path><path d="M 443.4 232.3 L 449.3 232.3 L 449.3 267.7" id="63,33" style=""></path><path d="M 313.8 51.0 L 461.2 51.0 L 461.2 267.7" id="68,34" style=""></path><path d="M 66.1 232.1 L 75.0 232.1 L 75.0 248.0" id="36,35" style=""></path><path d="M 82.4 223.3 L 66.1 223.3 L 66.1 232.1" id="38,36" style=""></path><path d="M 82.4 223.3 L 98.8 223.3 L 98.8 236.7" id="38,37" style=""></path><path d="M 99.5 169.9 L 82.4 169.9 L 82.4 223.3" id="39,38" style=""></path><path d="M 166.4 64.0 L 99.5 64.0 L 99.5 169.9" id="67,39" style=""></path><path d="M 143.3 192.1 L 134.4 192.1 L 134.4 239.5" id="41,40" style=""></path><path d="M 161.2 124.1 L 143.3 124.1 L 143.3 192.1" id="44,41" style=""></path><path d="M 179.0 147.7 L 170.1 147.7 L 170.1 235.2" id="43,42" style=""></path><path d="M 161.2 124.1 L 179.0 124.1 L 179.0 147.7" id="44,43" style=""></path><path d="M 233.3 90.4 L 161.2 90.4 L 161.2 124.1" id="66,44" style=""></path><path d="M 225.8 116.2 L 205.7 116.2 L 205.7 198.8" id="49,45" style=""></path><path d="M 232.5 208.2 L 241.4 208.2 L 241.4 253.5" id="47,46" style=""></path><path d="M 245.8 131.8 L 232.5 131.8 L 232.5 208.2" id="48,47" style=""></path><path d="M 225.8 116.2 L 245.8 116.2 L 245.8 131.8" id="49,48" style=""></path><path d="M 305.4 93.3 L 225.8 93.3 L 225.8 116.2" id="65,49" style=""></path><path d="M 285.9 233.1 L 277.0 233.1 L 277.0 234.8" id="51,50" style=""></path><path d="M 326.8 127.8 L 285.9 127.8 L 285.9 233.1" id="62,51" style=""></path><path d="M 333.5 250.9 L 324.6 250.9 L 324.6 262.8" id="53,52" style=""></path><path d="M 348.3 213.4 L 333.5 213.4 L 333.5 250.9" id="56,53" style=""></path><path d="M 363.2 250.1 L 372.1 250.1 L 372.1 255.6" id="55,54" style=""></path><path d="M 348.3 213.4 L 363.2 213.4 L 363.2 250.1" id="56,55" style=""></path><path d="M 327.5 183.2 L 348.3 183.2 L 348.3 213.4" id="57,56" style=""></path><path d="M 367.6 171.4 L 327.5 171.4 L 327.5 183.2" id="61,57" style=""></path><path d="M 407.7 173.0 L 395.8 173.0 L 395.8 174.3" id="60,58" style=""></path><path d="M 407.7 173.0 L 419.6 173.0 L 419.6 196.6" id="60,59" style=""></path><path d="M 367.6 171.4 L 407.7 171.4 L 407.7 173.0" id="61,60" style=""></path><path d="M 326.8 127.8 L 367.6 127.8 L 367.6 171.4" id="62,61" style=""></path><path d="M 385.1 127.6 L 326.8 127.6 L 326.8 127.8" id="64,62" style=""></path><path d="M 385.1 127.6 L 443.4 127.6 L 443.4 232.3" id="64,63" style=""></path><path d="M 305.4 93.3 L 385.1 93.3 L 385.1 127.6" id="65,64" style=""></path><path d="M 233.3 90.4 L 305.4 90.4 L 305.4 93.3" id="66,65" style=""></path><path d="M 166.4 64.0 L 233.3 64.0 L 233.3 90.4" id="67,66" style=""></path><path d="M 313.8 51.0 L 166.4 51.0 L 166.4 64.0" id="68,67" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(57.1921,267.669)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(69.0747,267.669)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(80.9574,267.669)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(92.84,267.669)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(104.723,267.669)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(116.605,267.669)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(128.488,267.669)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(140.371,267.669)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(152.253,267.669)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(164.136,267.669)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(176.019,267.669)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(187.901,267.669)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r34</text></g><g class="toytree-TipLabel" transform="translate(199.784,267.669)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(211.666,267.669)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r33</text></g><g class="toytree-TipLabel" transform="translate(223.549,267.669)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r32</text></g><g class="toytree-TipLabel" transform="translate(235.432,267.669)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(247.314,267.669)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(259.197,267.669)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(271.08,267.669)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(282.962,267.669)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r30</text></g><g class="toytree-TipLabel" transform="translate(294.845,267.669)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(306.728,267.669)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(318.61,267.669)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r28</text></g><g class="toytree-TipLabel" transform="translate(330.493,267.669)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(342.376,267.669)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(354.258,267.669)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(366.141,267.669)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(378.023,267.669)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r29</text></g><g class="toytree-TipLabel" transform="translate(389.906,267.669)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(401.789,267.669)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(413.671,267.669)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(425.554,267.669)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r31</text></g><g class="toytree-TipLabel" transform="translate(437.437,267.669)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(449.319,267.669)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(461.202,267.669)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g></g></g><g class="toytree-Annotation-Markers" id="t17fa3187116148d9812d5aa67e359483" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Mark-0" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(57.1921,267.669)"><circle r="4.5"></circle></g><g id="Mark-1" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(69.0747,267.669)"><circle r="4.5"></circle></g><g id="Mark-2" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(80.9574,267.669)"><circle r="4.5"></circle></g><g id="Mark-3" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(92.84,267.669)"><circle r="4.5"></circle></g><g id="Mark-4" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(104.723,267.669)"><circle r="4.5"></circle></g><g id="Mark-5" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(116.605,267.669)"><circle r="4.5"></circle></g><g id="Mark-6" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(128.488,267.669)"><circle r="4.5"></circle></g><g id="Mark-7" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(140.371,267.669)"><circle r="4.5"></circle></g><g id="Mark-8" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(152.253,267.669)"><circle r="4.5"></circle></g><g id="Mark-9" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(164.136,267.669)"><circle r="4.5"></circle></g><g id="Mark-10" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(176.019,267.669)"><circle r="4.5"></circle></g><g id="Mark-11" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(187.901,267.669)"><circle r="4.5"></circle></g><g id="Mark-12" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(199.784,267.669)"><circle r="4.5"></circle></g><g id="Mark-13" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(211.666,267.669)"><circle r="4.5"></circle></g><g id="Mark-14" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(223.549,267.669)"><circle r="4.5"></circle></g><g id="Mark-15" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(235.432,267.669)"><circle r="4.5"></circle></g><g id="Mark-16" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(247.314,267.669)"><circle r="4.5"></circle></g><g id="Mark-17" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(259.197,267.669)"><circle r="4.5"></circle></g><g id="Mark-18" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(271.08,267.669)"><circle r="4.5"></circle></g><g id="Mark-19" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(282.962,267.669)"><circle r="4.5"></circle></g><g id="Mark-20" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(294.845,267.669)"><circle r="4.5"></circle></g><g id="Mark-21" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(306.728,267.669)"><circle r="4.5"></circle></g><g id="Mark-22" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(318.61,267.669)"><circle r="4.5"></circle></g><g id="Mark-23" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(330.493,267.669)"><circle r="4.5"></circle></g><g id="Mark-24" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(342.376,267.669)"><circle r="4.5"></circle></g><g id="Mark-25" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(354.258,267.669)"><circle r="4.5"></circle></g><g id="Mark-26" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(366.141,267.669)"><circle r="4.5"></circle></g><g id="Mark-27" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(378.023,267.669)"><circle r="4.5"></circle></g><g id="Mark-28" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(389.906,267.669)"><circle r="4.5"></circle></g><g id="Mark-29" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(401.789,267.669)"><circle r="4.5"></circle></g><g id="Mark-30" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(413.671,267.669)"><circle r="4.5"></circle></g><g id="Mark-31" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(425.554,267.669)"><circle r="4.5"></circle></g><g id="Mark-32" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(437.437,267.669)"><circle r="4.5"></circle></g><g id="Mark-33" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(449.319,267.669)"><circle r="4.5"></circle></g><g id="Mark-34" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(461.202,267.669)"><circle r="4.5"></circle></g></g><g id="t4d50cff917294e15ac4e92cc9a74af02" class="toytree-Annotation-Legend" transform="translate(488.1150043816149,152.13429564510318)"><g transform="translate(5.0,7.199999999999999)" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,7.199999999999999)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">absent</text></g><g transform="translate(5.0,29.599999999999998)" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,29.599999999999998)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">present</text></g><g transform="translate(28.635,-15.2)"><text x="-33.348" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Occurrence</text></g></g></g><g transform="translate(300.0,42.0)"><text x="-205.779" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Binary occurrence sampled from size-dependent probabilities</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t0a655c8a27104b36b940495e4b710642";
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
        })(modules["toyplot.coordinates.Axis"],"t7bb22a31c7714ac0a0b0b19b4b2f655b",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0138422001897247, "min": -0.4476567541356966}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



```python
# Sort the predictor only for drawing the probability curve.
order = np.argsort(predictors["size"].to_numpy())
canvas = toyplot.Canvas(width=600, height=320)
axes = canvas.cartesian(
    xlabel="Centered size",
    ylabel="Probability / observed 0 or 1",
    label="A logit link changes odds, with probabilities bounded by 0 and 1",
    ymin=-0.05,
    ymax=1.05,
)
axes.plot(predictors["size"].iloc[order], occurrence["mu"].iloc[order], color="darkcyan")
axes.scatterplot(predictors["size"], occurrence["present"], color="#CC6677", size=7);
```


<div class="toyplot" id="t78395a811e4642b48d3412eb427e5369" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="600.0px" height="320.0px" viewBox="0 0 600.0 320.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t10ceca9d7f4e4257a35155f3cfb4083c"><g class="toyplot-coordinates-Cartesian" id="t15e002b1f5694b2f926e38348ec0de1f"><clipPath id="t6d35e521d464406c8438f13f73182cdd"><rect x="40.0" y="40.0" width="520.0" height="240.0"></rect></clipPath><g clip-path="url(#t6d35e521d464406c8438f13f73182cdd)"><g class="toyplot-mark-Plot" style="fill:none" id="t9278b2806a0343e5a15c5a24c65d6c71"><g class="toyplot-Series"><path d="M 77.20181864393763 251.6502365289938 L 107.88807956004673 248.8838390352184 L 205.88480187112987 233.34770762475722 L 268.14024937542564 215.8863849505257 L 273.7137504725511 213.97983818993464 L 280.6774742585598 211.51763283654898 L 297.0875022582133 205.36978424930956 L 316.10000351134266 197.668543387967 L 321.27657122290395 195.47155331318234 L 323.6802267146535 194.43774875789492 L 348.1613751179571 183.46458997208336 L 352.1976242111935 181.58737114395552 L 355.83521346936186 179.88173990595894 L 358.7162960616826 178.52217200338328 L 378.6861205810046 168.93000077065506 L 388.7777881179193 164.00709714331617 L 391.945604954293 162.4566161801371 L 392.57371985245226 162.14902253434394 L 396.03443782465723 160.45370436558608 L 396.5176241249521 160.21696062741432 L 396.6050783254404 160.1741109080841 L 417.8650409819241 149.79304873139853 L 444.57372178035894 137.08515182020153 L 448.95816243634135 135.05999276697753 L 454.2606824352634 132.63974800541683 L 457.17431201651965 131.32425316599253 L 457.91266409472166 130.99257704185774 L 470.35597542555877 125.51244850779898 L 473.6291685193002 124.10732651447657 L 476.0305795837288 123.08664797107936 L 478.45496191879147 122.06516094194434 L 484.7639258581755 119.45029702257355 L 488.80457060680914 117.8094249440772 L 512.0403703603505 108.91667970187169 L 546.7134187989152 97.46495411979598" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Point" id="tcd6d2d5949f94ee9bc045b5a052c5391"><g class="toyplot-Series"><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(448.95816243634135, 60.000000000000014)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(488.80457060680914, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(457.17431201651965, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(473.6291685193002, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(546.7134187989152, 60.000000000000014)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(454.2606824352634, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(280.6774742585598, 60.000000000000014)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(316.10000351134266, 60.000000000000014)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(378.6861205810046, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(268.14024937542564, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(323.6802267146535, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(396.5176241249521, 60.000000000000014)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(444.57372178035894, 60.000000000000014)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(512.0403703603505, 60.000000000000014)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(358.7162960616826, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(470.35597542555877, 60.000000000000014)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(484.7639258581755, 60.000000000000014)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(457.91266409472166, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(396.03443782465723, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(388.7777881179193, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(417.8650409819241, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(355.83521346936186, 60.000000000000014)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(476.0305795837288, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(478.45496191879147, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(396.6050783254404, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(321.27657122290395, 60.000000000000014)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(352.1976242111935, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(348.1613751179571, 60.000000000000014)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(205.88480187112987, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(297.0875022582133, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(273.7137504725511, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(391.945604954293, 60.000000000000014)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(107.88807956004673, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(77.20181864393763, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(392.57371985245226, 260.0)"><circle r="3.5"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="t227023eeeb494b7dacad359b2d7f2354" transform="translate(50.0,270.0)translate(0,10.0)"><line x1="27.201818643937628" y1="0" x2="496.7134187989152" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-4</text></g><g transform="translate(163.27549611563543,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-2</text></g><g transform="translate(326.55099223127087,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(489.8264883469063,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g><g transform="translate(250.0,22)"><text x="-39.012" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Centered size</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t4a620519d6744d3d9b78d241450b14b3" transform="translate(50.0,270.0)rotate(-90.0)translate(0,-10.0)"><line x1="10.0" y1="0" x2="209.99999999999997" y2="0" style=""></line><g><g transform="translate(10.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.0</text></g><g transform="translate(110.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(209.99999999999997,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.0</text></g></g><g transform="translate(110.0,-22)"><text x="-80.364" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Probability / observed 0 or 1</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(300.0,42.0)"><text x="-213.94100000000003" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">A logit link changes odds, with probabilities bounded by 0 and 1</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t78395a811e4642b48d3412eb427e5369";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t10ceca9d7f4e4257a35155f3cfb4083c";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t9278b2806a0343e5a15c5a24c65d6c71","data","plot data",["x", "y0"],[[-3.6667985179518587, -3.2909152819961536, -2.0905303541600793, -1.3279487177802394, -1.2596775903946797, -1.1743772979236424, -0.973367000725935, -0.7404783958165463, -0.677069398940552, -0.647626456809821, -0.3477511052020641, -0.2983101396039213, -0.2537524522018611, -0.21846139309180024, 0.026153689935464963, 0.14976890197888723, 0.1885722363644735, 0.19626616366039065, 0.23865731303107163, 0.24457597580399115, 0.24564722289947005, 0.5060655117702862, 0.8332264322248675, 0.8869324782671618, 0.9518842943702555, 0.9875740292119459, 0.9966182776848347, 1.149039328324601, 1.1891334413006631, 1.2185488909126236, 1.2482457210278497, 1.3255257059548702, 1.3750205149710608, 1.659641297713442, 2.0843596328395955], [0.0417488173550311, 0.05558080482390802, 0.13326146187621393, 0.2205680752473716, 0.23010080905032673, 0.24241183581725512, 0.2731510787534523, 0.31165728306016505, 0.3226422334340883, 0.3278112562105254, 0.3826770501395832, 0.3920631442802225, 0.4005913004702053, 0.4073891399830837, 0.45534999614672467, 0.47996451428341924, 0.4877169190993145, 0.48925488732828026, 0.4977314781720696, 0.49891519686292835, 0.4991294454595796, 0.5510347563430072, 0.6145742408989923, 0.6247000361651124, 0.6368012599729159, 0.6433787341700374, 0.6450371147907114, 0.6724377574610051, 0.6794633674276171, 0.6845667601446033, 0.6896741952902783, 0.7027485148871323, 0.710952875279614, 0.7554166014906415, 0.8126752294010201]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tcd6d2d5949f94ee9bc045b5a052c5391","data","point",["x", "y0"],[[0.8869324782671618, 1.3750205149710608, 0.9875740292119459, 1.1891334413006631, 2.0843596328395955, 0.9518842943702555, -1.1743772979236424, -0.7404783958165463, 0.026153689935464963, -1.3279487177802394, -0.647626456809821, 0.24457597580399115, 0.8332264322248675, 1.659641297713442, -0.21846139309180024, 1.149039328324601, 1.3255257059548702, 0.9966182776848347, 0.23865731303107163, 0.14976890197888723, 0.5060655117702862, -0.2537524522018611, 1.2185488909126236, 1.2482457210278497, 0.24564722289947005, -0.677069398940552, -0.2983101396039213, -0.3477511052020641, -2.0905303541600793, -0.973367000725935, -1.2596775903946797, 0.1885722363644735, -3.2909152819961536, -3.6667985179518587, 0.19626616366039065], [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t227023eeeb494b7dacad359b2d7f2354",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.124617739895135, "min": -4.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 500.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t4a620519d6744d3d9b78d241450b14b3",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.05, "min": -0.05}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 220.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Smaller example: overdispersed counts

Poisson sampling forces conditional variance to equal the conditional mean. Counts of occupied sites or resource types may vary more than this, even after accounting for predictors and latent phylogenetic variation. A negative-binomial model adds conditional dispersion through `alpha`.

At mean 4, `alpha=0.7` gives conditional variance $4+0.7\times4^2=15.2$, compared with 4 for Poisson sampling. The two simulations below have the same conditional means and no latent residual, allowing the plot to isolate this difference. A small realization need not reproduce the ordering of variances exactly.


```python
# Share the same mean model; vary only the observation family.
count_examples = {}
for family, parameters, seed in [
    ("poisson", None, 70),
    ("negative_binomial", {"alpha": 0.7}, 71),
]:
    count_examples[family] = tree.pcm.simulate_pglm_trait(
        "sites ~ size",
        betas={"Intercept": 1.2, "size": 0.4},
        family=family,
        link="log",
        family_params=parameters,
        sigma2=0,
        data=predictors,
        return_latent=True,
        seed=seed,
    )

canvas = toyplot.Canvas(width=600, height=340)
axes = canvas.cartesian(
    bounds=(60, 410, 40, 285),
    xlabel="Conditional expected sites",
    ylabel="Observed sites",
    label="Extra variation with negative-binomial sampling",
)
entries = []
for family, color in [("poisson", "#4477AA"), ("negative_binomial", "#CC6677")]:
    sample = count_examples[family]
    points = axes.scatterplot(sample["mu"], sample["sites"], color=color, size=7)
    entries.append((family.replace("negative_binomial", "NB: alpha 0.7"), points))
legend = canvas.legend(entries, bounds=(420, 595, 90, 165))
```


<div class="toyplot" id="tbb1b1555571f41d5b424208cf22c29ea" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="600.0px" height="340.0px" viewBox="0 0 600.0 340.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t3e6224a915364c1b83cb86c0497ad87d"><g class="toyplot-coordinates-Cartesian" id="t43d15a7ab3b744e0a99b784703f9206b"><clipPath id="td2623e275d1b4921b320de5788b8caf7"><rect x="50.0" y="30.0" width="370.0" height="265.0"></rect></clipPath><g clip-path="url(#td2623e275d1b4921b320de5788b8caf7)"><g class="toyplot-mark-Point" id="t298ccc7580c04a5c85512685708730fb"><g class="toyplot-Series"><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(274.8638681993507, 223.68094701240136)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(321.18784761409023, 281.68545659526495)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(283.6900250604905, 262.3506200676438)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(302.4717094809397, 262.3506200676438)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(406.8788273540515, 243.01578354002254)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(280.5193360470542, 262.3506200676438)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(154.20570533601685, 272.01803833145436)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(172.06065719502226, 262.3506200676438)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(212.27576813324328, 243.01578354002254)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(148.5929406681846, 262.3506200676438)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(176.30093306339867, 262.3506200676438)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(226.17842415613853, 243.01578354002254)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(270.2972987766782, 214.01352874859072)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(352.68243574783185, 233.34836527621198)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(198.0819166390429, 262.3506200676438)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(298.61405080024105, 233.34836527621198)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(316.0677217289893, 185.01127395715898)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(284.5007338937415, 243.01578354002254)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(225.78546787373614, 223.68094701240136)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(219.99446580374436, 185.01127395715898)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(244.50155097717206, 223.68094701240136)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(196.14638732360493, 223.68094701240136)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(305.3415254989101, 243.01578354002254)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(308.27324985094054, 223.68094701240136)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(226.24964667611576, 214.01352874859072)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(174.93927041625807, 252.68320180383313)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(193.7413364236975, 252.68320180383313)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(191.12239802330052, 262.3506200676438)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(125.30179493693853, 281.68545659526495)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(162.09307169400753, 272.01803833145436)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(151.04561357032745, 252.68320180383313)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(222.49716568240683, 243.01578354002254)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(100.40144502685916, 272.01803833145436)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(94.76156275920289, 272.01803833145436)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(222.9980325651766, 243.01578354002254)"><circle r="3.5"></circle></g></g></g><g class="toyplot-mark-Point" id="t4fae688c400645f38f06e4d4c38ece5e"><g class="toyplot-Series"><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(274.8638681993507, 252.68320180383313)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(321.18784761409023, 243.01578354002254)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(283.6900250604905, 243.01578354002254)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(302.4717094809397, 252.68320180383313)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(406.8788273540515, 49.66741826381062)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(280.5193360470542, 262.3506200676438)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(154.20570533601685, 262.3506200676438)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(172.06065719502226, 272.01803833145436)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(212.27576813324328, 262.3506200676438)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(148.5929406681846, 243.01578354002254)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(176.30093306339867, 281.68545659526495)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(226.17842415613853, 281.68545659526495)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(270.2972987766782, 281.68545659526495)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(352.68243574783185, 281.68545659526495)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(198.0819166390429, 272.01803833145436)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(298.61405080024105, 272.01803833145436)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(316.0677217289893, 252.68320180383313)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(284.5007338937415, 281.68545659526495)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(225.78546787373614, 252.68320180383313)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(219.99446580374436, 252.68320180383313)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(244.50155097717206, 281.68545659526495)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(196.14638732360493, 252.68320180383313)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(305.3415254989101, 272.01803833145436)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(308.27324985094054, 194.67869222096957)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(226.24964667611576, 252.68320180383313)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(174.93927041625807, 272.01803833145436)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(193.7413364236975, 194.67869222096957)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(191.12239802330052, 281.68545659526495)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(125.30179493693853, 252.68320180383313)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(162.09307169400753, 272.01803833145436)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(151.04561357032745, 281.68545659526495)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(222.49716568240683, 262.3506200676438)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(100.40144502685916, 272.01803833145436)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(94.76156275920289, 281.68545659526495)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(222.9980325651766, 272.01803833145436)"><circle r="3.5"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="tf57488de5ab64b869562da06db815f06" transform="translate(60.0,285.0)translate(0,10.0)"><line x1="34.761562759202896" y1="0" x2="346.87882735405157" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(113.46817453073884,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(226.93634906147767,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(340.40452359221655,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">8</text></g></g><g transform="translate(175.0,22)"><text x="-76.02" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Conditional expected sites</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t16c219f2993f48f5a54997ba507b3c98" transform="translate(60.0,285.0)rotate(-90.0)translate(0,-10.0)"><line x1="3.3145434047350624" y1="0" x2="235.33258173618938" y2="0" style=""></line><g><g transform="translate(3.3145434047350624,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(51.65163472378805,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(99.98872604284105,-6)"><text x="-5.56" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text></g><g transform="translate(148.32581736189405,-6)"><text x="-5.56" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">15</text></g><g transform="translate(196.662908680947,-6)"><text x="-5.56" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">20</text></g><g transform="translate(245.0,-6)"><text x="-5.56" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">25</text></g></g><g transform="translate(122.5,-22)"><text x="-43.02" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Observed sites</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(235.0,32.0)"><text x="-158.711" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Extra variation with negative-binomial sampling</text></g></g><g class="toyplot-coordinates-Table" id="te02f836609d04d3c973f55154d36ceb2"><g transform="translate(502.5,108.75)"><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" transform="translate(-5.55, -4.440892098500626e-16)"><circle r="5.55"></circle></g></g><g transform="translate(512.5,108.75)"><text x="0" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">poisson</text></g><g transform="translate(502.5,146.25)"><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" transform="translate(-5.55, -4.440892098500626e-16)"><circle r="5.55"></circle></g></g><g transform="translate(512.5,146.25)"><text x="0" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">NB: alpha 0.7</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "tbb1b1555571f41d5b424208cf22c29ea";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t3e6224a915364c1b83cb86c0497ad87d";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t298ccc7580c04a5c85512685708730fb","data","point",["x", "y0"],[[4.734011741352713, 5.7546498984024295, 4.928475010406822, 5.342284532286483, 7.642645807703575, 4.858616456972146, 2.0755975348509783, 2.468988719930995, 3.355032562280081, 1.9519336817255424, 2.5624130630543553, 3.6613443558819294, 4.633398299707996, 6.4485578656362215, 3.0423049725197644, 5.257290244314273, 5.6418401632878075, 4.946337041690126, 3.6526865034923164, 3.525095615255567, 4.06505065716004, 2.9996602105976966, 5.405514068450232, 5.470107606773973, 3.662913573864675, 2.5324120814405253, 2.9466706628709045, 2.8889686153314096, 1.4387689589394093, 2.249376799182361, 2.005972466439542, 3.580236624816456, 0.8901492685932457, 0.7658879439755569, 3.591272029343787], [6.0, 0.0, 2.0, 2.0, 4.0, 2.0, 1.0, 2.0, 4.0, 2.0, 2.0, 4.0, 7.0, 5.0, 2.0, 5.0, 10.0, 4.0, 6.0, 10.0, 6.0, 6.0, 4.0, 6.0, 7.0, 3.0, 3.0, 2.0, 0.0, 1.0, 3.0, 4.0, 1.0, 1.0, 4.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t4fae688c400645f38f06e4d4c38ece5e","data","point",["x", "y0"],[[4.734011741352713, 5.7546498984024295, 4.928475010406822, 5.342284532286483, 7.642645807703575, 4.858616456972146, 2.0755975348509783, 2.468988719930995, 3.355032562280081, 1.9519336817255424, 2.5624130630543553, 3.6613443558819294, 4.633398299707996, 6.4485578656362215, 3.0423049725197644, 5.257290244314273, 5.6418401632878075, 4.946337041690126, 3.6526865034923164, 3.525095615255567, 4.06505065716004, 2.9996602105976966, 5.405514068450232, 5.470107606773973, 3.662913573864675, 2.5324120814405253, 2.9466706628709045, 2.8889686153314096, 1.4387689589394093, 2.249376799182361, 2.005972466439542, 3.580236624816456, 0.8901492685932457, 0.7658879439755569, 3.591272029343787], [3.0, 4.0, 4.0, 3.0, 24.0, 2.0, 2.0, 1.0, 2.0, 4.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 3.0, 0.0, 3.0, 3.0, 0.0, 3.0, 1.0, 9.0, 3.0, 1.0, 9.0, 0.0, 3.0, 1.0, 0.0, 2.0, 1.0, 0.0, 1.0]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tf57488de5ab64b869562da06db815f06",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 7.711413386340855, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 350.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t16c219f2993f48f5a54997ba507b3c98",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 25.0, "min": -0.34285714285714286}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 245.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Smaller example: positive continuous measurements

A Gamma response can represent a positive duration or expenditure. With the log link used here, a one-unit increase in size multiplies the conditional expected duration by $e^{-0.3}\approx0.74$. A Gamma dispersion of 0.4 implies a conditional coefficient of variation $\sqrt{0.4}\approx0.63$, because variance scales as the square of the mean.

The drawing shows simulated durations as bars. Although the Gaussian latent predictor can be negative, the log inverse link and Gamma observation distribution keep means and observations positive.


```python
duration = tree.pcm.simulate_pglm_trait(
    "duration ~ size",
    betas={"Intercept": 0.7, "size": -0.3},
    family="gamma",
    link="log",
    family_params={"dispersion": 0.4},
    lambda_=0.7,
    sigma2=0.3,
    data=predictors,
    return_latent=True,
    seed=72,
)
tree.set_node_data("duration", duration["duration"], inplace=True)

canvas, axes, mark = tree.draw(
    width=600,
    height=390,
    layout="d",
    scale_bar=True,
    tip_labels_style={"font-size": 12},
    label="Positive durations sampled under a Gamma/log model",
)
duration_mark = tree.annotate.add_tip_bars(axes, data="duration", depth=80, color="darkcyan")
duration_scale = tree.annotate.add_axes_scale_bar_to_mark(axes, duration_mark, label="Duration (days)")
```


<div class="toyplot" id="t8006ef2230f94cd8a864060034ef144b" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="600.0px" height="390.0px" viewBox="0 0 600.0 390.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t6b368a05607c4d35a3097d6e6ed5bb06"><g class="toyplot-coordinates-Cartesian" id="taba6b6725dc947858109b49fad6f5a17"><clipPath id="tc01c1ee42c7d4dc68d044f06e98c5e5a"><rect x="34.999999999175884" y="50.0" width="500.0" height="290.0"></rect></clipPath><g clip-path="url(#tc01c1ee42c7d4dc68d044f06e98c5e5a)"></g><g class="toyplot-coordinates-Axis" id="t5ed31ea86f9549948bb2fc427965184f" transform="translate(34.999999999175884,340.0)rotate(-90.0)"><line x1="121.92281164493416" y1="0" x2="289.0034100731982" y2="0" style=""></line><g><line x1="121.92281164493416" y1="0" x2="121.92281164493416" y2="5.0" style=""></line><line x1="177.6163444543555" y1="0" x2="177.6163444543555" y2="5.0" style=""></line><line x1="233.30987726377685" y1="0" x2="233.30987726377685" y2="5.0" style=""></line><line x1="289.0034100731982" y1="0" x2="289.0034100731982" y2="5.0" style=""></line></g><g><g transform="translate(121.92281164493416,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(177.6163444543555,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(233.30987726377685,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(289.0034100731982,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t1531c3645e5f4e208e7ea0f1c7885419"><clipPath id="t09cdad97db8e48919a340a662ba646ee"><rect x="34.999999999175884" y="260.41718835506583" width="497.02588235462827" height="80.0"></rect></clipPath><g clip-path="url(#t09cdad97db8e48919a340a662ba646ee)"></g><g class="toyplot-coordinates-Axis" id="tcb0c67d6c06845b6810874efeadc16da" transform="translate(34.999999999175884,340.41718835506583)rotate(-90.0)"><line x1="0" y1="0" x2="80.0" y2="0" style=""></line><g><line x1="80.0" y1="0" x2="80.0" y2="5.0" style=""></line><line x1="54.13983598794745" y1="0" x2="54.13983598794745" y2="5.0" style=""></line><line x1="28.279671975894914" y1="0" x2="28.279671975894914" y2="5.0" style=""></line><line x1="2.4195079638423698" y1="0" x2="2.4195079638423698" y2="5.0" style=""></line></g><g><g transform="translate(80.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(54.13983598794745,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(28.279671975894914,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">6</text></g><g transform="translate(2.4195079638423698,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">9</text></g></g><g transform="translate(40.0,-22)"><text x="-44.004" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Duration (days)</text></g></g></g><g class="toyplot-coordinates-Cartesian" id="t8aa159fd3a464879b0fbdd0bec36bd95"><clipPath id="t82c8e68cbd35485e9a45c05a81c78ccd"><rect x="35.0" y="35.0" width="530.0" height="320.0"></rect></clipPath><g clip-path="url(#t82c8e68cbd35485e9a45c05a81c78ccd)"><g class="toytree-Annotation-TipBars" id="t1a0db173d9e14404a339c26683551e51" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipBar-0" d="M 51.487059 260.41719 L 62.912941 260.41719 L 62.912941 278.08675 L 51.487059 278.08675 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r19: 2.04982070036</title></path><path id="TipBar-1" d="M 65.769412 260.41719 L 77.195294 260.41719 L 77.195294 267.58703 L 65.769412 267.58703 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r16: 0.831762891178</title></path><path id="TipBar-2" d="M 80.051765 260.41719 L 91.477647 260.41719 L 91.477647 261.76645 L 80.051765 261.76645 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r0: 0.156525375362</title></path><path id="TipBar-3" d="M 94.334118 260.41719 L 105.76 260.41719 L 105.76 265.38744 L 94.334118 265.38744 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r21: 0.576592007248</title></path><path id="TipBar-4" d="M 108.61647 260.41719 L 120.04235 260.41719 L 120.04235 267.56462 L 108.61647 267.56462 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r22: 0.829163686137</title></path><path id="TipBar-5" d="M 122.89882 260.41719 L 134.32471 260.41719 L 134.32471 281.26462 L 122.89882 281.26462 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r1: 2.41848077594</title></path><path id="TipBar-6" d="M 137.18118 260.41719 L 148.60706 260.41719 L 148.60706 280.14547 L 137.18118 280.14547 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r14: 2.28864925682</title></path><path id="TipBar-7" d="M 151.46353 260.41719 L 162.88941 260.41719 L 162.88941 284.72486 L 151.46353 284.72486 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r12: 2.81989774244</title></path><path id="TipBar-8" d="M 165.74588 260.41719 L 177.17176 260.41719 L 177.17176 274.28154 L 165.74588 274.28154 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r23: 1.60838371688</title></path><path id="TipBar-9" d="M 180.02824 260.41719 L 191.45412 260.41719 L 191.45412 281.23701 L 180.02824 281.23701 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r9: 2.41527751774</title></path><path id="TipBar-10" d="M 194.31059 260.41719 L 205.73647 260.41719 L 205.73647 265.17778 L 194.31059 265.17778 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r7: 0.55226911775</title></path><path id="TipBar-11" d="M 208.59294 260.41719 L 220.01882 260.41719 L 220.01882 270.70249 L 208.59294 270.70249 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r34: 1.19318288731</title></path><path id="TipBar-12" d="M 222.87529 260.41719 L 234.30118 260.41719 L 234.30118 311.69334 L 222.87529 311.69334 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r27: 5.94847166615</title></path><path id="TipBar-13" d="M 237.15765 260.41719 L 248.58353 260.41719 L 248.58353 267.68369 L 237.15765 267.68369 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r33: 0.842976648633</title></path><path id="TipBar-14" d="M 251.44 260.41719 L 262.86588 260.41719 L 262.86588 340.41719 L 251.44 340.41719 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r32: 9.28068359845</title></path><path id="TipBar-15" d="M 265.72235 260.41719 L 277.14824 260.41719 L 277.14824 265.69688 L 265.72235 265.69688 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r6: 0.612489622173</title></path><path id="TipBar-16" d="M 280.00471 260.41719 L 291.43059 260.41719 L 291.43059 275.22568 L 280.00471 275.22568 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r26: 1.71791109956</title></path><path id="TipBar-17" d="M 294.28706 260.41719 L 305.71294 260.41719 L 305.71294 265.09806 L 294.28706 265.09806 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r13: 0.543021518382</title></path><path id="TipBar-18" d="M 308.56941 260.41719 L 319.99529 260.41719 L 319.99529 270.31443 L 308.56941 270.31443 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r24: 1.148164525</title></path><path id="TipBar-19" d="M 322.85176 260.41719 L 334.27765 260.41719 L 334.27765 268.612 L 322.85176 268.612 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r30: 0.950668585184</title></path><path id="TipBar-20" d="M 337.13412 260.41719 L 348.56 260.41719 L 348.56 268.05955 L 337.13412 268.05955 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r8: 0.886578694211</title></path><path id="TipBar-21" d="M 351.41647 260.41719 L 362.84235 260.41719 L 362.84235 269.352 L 351.41647 269.352 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r2: 1.03651440728</title></path><path id="TipBar-22" d="M 365.69882 260.41719 L 377.12471 260.41719 L 377.12471 265.07593 L 365.69882 265.07593 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r28: 0.540454082169</title></path><path id="TipBar-23" d="M 379.98118 260.41719 L 391.40706 260.41719 L 391.40706 262.07195 L 379.98118 262.07195 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r18: 0.191966285632</title></path><path id="TipBar-24" d="M 394.26353 260.41719 L 405.68941 260.41719 L 405.68941 262.93691 L 394.26353 262.93691 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r5: 0.292309631758</title></path><path id="TipBar-25" d="M 408.54588 260.41719 L 419.97176 260.41719 L 419.97176 277.02185 L 408.54588 277.02185 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r10: 1.92628298202</title></path><path id="TipBar-26" d="M 422.82824 260.41719 L 434.25412 260.41719 L 434.25412 270.81183 L 422.82824 270.81183 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r3: 1.20586682313</title></path><path id="TipBar-27" d="M 437.11059 260.41719 L 448.53647 260.41719 L 448.53647 272.6315 L 437.11059 272.6315 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r29: 1.41696475662</title></path><path id="TipBar-28" d="M 451.39294 260.41719 L 462.81882 260.41719 L 462.81882 303.49985 L 451.39294 303.49985 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r20: 4.99795715368</title></path><path id="TipBar-29" d="M 465.67529 260.41719 L 477.10118 260.41719 L 477.10118 278.43387 L 465.67529 278.43387 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r17: 2.09008931058</title></path><path id="TipBar-30" d="M 479.95765 260.41719 L 491.38353 260.41719 L 491.38353 269.85028 L 479.95765 269.85028 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r4: 1.09431903299</title></path><path id="TipBar-31" d="M 494.24 260.41719 L 505.66588 260.41719 L 505.66588 276.06439 L 494.24 276.06439 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r31: 1.81520933528</title></path><path id="TipBar-32" d="M 508.52235 260.41719 L 519.94824 260.41719 L 519.94824 275.71603 L 508.52235 275.71603 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r11: 1.77479678115</title></path><path id="TipBar-33" d="M 522.80471 260.41719 L 534.23059 260.41719 L 534.23059 297.66106 L 522.80471 297.66106 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r25: 4.32060692431</title></path><path id="TipBar-34" d="M 537.08706 260.41719 L 548.51294 260.41719 L 548.51294 294.76673 L 537.08706 294.76673 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r15: 3.98484077764</title></path></g><g class="toytree-mark-Toytree" id="t4d14b7340a6348329d6f3dfb1abc735d"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 67.9 190.7 L 57.2 190.7 L 57.2 218.1" id="36,0" style=""></path><path d="M 78.6 202.9 L 71.5 202.9 L 71.5 218.1" id="35,1" style=""></path><path d="M 78.6 202.9 L 85.8 202.9 L 85.8 218.1" id="35,2" style=""></path><path d="M 107.2 194.2 L 100.0 194.2 L 100.0 218.1" id="37,3" style=""></path><path d="M 107.2 194.2 L 114.3 194.2 L 114.3 218.1" id="37,4" style=""></path><path d="M 108.1 142.7 L 128.6 142.7 L 128.6 218.1" id="39,5" style=""></path><path d="M 150.0 196.3 L 142.9 196.3 L 142.9 218.1" id="40,6" style=""></path><path d="M 150.0 196.3 L 157.2 196.3 L 157.2 218.1" id="40,7" style=""></path><path d="M 160.7 159.8 L 171.5 159.8 L 171.5 218.1" id="41,8" style=""></path><path d="M 192.9 193.1 L 185.7 193.1 L 185.7 218.1" id="42,9" style=""></path><path d="M 192.9 193.1 L 200.0 193.1 L 200.0 218.1" id="42,10" style=""></path><path d="M 203.6 125.6 L 214.3 125.6 L 214.3 218.1" id="43,11" style=""></path><path d="M 235.7 164.9 L 228.6 164.9 L 228.6 218.1" id="45,12" style=""></path><path d="M 235.7 164.9 L 242.9 164.9 L 242.9 218.1" id="45,13" style=""></path><path d="M 267.9 172.2 L 257.2 172.2 L 257.2 218.1" id="47,14" style=""></path><path d="M 278.6 207.1 L 271.4 207.1 L 271.4 218.1" id="46,15" style=""></path><path d="M 278.6 207.1 L 285.7 207.1 L 285.7 218.1" id="46,16" style=""></path><path d="M 283.9 113.3 L 300.0 113.3 L 300.0 218.1" id="48,17" style=""></path><path d="M 321.4 192.7 L 314.3 192.7 L 314.3 218.1" id="50,18" style=""></path><path d="M 321.4 192.7 L 328.6 192.7 L 328.6 218.1" id="50,19" style=""></path><path d="M 332.1 191.4 L 342.8 191.4 L 342.8 218.1" id="51,20" style=""></path><path d="M 382.1 153.0 L 357.1 153.0 L 357.1 218.1" id="57,21" style=""></path><path d="M 378.6 214.3 L 371.4 214.3 L 371.4 218.1" id="52,22" style=""></path><path d="M 378.6 214.3 L 385.7 214.3 L 385.7 218.1" id="52,23" style=""></path><path d="M 389.3 205.1 L 400.0 205.1 L 400.0 218.1" id="53,24" style=""></path><path d="M 425.0 204.6 L 414.3 204.6 L 414.3 218.1" id="55,25" style=""></path><path d="M 435.7 208.8 L 428.5 208.8 L 428.5 218.1" id="54,26" style=""></path><path d="M 435.7 208.8 L 442.8 208.8 L 442.8 218.1" id="54,27" style=""></path><path d="M 464.2 146.1 L 457.1 146.1 L 457.1 218.1" id="58,28" style=""></path><path d="M 464.2 146.1 L 471.4 146.1 L 471.4 218.1" id="58,29" style=""></path><path d="M 492.8 163.3 L 485.7 163.3 L 485.7 218.1" id="59,30" style=""></path><path d="M 492.8 163.3 L 500.0 163.3 L 500.0 218.1" id="59,31" style=""></path><path d="M 521.4 190.8 L 514.2 190.8 L 514.2 218.1" id="63,32" style=""></path><path d="M 521.4 190.8 L 528.5 190.8 L 528.5 218.1" id="63,33" style=""></path><path d="M 365.6 51.0 L 542.8 51.0 L 542.8 218.1" id="68,34" style=""></path><path d="M 67.9 190.7 L 78.6 190.7 L 78.6 202.9" id="36,35" style=""></path><path d="M 87.5 183.8 L 67.9 183.8 L 67.9 190.7" id="38,36" style=""></path><path d="M 87.5 183.8 L 107.2 183.8 L 107.2 194.2" id="38,37" style=""></path><path d="M 108.1 142.7 L 87.5 142.7 L 87.5 183.8" id="39,38" style=""></path><path d="M 188.5 61.0 L 108.1 61.0 L 108.1 142.7" id="67,39" style=""></path><path d="M 160.7 159.8 L 150.0 159.8 L 150.0 196.3" id="41,40" style=""></path><path d="M 182.2 107.3 L 160.7 107.3 L 160.7 159.8" id="44,41" style=""></path><path d="M 203.6 125.6 L 192.9 125.6 L 192.9 193.1" id="43,42" style=""></path><path d="M 182.2 107.3 L 203.6 107.3 L 203.6 125.6" id="44,43" style=""></path><path d="M 268.9 81.4 L 182.2 81.4 L 182.2 107.3" id="66,44" style=""></path><path d="M 259.8 101.3 L 235.7 101.3 L 235.7 164.9" id="49,45" style=""></path><path d="M 267.9 172.2 L 278.6 172.2 L 278.6 207.1" id="47,46" style=""></path><path d="M 283.9 113.3 L 267.9 113.3 L 267.9 172.2" id="48,47" style=""></path><path d="M 259.8 101.3 L 283.9 101.3 L 283.9 113.3" id="49,48" style=""></path><path d="M 355.6 83.6 L 259.8 83.6 L 259.8 101.3" id="65,49" style=""></path><path d="M 332.1 191.4 L 321.4 191.4 L 321.4 192.7" id="51,50" style=""></path><path d="M 381.2 110.2 L 332.1 110.2 L 332.1 191.4" id="62,51" style=""></path><path d="M 389.3 205.1 L 378.6 205.1 L 378.6 214.3" id="53,52" style=""></path><path d="M 407.1 176.2 L 389.3 176.2 L 389.3 205.1" id="56,53" style=""></path><path d="M 425.0 204.6 L 435.7 204.6 L 435.7 208.8" id="55,54" style=""></path><path d="M 407.1 176.2 L 425.0 176.2 L 425.0 204.6" id="56,55" style=""></path><path d="M 382.1 153.0 L 407.1 153.0 L 407.1 176.2" id="57,56" style=""></path><path d="M 430.3 143.8 L 382.1 143.8 L 382.1 153.0" id="61,57" style=""></path><path d="M 478.5 145.0 L 464.2 145.0 L 464.2 146.1" id="60,58" style=""></path><path d="M 478.5 145.0 L 492.8 145.0 L 492.8 163.3" id="60,59" style=""></path><path d="M 430.3 143.8 L 478.5 143.8 L 478.5 145.0" id="61,60" style=""></path><path d="M 381.2 110.2 L 430.3 110.2 L 430.3 143.8" id="62,61" style=""></path><path d="M 451.3 110.0 L 381.2 110.0 L 381.2 110.2" id="64,62" style=""></path><path d="M 451.3 110.0 L 521.4 110.0 L 521.4 190.8" id="64,63" style=""></path><path d="M 355.6 83.6 L 451.3 83.6 L 451.3 110.0" id="65,64" style=""></path><path d="M 268.9 81.4 L 355.6 81.4 L 355.6 83.6" id="66,65" style=""></path><path d="M 188.5 61.0 L 268.9 61.0 L 268.9 81.4" id="67,66" style=""></path><path d="M 365.6 51.0 L 188.5 51.0 L 188.5 61.0" id="68,67" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(57.2,218.077)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(71.4824,218.077)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(85.7647,218.077)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(100.047,218.077)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(114.329,218.077)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(128.612,218.077)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(142.894,218.077)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(157.176,218.077)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(171.459,218.077)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(185.741,218.077)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(200.024,218.077)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(214.306,218.077)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r34</text></g><g class="toytree-TipLabel" transform="translate(228.588,218.077)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(242.871,218.077)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r33</text></g><g class="toytree-TipLabel" transform="translate(257.153,218.077)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r32</text></g><g class="toytree-TipLabel" transform="translate(271.435,218.077)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(285.718,218.077)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(300,218.077)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(314.282,218.077)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(328.565,218.077)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r30</text></g><g class="toytree-TipLabel" transform="translate(342.847,218.077)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(357.129,218.077)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(371.412,218.077)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r28</text></g><g class="toytree-TipLabel" transform="translate(385.694,218.077)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(399.976,218.077)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(414.259,218.077)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(428.541,218.077)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(442.824,218.077)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r29</text></g><g class="toytree-TipLabel" transform="translate(457.106,218.077)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(471.388,218.077)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(485.671,218.077)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(499.953,218.077)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r31</text></g><g class="toytree-TipLabel" transform="translate(514.235,218.077)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(528.518,218.077)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(542.8,218.077)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g></g></g></g><g transform="translate(300.0,42.0)"><text x="-180.88700000000003" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Positive durations sampled under a Gamma/log model</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t6b368a05607c4d35a3097d6e6ed5bb06";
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
        })(modules["toyplot.coordinates.Axis"],"t5ed31ea86f9549948bb2fc427965184f",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0178941768734995, "min": -2.1891735987038916}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 290.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tcb0c67d6c06845b6810874efeadc16da",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.0, "min": -9.280683598454525}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 80.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


### A positive predictor for the inverse link

The Gamma inverse link uses $\mu=1/\eta$. It therefore requires positive $\eta$: a larger coefficient can decrease the mean, unlike the log-link interpretation. Gaussian latent variation is unbounded, so adding it can produce an invalid nonpositive predictor. For a simple valid example, use an intercept of 2 and `sigma2=0`, giving every species conditional mean 0.5. Observations still vary around that mean.

Gamma/inverse simulation is supported; the current PGLM fitter does not implement this link. Choose it when the inverse-mean relationship is part of the simulation question, rather than as an interchangeable spelling of a log-linked model.


```python
inverse_gamma = tree.pcm.simulate_pglm_trait(
    "duration ~ 1",
    betas={"Intercept": 2.0},
    family="gamma",
    link="inverse",
    family_params={"dispersion": 0.4},
    sigma2=0,
    return_latent=True,
    seed=73,
)
inverse_gamma.head().round(3)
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
      <th>duration</th>
      <th>eta</th>
      <th>mu</th>
    </tr>
    <tr>
      <th>name</th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>r19</th>
      <td>0.185</td>
      <td>2.0</td>
      <td>0.5</td>
    </tr>
    <tr>
      <th>r16</th>
      <td>0.330</td>
      <td>2.0</td>
      <td>0.5</td>
    </tr>
    <tr>
      <th>r0</th>
      <td>0.315</td>
      <td>2.0</td>
      <td>0.5</td>
    </tr>
    <tr>
      <th>r21</th>
      <td>0.076</td>
      <td>2.0</td>
      <td>0.5</td>
    </tr>
    <tr>
      <th>r22</th>
      <td>0.207</td>
      <td>2.0</td>
      <td>0.5</td>
    </tr>
  </tbody>
</table>
</div>



## Smaller example: continuous proportions

Use a Beta response for quantities such as the proportion of a species' activity allocated to foraging. These are continuous values inside $(0,1)$, rather than binary observations or counts of successes out of a supplied number of trials. A logit link again describes odds on the mean scale.

`phi` is a precision parameter: at mean 0.5, `phi=12` gives variance $0.25/13\approx0.019$. Larger precision produces tighter proportions around the same mean. We retain phylogenetic latent variation in this example, then use a fixed 0–1 color scale so the tile colors have a direct interpretation.


```python
allocation = tree.pcm.simulate_pglm_trait(
    "allocation ~ size",
    betas={"Intercept": 0.2, "size": 0.5},
    family="beta",
    link="logit",
    family_params={"phi": 12.0},
    lambda_=0.7,
    sigma2=0.3,
    data=predictors,
    return_latent=True,
    seed=74,
)
tree.set_node_data("allocation", allocation["allocation"], inplace=True)

canvas, axes, mark = tree.draw(
    width=600,
    height=350,
    layout="d",
    scale_bar=True,
    tip_labels_style={"font-size": 12},
    label="Proportion of activity allocated to foraging",
)
proportion_map = toyplot.color.brewer.map("BlueRed", domain_min=0, domain_max=1)
allocation_mark = tree.annotate.add_tip_tiles(axes, color=("allocation", proportion_map), depth=30)
allocation_scale = tree.annotate.add_color_scale_from_annotation_marker(
    axes,
    allocation_mark,
    side="height",
    ticks=[0, 0.25, 0.5, 0.75, 1],
    label="Foraging proportion",
)
```


<div class="toyplot" id="t66c654c16ed240bf8624f4c54a6bf0ce" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="600.0px" height="350.0px" viewBox="0 0 600.0 350.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tfd6d81558036456497c616f302275ab7"><defs><linearGradient x1="0%" y1="100%" x2="0%" y2="0%" id="t4b473265df6d48d79a6e6041bb6f3cb8-gradient-0"><stop offset="0.0%" stop-color="rgb(2.0%,18.8%,38.0%)" stop-opacity="1.0"></stop><stop offset="0.39215686274509803%" stop-color="rgb(2.4%,19.7%,39.2%)" stop-opacity="1.0"></stop><stop offset="0.7843137254901961%" stop-color="rgb(2.8%,20.5%,40.3%)" stop-opacity="1.0"></stop><stop offset="1.1764705882352942%" stop-color="rgb(3.3%,21.3%,41.5%)" stop-opacity="1.0"></stop><stop offset="1.5686274509803921%" stop-color="rgb(3.7%,22.1%,42.7%)" stop-opacity="1.0"></stop><stop offset="1.9607843137254901%" stop-color="rgb(4.1%,23.0%,43.8%)" stop-opacity="1.0"></stop><stop offset="2.3529411764705883%" stop-color="rgb(4.5%,23.8%,45.0%)" stop-opacity="1.0"></stop><stop offset="2.7450980392156863%" stop-color="rgb(5.0%,24.6%,46.1%)" stop-opacity="1.0"></stop><stop offset="3.1372549019607843%" stop-color="rgb(5.4%,25.5%,47.3%)" stop-opacity="1.0"></stop><stop offset="3.5294117647058822%" stop-color="rgb(5.8%,26.3%,48.4%)" stop-opacity="1.0"></stop><stop offset="3.9215686274509802%" stop-color="rgb(6.3%,27.1%,49.6%)" stop-opacity="1.0"></stop><stop offset="4.313725490196078%" stop-color="rgb(6.7%,28.0%,50.7%)" stop-opacity="1.0"></stop><stop offset="4.705882352941177%" stop-color="rgb(7.1%,28.8%,51.9%)" stop-opacity="1.0"></stop><stop offset="5.098039215686274%" stop-color="rgb(7.6%,29.6%,53.0%)" stop-opacity="1.0"></stop><stop offset="5.490196078431373%" stop-color="rgb(8.0%,30.4%,54.2%)" stop-opacity="1.0"></stop><stop offset="5.88235294117647%" stop-color="rgb(8.4%,31.3%,55.3%)" stop-opacity="1.0"></stop><stop offset="6.2745098039215685%" stop-color="rgb(8.9%,32.1%,56.5%)" stop-opacity="1.0"></stop><stop offset="6.666666666666667%" stop-color="rgb(9.3%,32.9%,57.6%)" stop-opacity="1.0"></stop><stop offset="7.0588235294117645%" stop-color="rgb(9.7%,33.8%,58.8%)" stop-opacity="1.0"></stop><stop offset="7.450980392156863%" stop-color="rgb(10.1%,34.6%,60.0%)" stop-opacity="1.0"></stop><stop offset="7.8431372549019605%" stop-color="rgb(10.6%,35.4%,61.1%)" stop-opacity="1.0"></stop><stop offset="8.235294117647058%" stop-color="rgb(11.0%,36.3%,62.3%)" stop-opacity="1.0"></stop><stop offset="8.627450980392156%" stop-color="rgb(11.4%,37.1%,63.4%)" stop-opacity="1.0"></stop><stop offset="9.019607843137255%" stop-color="rgb(11.9%,37.9%,64.6%)" stop-opacity="1.0"></stop><stop offset="9.411764705882353%" stop-color="rgb(12.3%,38.8%,65.7%)" stop-opacity="1.0"></stop><stop offset="9.803921568627452%" stop-color="rgb(12.7%,39.6%,66.9%)" stop-opacity="1.0"></stop><stop offset="10.196078431372548%" stop-color="rgb(13.2%,40.3%,67.6%)" stop-opacity="1.0"></stop><stop offset="10.588235294117647%" stop-color="rgb(13.7%,41.0%,68.0%)" stop-opacity="1.0"></stop><stop offset="10.980392156862745%" stop-color="rgb(14.2%,41.7%,68.3%)" stop-opacity="1.0"></stop><stop offset="11.372549019607844%" stop-color="rgb(14.8%,42.4%,68.7%)" stop-opacity="1.0"></stop><stop offset="11.76470588235294%" stop-color="rgb(15.3%,43.1%,69.0%)" stop-opacity="1.0"></stop><stop offset="12.156862745098039%" stop-color="rgb(15.8%,43.8%,69.4%)" stop-opacity="1.0"></stop><stop offset="12.549019607843137%" stop-color="rgb(16.3%,44.5%,69.8%)" stop-opacity="1.0"></stop><stop offset="12.941176470588236%" stop-color="rgb(16.9%,45.2%,70.1%)" stop-opacity="1.0"></stop><stop offset="13.333333333333334%" stop-color="rgb(17.4%,45.9%,70.5%)" stop-opacity="1.0"></stop><stop offset="13.72549019607843%" stop-color="rgb(17.9%,46.6%,70.8%)" stop-opacity="1.0"></stop><stop offset="14.117647058823529%" stop-color="rgb(18.4%,47.3%,71.2%)" stop-opacity="1.0"></stop><stop offset="14.509803921568627%" stop-color="rgb(19.0%,48.0%,71.5%)" stop-opacity="1.0"></stop><stop offset="14.901960784313726%" stop-color="rgb(19.5%,48.7%,71.9%)" stop-opacity="1.0"></stop><stop offset="15.294117647058822%" stop-color="rgb(20.0%,49.3%,72.2%)" stop-opacity="1.0"></stop><stop offset="15.686274509803921%" stop-color="rgb(20.5%,50.0%,72.6%)" stop-opacity="1.0"></stop><stop offset="16.07843137254902%" stop-color="rgb(21.0%,50.7%,72.9%)" stop-opacity="1.0"></stop><stop offset="16.470588235294116%" stop-color="rgb(21.6%,51.4%,73.3%)" stop-opacity="1.0"></stop><stop offset="16.862745098039216%" stop-color="rgb(22.1%,52.1%,73.6%)" stop-opacity="1.0"></stop><stop offset="17.254901960784313%" stop-color="rgb(22.6%,52.8%,74.0%)" stop-opacity="1.0"></stop><stop offset="17.647058823529413%" stop-color="rgb(23.1%,53.5%,74.3%)" stop-opacity="1.0"></stop><stop offset="18.03921568627451%" stop-color="rgb(23.7%,54.2%,74.7%)" stop-opacity="1.0"></stop><stop offset="18.431372549019606%" stop-color="rgb(24.2%,54.9%,75.1%)" stop-opacity="1.0"></stop><stop offset="18.823529411764707%" stop-color="rgb(24.7%,55.6%,75.4%)" stop-opacity="1.0"></stop><stop offset="19.215686274509803%" stop-color="rgb(25.2%,56.3%,75.8%)" stop-opacity="1.0"></stop><stop offset="19.607843137254903%" stop-color="rgb(25.8%,57.0%,76.1%)" stop-opacity="1.0"></stop><stop offset="20.0%" stop-color="rgb(26.3%,57.6%,76.5%)" stop-opacity="1.0"></stop><stop offset="20.392156862745097%" stop-color="rgb(27.5%,58.4%,76.9%)" stop-opacity="1.0"></stop><stop offset="20.784313725490197%" stop-color="rgb(28.7%,59.2%,77.3%)" stop-opacity="1.0"></stop><stop offset="21.176470588235293%" stop-color="rgb(29.9%,60.0%,77.7%)" stop-opacity="1.0"></stop><stop offset="21.56862745098039%" stop-color="rgb(31.1%,60.7%,78.1%)" stop-opacity="1.0"></stop><stop offset="21.96078431372549%" stop-color="rgb(32.3%,61.5%,78.5%)" stop-opacity="1.0"></stop><stop offset="22.352941176470587%" stop-color="rgb(33.6%,62.3%,79.0%)" stop-opacity="1.0"></stop><stop offset="22.745098039215687%" stop-color="rgb(34.8%,63.0%,79.4%)" stop-opacity="1.0"></stop><stop offset="23.137254901960784%" stop-color="rgb(36.0%,63.8%,79.8%)" stop-opacity="1.0"></stop><stop offset="23.52941176470588%" stop-color="rgb(37.2%,64.6%,80.2%)" stop-opacity="1.0"></stop><stop offset="23.92156862745098%" stop-color="rgb(38.4%,65.3%,80.6%)" stop-opacity="1.0"></stop><stop offset="24.313725490196077%" stop-color="rgb(39.6%,66.1%,81.0%)" stop-opacity="1.0"></stop><stop offset="24.705882352941178%" stop-color="rgb(40.9%,66.9%,81.5%)" stop-opacity="1.0"></stop><stop offset="25.098039215686274%" stop-color="rgb(42.1%,67.6%,81.9%)" stop-opacity="1.0"></stop><stop offset="25.49019607843137%" stop-color="rgb(43.3%,68.4%,82.3%)" stop-opacity="1.0"></stop><stop offset="25.88235294117647%" stop-color="rgb(44.5%,69.2%,82.7%)" stop-opacity="1.0"></stop><stop offset="26.274509803921568%" stop-color="rgb(45.7%,70.0%,83.1%)" stop-opacity="1.0"></stop><stop offset="26.666666666666668%" stop-color="rgb(46.9%,70.7%,83.5%)" stop-opacity="1.0"></stop><stop offset="27.058823529411764%" stop-color="rgb(48.1%,71.5%,83.9%)" stop-opacity="1.0"></stop><stop offset="27.45098039215686%" stop-color="rgb(49.4%,72.3%,84.4%)" stop-opacity="1.0"></stop><stop offset="27.84313725490196%" stop-color="rgb(50.6%,73.0%,84.8%)" stop-opacity="1.0"></stop><stop offset="28.235294117647058%" stop-color="rgb(51.8%,73.8%,85.2%)" stop-opacity="1.0"></stop><stop offset="28.627450980392158%" stop-color="rgb(53.0%,74.6%,85.6%)" stop-opacity="1.0"></stop><stop offset="29.019607843137255%" stop-color="rgb(54.2%,75.3%,86.0%)" stop-opacity="1.0"></stop><stop offset="29.41176470588235%" stop-color="rgb(55.4%,76.1%,86.4%)" stop-opacity="1.0"></stop><stop offset="29.80392156862745%" stop-color="rgb(56.6%,76.9%,86.9%)" stop-opacity="1.0"></stop><stop offset="30.19607843137255%" stop-color="rgb(57.7%,77.5%,87.2%)" stop-opacity="1.0"></stop><stop offset="30.588235294117645%" stop-color="rgb(58.7%,78.0%,87.5%)" stop-opacity="1.0"></stop><stop offset="30.980392156862745%" stop-color="rgb(59.7%,78.5%,87.8%)" stop-opacity="1.0"></stop><stop offset="31.372549019607842%" stop-color="rgb(60.6%,79.0%,88.0%)" stop-opacity="1.0"></stop><stop offset="31.764705882352942%" stop-color="rgb(61.6%,79.5%,88.3%)" stop-opacity="1.0"></stop><stop offset="32.15686274509804%" stop-color="rgb(62.6%,80.0%,88.6%)" stop-opacity="1.0"></stop><stop offset="32.549019607843135%" stop-color="rgb(63.6%,80.5%,88.9%)" stop-opacity="1.0"></stop><stop offset="32.94117647058823%" stop-color="rgb(64.5%,80.9%,89.1%)" stop-opacity="1.0"></stop><stop offset="33.333333333333336%" stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0"></stop><stop offset="33.72549019607843%" stop-color="rgb(66.5%,81.9%,89.7%)" stop-opacity="1.0"></stop><stop offset="34.11764705882353%" stop-color="rgb(67.4%,82.4%,90.0%)" stop-opacity="1.0"></stop><stop offset="34.509803921568626%" stop-color="rgb(68.4%,82.9%,90.2%)" stop-opacity="1.0"></stop><stop offset="34.90196078431372%" stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0"></stop><stop offset="35.294117647058826%" stop-color="rgb(70.3%,83.9%,90.8%)" stop-opacity="1.0"></stop><stop offset="35.68627450980392%" stop-color="rgb(71.3%,84.4%,91.1%)" stop-opacity="1.0"></stop><stop offset="36.07843137254902%" stop-color="rgb(72.3%,84.9%,91.3%)" stop-opacity="1.0"></stop><stop offset="36.470588235294116%" stop-color="rgb(73.2%,85.4%,91.6%)" stop-opacity="1.0"></stop><stop offset="36.86274509803921%" stop-color="rgb(74.2%,85.9%,91.9%)" stop-opacity="1.0"></stop><stop offset="37.254901960784316%" stop-color="rgb(75.2%,86.4%,92.2%)" stop-opacity="1.0"></stop><stop offset="37.64705882352941%" stop-color="rgb(76.1%,86.9%,92.5%)" stop-opacity="1.0"></stop><stop offset="38.03921568627451%" stop-color="rgb(77.1%,87.3%,92.7%)" stop-opacity="1.0"></stop><stop offset="38.431372549019606%" stop-color="rgb(78.1%,87.8%,93.0%)" stop-opacity="1.0"></stop><stop offset="38.8235294117647%" stop-color="rgb(79.1%,88.3%,93.3%)" stop-opacity="1.0"></stop><stop offset="39.21568627450981%" stop-color="rgb(80.0%,88.8%,93.6%)" stop-opacity="1.0"></stop><stop offset="39.6078431372549%" stop-color="rgb(81.0%,89.3%,93.8%)" stop-opacity="1.0"></stop><stop offset="40.0%" stop-color="rgb(82.0%,89.8%,94.1%)" stop-opacity="1.0"></stop><stop offset="40.3921568627451%" stop-color="rgb(82.5%,90.1%,94.2%)" stop-opacity="1.0"></stop><stop offset="40.78431372549019%" stop-color="rgb(83.1%,90.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="41.1764705882353%" stop-color="rgb(83.7%,90.6%,94.4%)" stop-opacity="1.0"></stop><stop offset="41.568627450980394%" stop-color="rgb(84.3%,90.9%,94.5%)" stop-opacity="1.0"></stop><stop offset="41.96078431372549%" stop-color="rgb(84.9%,91.2%,94.7%)" stop-opacity="1.0"></stop><stop offset="42.35294117647059%" stop-color="rgb(85.5%,91.5%,94.8%)" stop-opacity="1.0"></stop><stop offset="42.745098039215684%" stop-color="rgb(86.1%,91.7%,94.9%)" stop-opacity="1.0"></stop><stop offset="43.13725490196078%" stop-color="rgb(86.6%,92.0%,95.0%)" stop-opacity="1.0"></stop><stop offset="43.529411764705884%" stop-color="rgb(87.2%,92.3%,95.1%)" stop-opacity="1.0"></stop><stop offset="43.92156862745098%" stop-color="rgb(87.8%,92.6%,95.2%)" stop-opacity="1.0"></stop><stop offset="44.31372549019608%" stop-color="rgb(88.4%,92.8%,95.3%)" stop-opacity="1.0"></stop><stop offset="44.705882352941174%" stop-color="rgb(89.0%,93.1%,95.4%)" stop-opacity="1.0"></stop><stop offset="45.09803921568627%" stop-color="rgb(89.6%,93.4%,95.5%)" stop-opacity="1.0"></stop><stop offset="45.490196078431374%" stop-color="rgb(90.1%,93.7%,95.6%)" stop-opacity="1.0"></stop><stop offset="45.88235294117647%" stop-color="rgb(90.7%,94.0%,95.7%)" stop-opacity="1.0"></stop><stop offset="46.27450980392157%" stop-color="rgb(91.3%,94.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="46.666666666666664%" stop-color="rgb(91.9%,94.5%,95.9%)" stop-opacity="1.0"></stop><stop offset="47.05882352941176%" stop-color="rgb(92.5%,94.8%,96.1%)" stop-opacity="1.0"></stop><stop offset="47.450980392156865%" stop-color="rgb(93.1%,95.1%,96.2%)" stop-opacity="1.0"></stop><stop offset="47.84313725490196%" stop-color="rgb(93.6%,95.3%,96.3%)" stop-opacity="1.0"></stop><stop offset="48.23529411764706%" stop-color="rgb(94.2%,95.6%,96.4%)" stop-opacity="1.0"></stop><stop offset="48.627450980392155%" stop-color="rgb(94.8%,95.9%,96.5%)" stop-opacity="1.0"></stop><stop offset="49.01960784313725%" stop-color="rgb(95.4%,96.2%,96.6%)" stop-opacity="1.0"></stop><stop offset="49.411764705882355%" stop-color="rgb(96.0%,96.4%,96.7%)" stop-opacity="1.0"></stop><stop offset="49.80392156862745%" stop-color="rgb(96.6%,96.7%,96.8%)" stop-opacity="1.0"></stop><stop offset="50.19607843137255%" stop-color="rgb(96.9%,96.6%,96.5%)" stop-opacity="1.0"></stop><stop offset="50.588235294117645%" stop-color="rgb(97.0%,96.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="50.98039215686274%" stop-color="rgb(97.1%,95.8%,95.0%)" stop-opacity="1.0"></stop><stop offset="51.372549019607845%" stop-color="rgb(97.2%,95.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="51.76470588235294%" stop-color="rgb(97.3%,94.9%,93.5%)" stop-opacity="1.0"></stop><stop offset="52.15686274509804%" stop-color="rgb(97.4%,94.5%,92.8%)" stop-opacity="1.0"></stop><stop offset="52.549019607843135%" stop-color="rgb(97.5%,94.1%,92.1%)" stop-opacity="1.0"></stop><stop offset="52.94117647058823%" stop-color="rgb(97.6%,93.6%,91.3%)" stop-opacity="1.0"></stop><stop offset="53.333333333333336%" stop-color="rgb(97.6%,93.2%,90.6%)" stop-opacity="1.0"></stop><stop offset="53.72549019607843%" stop-color="rgb(97.7%,92.8%,89.9%)" stop-opacity="1.0"></stop><stop offset="54.11764705882353%" stop-color="rgb(97.8%,92.3%,89.1%)" stop-opacity="1.0"></stop><stop offset="54.509803921568626%" stop-color="rgb(97.9%,91.9%,88.4%)" stop-opacity="1.0"></stop><stop offset="54.90196078431372%" stop-color="rgb(98.0%,91.5%,87.6%)" stop-opacity="1.0"></stop><stop offset="55.294117647058826%" stop-color="rgb(98.1%,91.0%,86.9%)" stop-opacity="1.0"></stop><stop offset="55.68627450980392%" stop-color="rgb(98.2%,90.6%,86.2%)" stop-opacity="1.0"></stop><stop offset="56.07843137254902%" stop-color="rgb(98.3%,90.2%,85.4%)" stop-opacity="1.0"></stop><stop offset="56.470588235294116%" stop-color="rgb(98.4%,89.8%,84.7%)" stop-opacity="1.0"></stop><stop offset="56.86274509803921%" stop-color="rgb(98.5%,89.3%,83.9%)" stop-opacity="1.0"></stop><stop offset="57.254901960784316%" stop-color="rgb(98.6%,88.9%,83.2%)" stop-opacity="1.0"></stop><stop offset="57.64705882352941%" stop-color="rgb(98.7%,88.5%,82.5%)" stop-opacity="1.0"></stop><stop offset="58.03921568627451%" stop-color="rgb(98.8%,88.0%,81.7%)" stop-opacity="1.0"></stop><stop offset="58.431372549019606%" stop-color="rgb(98.8%,87.6%,81.0%)" stop-opacity="1.0"></stop><stop offset="58.8235294117647%" stop-color="rgb(98.9%,87.2%,80.3%)" stop-opacity="1.0"></stop><stop offset="59.2156862745098%" stop-color="rgb(99.0%,86.7%,79.5%)" stop-opacity="1.0"></stop><stop offset="59.6078431372549%" stop-color="rgb(99.1%,86.3%,78.8%)" stop-opacity="1.0"></stop><stop offset="60.0%" stop-color="rgb(99.2%,85.9%,78.0%)" stop-opacity="1.0"></stop><stop offset="60.3921568627451%" stop-color="rgb(99.1%,85.1%,77.0%)" stop-opacity="1.0"></stop><stop offset="60.78431372549019%" stop-color="rgb(98.9%,84.2%,75.9%)" stop-opacity="1.0"></stop><stop offset="61.17647058823529%" stop-color="rgb(98.8%,83.4%,74.9%)" stop-opacity="1.0"></stop><stop offset="61.568627450980394%" stop-color="rgb(98.7%,82.6%,73.8%)" stop-opacity="1.0"></stop><stop offset="61.96078431372549%" stop-color="rgb(98.5%,81.7%,72.7%)" stop-opacity="1.0"></stop><stop offset="62.35294117647059%" stop-color="rgb(98.4%,80.9%,71.7%)" stop-opacity="1.0"></stop><stop offset="62.745098039215684%" stop-color="rgb(98.2%,80.1%,70.6%)" stop-opacity="1.0"></stop><stop offset="63.13725490196078%" stop-color="rgb(98.1%,79.2%,69.6%)" stop-opacity="1.0"></stop><stop offset="63.529411764705884%" stop-color="rgb(98.0%,78.4%,68.5%)" stop-opacity="1.0"></stop><stop offset="63.92156862745098%" stop-color="rgb(97.8%,77.6%,67.4%)" stop-opacity="1.0"></stop><stop offset="64.31372549019608%" stop-color="rgb(97.7%,76.7%,66.4%)" stop-opacity="1.0"></stop><stop offset="64.70588235294117%" stop-color="rgb(97.6%,75.9%,65.3%)" stop-opacity="1.0"></stop><stop offset="65.09803921568627%" stop-color="rgb(97.4%,75.1%,64.2%)" stop-opacity="1.0"></stop><stop offset="65.49019607843137%" stop-color="rgb(97.3%,74.3%,63.2%)" stop-opacity="1.0"></stop><stop offset="65.88235294117646%" stop-color="rgb(97.1%,73.4%,62.1%)" stop-opacity="1.0"></stop><stop offset="66.27450980392157%" stop-color="rgb(97.0%,72.6%,61.1%)" stop-opacity="1.0"></stop><stop offset="66.66666666666667%" stop-color="rgb(96.9%,71.8%,60.0%)" stop-opacity="1.0"></stop><stop offset="67.05882352941177%" stop-color="rgb(96.7%,70.9%,58.9%)" stop-opacity="1.0"></stop><stop offset="67.45098039215686%" stop-color="rgb(96.6%,70.1%,57.9%)" stop-opacity="1.0"></stop><stop offset="67.84313725490196%" stop-color="rgb(96.4%,69.3%,56.8%)" stop-opacity="1.0"></stop><stop offset="68.23529411764706%" stop-color="rgb(96.3%,68.4%,55.8%)" stop-opacity="1.0"></stop><stop offset="68.62745098039215%" stop-color="rgb(96.2%,67.6%,54.7%)" stop-opacity="1.0"></stop><stop offset="69.01960784313725%" stop-color="rgb(96.0%,66.8%,53.6%)" stop-opacity="1.0"></stop><stop offset="69.41176470588235%" stop-color="rgb(95.9%,66.0%,52.6%)" stop-opacity="1.0"></stop><stop offset="69.80392156862744%" stop-color="rgb(95.8%,65.1%,51.5%)" stop-opacity="1.0"></stop><stop offset="70.19607843137254%" stop-color="rgb(95.5%,64.2%,50.6%)" stop-opacity="1.0"></stop><stop offset="70.58823529411765%" stop-color="rgb(95.0%,63.1%,49.8%)" stop-opacity="1.0"></stop><stop offset="70.98039215686275%" stop-color="rgb(94.5%,62.1%,48.9%)" stop-opacity="1.0"></stop><stop offset="71.37254901960785%" stop-color="rgb(94.1%,61.0%,48.1%)" stop-opacity="1.0"></stop><stop offset="71.76470588235294%" stop-color="rgb(93.6%,59.9%,47.3%)" stop-opacity="1.0"></stop><stop offset="72.15686274509804%" stop-color="rgb(93.1%,58.9%,46.5%)" stop-opacity="1.0"></stop><stop offset="72.54901960784314%" stop-color="rgb(92.7%,57.8%,45.7%)" stop-opacity="1.0"></stop><stop offset="72.94117647058823%" stop-color="rgb(92.2%,56.7%,44.9%)" stop-opacity="1.0"></stop><stop offset="73.33333333333333%" stop-color="rgb(91.8%,55.7%,44.1%)" stop-opacity="1.0"></stop><stop offset="73.72549019607843%" stop-color="rgb(91.3%,54.6%,43.2%)" stop-opacity="1.0"></stop><stop offset="74.11764705882352%" stop-color="rgb(90.8%,53.6%,42.4%)" stop-opacity="1.0"></stop><stop offset="74.50980392156863%" stop-color="rgb(90.4%,52.5%,41.6%)" stop-opacity="1.0"></stop><stop offset="74.90196078431373%" stop-color="rgb(89.9%,51.4%,40.8%)" stop-opacity="1.0"></stop><stop offset="75.29411764705883%" stop-color="rgb(89.5%,50.4%,40.0%)" stop-opacity="1.0"></stop><stop offset="75.68627450980392%" stop-color="rgb(89.0%,49.3%,39.2%)" stop-opacity="1.0"></stop><stop offset="76.07843137254902%" stop-color="rgb(88.5%,48.3%,38.3%)" stop-opacity="1.0"></stop><stop offset="76.47058823529412%" stop-color="rgb(88.1%,47.2%,37.5%)" stop-opacity="1.0"></stop><stop offset="76.86274509803921%" stop-color="rgb(87.6%,46.1%,36.7%)" stop-opacity="1.0"></stop><stop offset="77.25490196078431%" stop-color="rgb(87.2%,45.1%,35.9%)" stop-opacity="1.0"></stop><stop offset="77.6470588235294%" stop-color="rgb(86.7%,44.0%,35.1%)" stop-opacity="1.0"></stop><stop offset="78.0392156862745%" stop-color="rgb(86.2%,43.0%,34.3%)" stop-opacity="1.0"></stop><stop offset="78.43137254901961%" stop-color="rgb(85.8%,41.9%,33.5%)" stop-opacity="1.0"></stop><stop offset="78.82352941176471%" stop-color="rgb(85.3%,40.8%,32.6%)" stop-opacity="1.0"></stop><stop offset="79.2156862745098%" stop-color="rgb(84.8%,39.8%,31.8%)" stop-opacity="1.0"></stop><stop offset="79.6078431372549%" stop-color="rgb(84.4%,38.7%,31.0%)" stop-opacity="1.0"></stop><stop offset="80.0%" stop-color="rgb(83.9%,37.6%,30.2%)" stop-opacity="1.0"></stop><stop offset="80.3921568627451%" stop-color="rgb(83.4%,36.5%,29.7%)" stop-opacity="1.0"></stop><stop offset="80.7843137254902%" stop-color="rgb(82.8%,35.4%,29.2%)" stop-opacity="1.0"></stop><stop offset="81.17647058823529%" stop-color="rgb(82.3%,34.3%,28.6%)" stop-opacity="1.0"></stop><stop offset="81.56862745098039%" stop-color="rgb(81.7%,33.2%,28.1%)" stop-opacity="1.0"></stop><stop offset="81.96078431372548%" stop-color="rgb(81.2%,32.1%,27.6%)" stop-opacity="1.0"></stop><stop offset="82.3529411764706%" stop-color="rgb(80.6%,31.0%,27.1%)" stop-opacity="1.0"></stop><stop offset="82.74509803921569%" stop-color="rgb(80.0%,29.9%,26.5%)" stop-opacity="1.0"></stop><stop offset="83.13725490196079%" stop-color="rgb(79.5%,28.8%,26.0%)" stop-opacity="1.0"></stop><stop offset="83.52941176470588%" stop-color="rgb(78.9%,27.7%,25.5%)" stop-opacity="1.0"></stop><stop offset="83.92156862745098%" stop-color="rgb(78.4%,26.6%,25.0%)" stop-opacity="1.0"></stop><stop offset="84.31372549019608%" stop-color="rgb(77.8%,25.5%,24.4%)" stop-opacity="1.0"></stop><stop offset="84.70588235294117%" stop-color="rgb(77.3%,24.4%,23.9%)" stop-opacity="1.0"></stop><stop offset="85.09803921568627%" stop-color="rgb(76.7%,23.3%,23.4%)" stop-opacity="1.0"></stop><stop offset="85.49019607843137%" stop-color="rgb(76.2%,22.1%,22.9%)" stop-opacity="1.0"></stop><stop offset="85.88235294117646%" stop-color="rgb(75.6%,21.0%,22.4%)" stop-opacity="1.0"></stop><stop offset="86.27450980392156%" stop-color="rgb(75.1%,19.9%,21.8%)" stop-opacity="1.0"></stop><stop offset="86.66666666666667%" stop-color="rgb(74.5%,18.8%,21.3%)" stop-opacity="1.0"></stop><stop offset="87.05882352941177%" stop-color="rgb(74.0%,17.7%,20.8%)" stop-opacity="1.0"></stop><stop offset="87.45098039215686%" stop-color="rgb(73.4%,16.6%,20.3%)" stop-opacity="1.0"></stop><stop offset="87.84313725490196%" stop-color="rgb(72.8%,15.5%,19.7%)" stop-opacity="1.0"></stop><stop offset="88.23529411764706%" stop-color="rgb(72.3%,14.4%,19.2%)" stop-opacity="1.0"></stop><stop offset="88.62745098039215%" stop-color="rgb(71.7%,13.3%,18.7%)" stop-opacity="1.0"></stop><stop offset="89.01960784313725%" stop-color="rgb(71.2%,12.2%,18.2%)" stop-opacity="1.0"></stop><stop offset="89.41176470588235%" stop-color="rgb(70.6%,11.1%,17.6%)" stop-opacity="1.0"></stop><stop offset="89.80392156862744%" stop-color="rgb(70.1%,10.0%,17.1%)" stop-opacity="1.0"></stop><stop offset="90.19607843137254%" stop-color="rgb(69.2%,9.2%,16.8%)" stop-opacity="1.0"></stop><stop offset="90.58823529411765%" stop-color="rgb(68.1%,8.9%,16.6%)" stop-opacity="1.0"></stop><stop offset="90.98039215686275%" stop-color="rgb(66.9%,8.5%,16.4%)" stop-opacity="1.0"></stop><stop offset="91.37254901960785%" stop-color="rgb(65.8%,8.1%,16.2%)" stop-opacity="1.0"></stop><stop offset="91.76470588235294%" stop-color="rgb(64.6%,7.8%,16.0%)" stop-opacity="1.0"></stop><stop offset="92.15686274509804%" stop-color="rgb(63.5%,7.4%,15.8%)" stop-opacity="1.0"></stop><stop offset="92.54901960784314%" stop-color="rgb(62.3%,7.0%,15.7%)" stop-opacity="1.0"></stop><stop offset="92.94117647058823%" stop-color="rgb(61.2%,6.6%,15.5%)" stop-opacity="1.0"></stop><stop offset="93.33333333333333%" stop-color="rgb(60.0%,6.3%,15.3%)" stop-opacity="1.0"></stop><stop offset="93.72549019607843%" stop-color="rgb(58.8%,5.9%,15.1%)" stop-opacity="1.0"></stop><stop offset="94.11764705882352%" stop-color="rgb(57.7%,5.5%,14.9%)" stop-opacity="1.0"></stop><stop offset="94.50980392156863%" stop-color="rgb(56.5%,5.2%,14.7%)" stop-opacity="1.0"></stop><stop offset="94.90196078431373%" stop-color="rgb(55.4%,4.8%,14.6%)" stop-opacity="1.0"></stop><stop offset="95.29411764705883%" stop-color="rgb(54.2%,4.4%,14.4%)" stop-opacity="1.0"></stop><stop offset="95.68627450980392%" stop-color="rgb(53.1%,4.1%,14.2%)" stop-opacity="1.0"></stop><stop offset="96.07843137254902%" stop-color="rgb(51.9%,3.7%,14.0%)" stop-opacity="1.0"></stop><stop offset="96.47058823529412%" stop-color="rgb(50.8%,3.3%,13.8%)" stop-opacity="1.0"></stop><stop offset="96.86274509803921%" stop-color="rgb(49.6%,3.0%,13.6%)" stop-opacity="1.0"></stop><stop offset="97.25490196078431%" stop-color="rgb(48.5%,2.6%,13.4%)" stop-opacity="1.0"></stop><stop offset="97.6470588235294%" stop-color="rgb(47.3%,2.2%,13.3%)" stop-opacity="1.0"></stop><stop offset="98.0392156862745%" stop-color="rgb(46.2%,1.8%,13.1%)" stop-opacity="1.0"></stop><stop offset="98.43137254901961%" stop-color="rgb(45.0%,1.5%,12.9%)" stop-opacity="1.0"></stop><stop offset="98.82352941176471%" stop-color="rgb(43.9%,1.1%,12.7%)" stop-opacity="1.0"></stop><stop offset="99.2156862745098%" stop-color="rgb(42.7%,0.7%,12.5%)" stop-opacity="1.0"></stop><stop offset="99.6078431372549%" stop-color="rgb(41.5%,0.4%,12.3%)" stop-opacity="1.0"></stop><stop offset="100.0%" stop-color="rgb(40.4%,0.0%,12.2%)" stop-opacity="1.0"></stop></linearGradient></defs><g class="toyplot-coordinates-Cartesian" id="t30bb43d574804748a78f404fbdf15950"><clipPath id="tdf56de6af9274baaa3bac9aaf6fa887a"><rect x="34.99034872350375" y="50.0" width="500.0" height="250.0"></rect></clipPath><g clip-path="url(#tdf56de6af9274baaa3bac9aaf6fa887a)"></g><g class="toyplot-coordinates-Axis" id="tce51cde58d52434da2131f3d90edadd1" transform="translate(34.99034872350375,300.0)rotate(-90.0)"><line x1="32.31728290119118" y1="0" x2="220.4207923971781" y2="0" style=""></line><g><line x1="32.31728290119118" y1="0" x2="32.31728290119118" y2="5.0" style=""></line><line x1="95.0184527331868" y1="0" x2="95.0184527331868" y2="5.0" style=""></line><line x1="157.71962256518242" y1="0" x2="157.71962256518242" y2="5.0" style=""></line><line x1="220.42079239717808" y1="0" x2="220.42079239717808" y2="5.0" style=""></line></g><g><g transform="translate(32.31728290119118,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(95.0184527331868,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(157.71962256518242,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(220.42079239717808,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t3630418f5c234227b2de4ecdcdc4c5f1"><clipPath id="t7d16612a345c4191be4475a93cedc8a4"><rect x="35.0" y="35.0" width="530.0" height="280.0"></rect></clipPath><g clip-path="url(#t7d16612a345c4191be4475a93cedc8a4)"><g class="toytree-Annotation-TipTiles" id="t54843abb53c34912bfa050f97842ceba" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 51.962966 267.68272 L 62.417731 267.68272 L 62.417731 297.68272 L 51.962966 297.68272 Z" style="fill:rgb(78.0%,25.9%,24.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 62.417731 267.68272 L 72.872496 267.68272 L 72.872496 297.68272 L 62.417731 297.68272 Z" style="fill:rgb(89.0%,49.4%,39.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 72.872496 267.68272 L 83.327261 267.68272 L 83.327261 297.68272 L 72.872496 297.68272 Z" style="fill:rgb(92.5%,57.4%,45.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 83.327261 267.68272 L 93.782026 267.68272 L 93.782026 297.68272 L 83.327261 297.68272 Z" style="fill:rgb(94.2%,61.3%,48.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 93.782026 267.68272 L 104.23679 267.68272 L 104.23679 297.68272 L 93.782026 297.68272 Z" style="fill:rgb(95.7%,65.1%,51.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 104.23679 267.68272 L 114.69156 267.68272 L 114.69156 297.68272 L 104.23679 297.68272 Z" style="fill:rgb(72.6%,15.0%,19.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 114.69156 267.68272 L 125.14632 267.68272 L 125.14632 297.68272 L 114.69156 297.68272 Z" style="fill:rgb(66.7%,82.1%,89.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 125.14632 267.68272 L 135.60109 267.68272 L 135.60109 297.68272 L 125.14632 297.68272 Z" style="fill:rgb(87.1%,92.2%,95.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 135.60109 267.68272 L 146.05585 267.68272 L 146.05585 297.68272 L 135.60109 297.68272 Z" style="fill:rgb(97.8%,92.7%,89.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 146.05585 267.68272 L 156.51062 267.68272 L 156.51062 297.68272 L 146.05585 297.68272 Z" style="fill:rgb(92.1%,94.6%,96.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 156.51062 267.68272 L 166.96538 267.68272 L 166.96538 297.68272 L 156.51062 297.68272 Z" style="fill:rgb(97.5%,94.1%,92.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 166.96538 267.68272 L 177.42015 267.68272 L 177.42015 297.68272 L 166.96538 297.68272 Z" style="fill:rgb(87.4%,45.6%,36.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 177.42015 267.68272 L 187.87491 267.68272 L 187.87491 297.68272 L 177.42015 297.68272 Z" style="fill:rgb(92.9%,58.3%,46.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 187.87491 267.68272 L 198.32967 267.68272 L 198.32967 297.68272 L 187.87491 297.68272 Z" style="fill:rgb(62.3%,7.0%,15.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 198.32967 267.68272 L 208.78444 267.68272 L 208.78444 297.68272 L 198.32967 297.68272 Z" style="fill:rgb(90.2%,93.7%,95.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 208.78444 267.68272 L 219.2392 267.68272 L 219.2392 297.68272 L 208.78444 297.68272 Z" style="fill:rgb(71.1%,12.0%,18.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 219.2392 267.68272 L 229.69397 267.68272 L 229.69397 297.68272 L 219.2392 297.68272 Z" style="fill:rgb(81.5%,32.8%,27.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 229.69397 267.68272 L 240.14873 267.68272 L 240.14873 297.68272 L 229.69397 297.68272 Z" style="fill:rgb(97.4%,75.1%,64.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 240.14873 267.68272 L 250.6035 267.68272 L 250.6035 297.68272 L 240.14873 297.68272 Z" style="fill:rgb(97.3%,74.3%,63.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 250.6035 267.68272 L 261.05826 267.68272 L 261.05826 297.68272 L 250.6035 297.68272 Z" style="fill:rgb(98.3%,89.9%,85.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 261.05826 267.68272 L 271.51303 267.68272 L 271.51303 297.68272 L 261.05826 297.68272 Z" style="fill:rgb(83.0%,35.9%,29.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 271.51303 267.68272 L 281.96779 267.68272 L 281.96779 297.68272 L 271.51303 297.68272 Z" style="fill:rgb(75.3%,86.4%,92.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 281.96779 267.68272 L 292.42256 267.68272 L 292.42256 297.68272 L 281.96779 297.68272 Z" style="fill:rgb(72.7%,15.2%,19.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 292.42256 267.68272 L 302.87732 267.68272 L 302.87732 297.68272 L 292.42256 297.68272 Z" style="fill:rgb(86.5%,43.7%,34.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 302.87732 267.68272 L 313.33209 267.68272 L 313.33209 297.68272 L 302.87732 297.68272 Z" style="fill:rgb(98.2%,90.6%,86.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 313.33209 267.68272 L 323.78685 267.68272 L 323.78685 297.68272 L 313.33209 297.68272 Z" style="fill:rgb(86.9%,44.6%,35.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 323.78685 267.68272 L 334.24162 267.68272 L 334.24162 297.68272 L 323.78685 297.68272 Z" style="fill:rgb(98.6%,88.7%,82.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 334.24162 267.68272 L 344.69638 267.68272 L 344.69638 297.68272 L 334.24162 297.68272 Z" style="fill:rgb(64.5%,80.9%,89.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 344.69638 267.68272 L 355.15115 267.68272 L 355.15115 297.68272 L 344.69638 297.68272 Z" style="fill:rgb(98.9%,83.9%,75.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 355.15115 267.68272 L 365.60591 267.68272 L 365.60591 297.68272 L 355.15115 297.68272 Z" style="fill:rgb(86.8%,92.1%,95.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 365.60591 267.68272 L 376.06068 267.68272 L 376.06068 297.68272 L 365.60591 297.68272 Z" style="fill:rgb(96.9%,96.6%,96.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 376.06068 267.68272 L 386.51544 267.68272 L 386.51544 297.68272 L 376.06068 297.68272 Z" style="fill:rgb(79.1%,88.3%,93.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-32" d="M 386.51544 267.68272 L 396.97021 267.68272 L 396.97021 297.68272 L 386.51544 297.68272 Z" style="fill:rgb(8.4%,31.3%,55.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-33" d="M 396.97021 267.68272 L 407.42497 267.68272 L 407.42497 297.68272 L 396.97021 297.68272 Z" style="fill:rgb(19.3%,48.4%,71.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-34" d="M 407.42497 267.68272 L 417.87974 267.68272 L 417.87974 297.68272 L 407.42497 297.68272 Z" style="fill:rgb(94.2%,61.3%,48.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="teff33eff47d941f19a24432699f717d1"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 65.0 236.8 L 57.2 236.8 L 57.2 267.7" id="36,0" style=""></path><path d="M 72.9 250.6 L 67.6 250.6 L 67.6 267.7" id="35,1" style=""></path><path d="M 72.9 250.6 L 78.1 250.6 L 78.1 267.7" id="35,2" style=""></path><path d="M 93.8 240.8 L 88.6 240.8 L 88.6 267.7" id="37,3" style=""></path><path d="M 93.8 240.8 L 99.0 240.8 L 99.0 267.7" id="37,4" style=""></path><path d="M 94.4 182.8 L 109.5 182.8 L 109.5 267.7" id="39,5" style=""></path><path d="M 125.1 243.2 L 119.9 243.2 L 119.9 267.7" id="40,6" style=""></path><path d="M 125.1 243.2 L 130.4 243.2 L 130.4 267.7" id="40,7" style=""></path><path d="M 133.0 202.0 L 140.8 202.0 L 140.8 267.7" id="41,8" style=""></path><path d="M 156.5 239.5 L 151.3 239.5 L 151.3 267.7" id="42,9" style=""></path><path d="M 156.5 239.5 L 161.7 239.5 L 161.7 267.7" id="42,10" style=""></path><path d="M 164.4 163.5 L 172.2 163.5 L 172.2 267.7" id="43,11" style=""></path><path d="M 187.9 207.9 L 182.6 207.9 L 182.6 267.7" id="45,12" style=""></path><path d="M 187.9 207.9 L 193.1 207.9 L 193.1 267.7" id="45,13" style=""></path><path d="M 211.4 216.1 L 203.6 216.1 L 203.6 267.7" id="47,14" style=""></path><path d="M 219.2 255.3 L 214.0 255.3 L 214.0 267.7" id="46,15" style=""></path><path d="M 219.2 255.3 L 224.5 255.3 L 224.5 267.7" id="46,16" style=""></path><path d="M 223.2 149.7 L 234.9 149.7 L 234.9 267.7" id="48,17" style=""></path><path d="M 250.6 239.2 L 245.4 239.2 L 245.4 267.7" id="50,18" style=""></path><path d="M 250.6 239.2 L 255.8 239.2 L 255.8 267.7" id="50,19" style=""></path><path d="M 258.4 237.7 L 266.3 237.7 L 266.3 267.7" id="51,20" style=""></path><path d="M 295.0 194.4 L 276.7 194.4 L 276.7 267.7" id="57,21" style=""></path><path d="M 292.4 263.4 L 287.2 263.4 L 287.2 267.7" id="52,22" style=""></path><path d="M 292.4 263.4 L 297.6 263.4 L 297.6 267.7" id="52,23" style=""></path><path d="M 300.3 253.1 L 308.1 253.1 L 308.1 267.7" id="53,24" style=""></path><path d="M 326.4 252.5 L 318.6 252.5 L 318.6 267.7" id="55,25" style=""></path><path d="M 334.2 257.2 L 329.0 257.2 L 329.0 267.7" id="54,26" style=""></path><path d="M 334.2 257.2 L 339.5 257.2 L 339.5 267.7" id="54,27" style=""></path><path d="M 355.2 186.7 L 349.9 186.7 L 349.9 267.7" id="58,28" style=""></path><path d="M 355.2 186.7 L 360.4 186.7 L 360.4 267.7" id="58,29" style=""></path><path d="M 376.1 206.0 L 370.8 206.0 L 370.8 267.7" id="59,30" style=""></path><path d="M 376.1 206.0 L 381.3 206.0 L 381.3 267.7" id="59,31" style=""></path><path d="M 397.0 237.0 L 391.7 237.0 L 391.7 267.7" id="63,32" style=""></path><path d="M 397.0 237.0 L 402.2 237.0 L 402.2 267.7" id="63,33" style=""></path><path d="M 283.0 79.6 L 412.7 79.6 L 412.7 267.7" id="68,34" style=""></path><path d="M 65.0 236.8 L 72.9 236.8 L 72.9 250.6" id="36,35" style=""></path><path d="M 79.4 229.1 L 65.0 229.1 L 65.0 236.8" id="38,36" style=""></path><path d="M 79.4 229.1 L 93.8 229.1 L 93.8 240.8" id="38,37" style=""></path><path d="M 94.4 182.8 L 79.4 182.8 L 79.4 229.1" id="39,38" style=""></path><path d="M 153.3 90.9 L 94.4 90.9 L 94.4 182.8" id="67,39" style=""></path><path d="M 133.0 202.0 L 125.1 202.0 L 125.1 243.2" id="41,40" style=""></path><path d="M 148.7 143.0 L 133.0 143.0 L 133.0 202.0" id="44,41" style=""></path><path d="M 164.4 163.5 L 156.5 163.5 L 156.5 239.5" id="43,42" style=""></path><path d="M 148.7 143.0 L 164.4 143.0 L 164.4 163.5" id="44,43" style=""></path><path d="M 212.1 113.8 L 148.7 113.8 L 148.7 143.0" id="66,44" style=""></path><path d="M 205.5 136.2 L 187.9 136.2 L 187.9 207.9" id="49,45" style=""></path><path d="M 211.4 216.1 L 219.2 216.1 L 219.2 255.3" id="47,46" style=""></path><path d="M 223.2 149.7 L 211.4 149.7 L 211.4 216.1" id="48,47" style=""></path><path d="M 205.5 136.2 L 223.2 136.2 L 223.2 149.7" id="49,48" style=""></path><path d="M 275.6 116.3 L 205.5 116.3 L 205.5 136.2" id="65,49" style=""></path><path d="M 258.4 237.7 L 250.6 237.7 L 250.6 239.2" id="51,50" style=""></path><path d="M 294.4 146.3 L 258.4 146.3 L 258.4 237.7" id="62,51" style=""></path><path d="M 300.3 253.1 L 292.4 253.1 L 292.4 263.4" id="53,52" style=""></path><path d="M 313.3 220.6 L 300.3 220.6 L 300.3 253.1" id="56,53" style=""></path><path d="M 326.4 252.5 L 334.2 252.5 L 334.2 257.2" id="55,54" style=""></path><path d="M 313.3 220.6 L 326.4 220.6 L 326.4 252.5" id="56,55" style=""></path><path d="M 295.0 194.4 L 313.3 194.4 L 313.3 220.6" id="57,56" style=""></path><path d="M 330.3 184.1 L 295.0 184.1 L 295.0 194.4" id="61,57" style=""></path><path d="M 365.6 185.5 L 355.2 185.5 L 355.2 186.7" id="60,58" style=""></path><path d="M 365.6 185.5 L 376.1 185.5 L 376.1 206.0" id="60,59" style=""></path><path d="M 330.3 184.1 L 365.6 184.1 L 365.6 185.5" id="61,60" style=""></path><path d="M 294.4 146.3 L 330.3 146.3 L 330.3 184.1" id="62,61" style=""></path><path d="M 345.7 146.1 L 294.4 146.1 L 294.4 146.3" id="64,62" style=""></path><path d="M 345.7 146.1 L 397.0 146.1 L 397.0 237.0" id="64,63" style=""></path><path d="M 275.6 116.3 L 345.7 116.3 L 345.7 146.1" id="65,64" style=""></path><path d="M 212.1 113.8 L 275.6 113.8 L 275.6 116.3" id="66,65" style=""></path><path d="M 153.3 90.9 L 212.1 90.9 L 212.1 113.8" id="67,66" style=""></path><path d="M 283.0 79.6 L 153.3 79.6 L 153.3 90.9" id="68,67" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(57.1903,267.683)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(67.6451,267.683)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(78.0999,267.683)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(88.5546,267.683)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(99.0094,267.683)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(109.464,267.683)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(119.919,267.683)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(130.374,267.683)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(140.828,267.683)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(151.283,267.683)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(161.738,267.683)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(172.193,267.683)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r34</text></g><g class="toytree-TipLabel" transform="translate(182.648,267.683)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(193.102,267.683)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r33</text></g><g class="toytree-TipLabel" transform="translate(203.557,267.683)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r32</text></g><g class="toytree-TipLabel" transform="translate(214.012,267.683)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(224.467,267.683)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(234.921,267.683)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(245.376,267.683)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(255.831,267.683)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r30</text></g><g class="toytree-TipLabel" transform="translate(266.286,267.683)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(276.74,267.683)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(287.195,267.683)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r28</text></g><g class="toytree-TipLabel" transform="translate(297.65,267.683)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(308.105,267.683)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(318.559,267.683)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(329.014,267.683)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(339.469,267.683)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r29</text></g><g class="toytree-TipLabel" transform="translate(349.924,267.683)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(360.379,267.683)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(370.833,267.683)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(381.288,267.683)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r31</text></g><g class="toytree-TipLabel" transform="translate(391.743,267.683)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(402.198,267.683)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(412.652,267.683)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g></g></g><g id="t4b473265df6d48d79a6e6041bb6f3cb8" class="toytree-Annotation-ColorScale" transform="translate(486.5183554665392,79.5792076028219)"><rect style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.75;fill:url(#t4b473265df6d48d79a6e6041bb6f3cb8-gradient-0)" x="0" y="0.0" width="12.0" height="188.10350949598694"></rect><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="188.10350949598694" x2="17.0" y2="188.10350949598694"></line><g transform="translate(17.0,188.10350949598694)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="141.0776321219902" x2="17.0" y2="141.0776321219902"></line><g transform="translate(17.0,141.0776321219902)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.25</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="94.05175474799347" x2="17.0" y2="94.05175474799347"></line><g transform="translate(17.0,94.05175474799347)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="47.02587737399672" x2="17.0" y2="47.02587737399672"></line><g transform="translate(17.0,47.02587737399672)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.75</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="0.0" x2="17.0" y2="0.0"></line><g transform="translate(17.0,0.0)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(6.0,-22.4)"><text x="-57.666000000000004" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Foraging proportion</text></g></g></g><g transform="translate(300.0,42.0)"><text x="-141.19000000000003" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Proportion of activity allocated to foraging</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tfd6d81558036456497c616f302275ab7";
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
        })(modules["toyplot.coordinates.Axis"],"tce51cde58d52434da2131f3d90edadd1",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.471748895308936, "min": -0.5154175430503702}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Applications

- Use the [PGLM analysis page](pcm-pglm.md) to examine coefficient estimates, convergence, dispersion, and uncertainty for supported fitting paths. In simulation studies, compare repeated estimates with the known generating values and report failures.
- Use [PGLS simulation](pcm-simulate-pgls.md) when the response is Gaussian and the effects are additive on its original scale.
- Use [multivariate simulation](pcm-simulate-multivariate.md) when the scientific question concerns joint evolutionary changes among continuous traits, rather than a response conditional on supplied predictors.
- Use [discrete CTMC simulation](pcm-simulate-discrete.md) when a binary or categorical trait itself evolves through transitions along branches. Binary PGLM responses are sampled at tips from latent probabilities; they do not supply a complete discrete transition history.

For repeated studies, keep the predictors fixed when assessing conditional regression performance, or regenerate them when predictor evolution is part of the experiment. Those choices answer different questions.

## Validation

This simulation framework is rigorously tested against independently specified latent Gaussian and observation distributions through its public interface. A confirmation study checks **160,000 complete response simulations** across eight scenarios; all **518 statistical checks** and **27 deterministic checks** passed. The [analytic validation record](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_simulation/results-pglm-analytic.json) records the confirmation results and their source provenance.

The reference covariance is built directly from shared branch paths, including root-height normalization and Pagel's lambda. Independent Gaussian checks examine latent means, variances, covariance, and joint distribution shape. Separate family CDF calculations check the conditional observation distributions, independence of observation noise across tips, and independence from latent variation. Numerical integration over the Gaussian predictor supplies an additional check of the complete distribution of observed responses.

The scenarios cover binomial and its Bernoulli alias, Poisson, negative binomial, Gamma with log and inverse links, and Beta responses. They include zero latent variance, a zero-length branch, unequal root-to-tip distances, explicit dispersion parameters, and reordered predictor rows. Statistical acceptance bounds are specified before sampling and corrected across comparisons; integration error is included in those bounds. Negative-control tests deliberately alter latent covariance, links, response dispersion, and the relationship between latent values and observations to verify that these checks detect incorrect generators. Independent reference tests also recover elementary Poisson, geometric, exponential, uniform, and Bernoulli probabilities in special cases, providing a check on the validation calculations themselves.

The [regression tests](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/tests/pcm/test_sim_pglm.py) additionally check formula handling, returned indices, predictor overrides, valid parameter domains, reproducible seeds, and observation-family moments. This evidence establishes the stated generator's behavior. Performance of the approximate fitter is evaluated separately in the [PGLM analysis documentation](pcm-pglm.md).

## References

- Grafen, A. (1989). [The phylogenetic regression](https://doi.org/10.1098/rstb.1989.0106). *Philosophical Transactions of the Royal Society B*, 326, 119–157. Regression with phylogenetic dependence.
- Pagel, M. (1999). [Inferring the historical patterns of biological evolution](https://doi.org/10.1038/44766). *Nature*, 401, 877–884. Covariance transformations and likelihood-based comparative inference.

These references explain the comparative framework. The latent Gaussian process, family parameterizations, and root conditioning for this implementation are specified explicitly above.
