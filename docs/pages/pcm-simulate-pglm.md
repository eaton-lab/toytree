<div class="nb-md-page-hook" aria-hidden="true"></div>

# Simulate PGLM responses

`simulate_pglm_trait` generates a response from supplied predictors while allowing relatives to share unmeasured influences. Use it for questions involving binary occurrence, species counts, positive measurements, or proportions, where a Gaussian response can be inappropriate. For example, we can ask how a count analysis behaves when a measured ecological predictor explains some variation but related species also share an unobserved tendency toward higher counts.

This page develops a Poisson example, then shows how to generate binary observations, overdispersed counts, positive measurements, and proportions. The [simulation overview](pcm-simulate-traits.md) helps choose a generator; [PGLS simulation](pcm-simulate-pgls.md) covers Gaussian responses. Phylogenetic regression and the covariance transformation have roots in [Grafen (1989) and Pagel (1999)](#references). The precise latent observation model used by this simulator is described below.


```python
import numpy as np
import pandas as pd
import toyplot
import toytree

```


```python
# Use the same dated tree as the continuous and discrete examples.
tree = toytree.rtree.birth_death_conditioned_tree(
    ntips=35,
    crown_age=3,
    seed=321,
)

```

## Choose observations that match the question

| Observed quantity | Family | Example question |
| --- | --- | --- |
| One absence/presence score per species | Bernoulli/binomial | Does size predict occurrence? |
| A nonnegative count | Poisson | Does habitat affect the number of resources used? |
| Counts with extra conditional variation | Negative binomial | Does an effect remain detectable with overdispersion? |
| A strictly positive measurement | Gamma | Does size predict a positive duration? |
| A continuous proportion between zero and one | Beta | Does a predictor affect activity allocation? |

We use Poisson counts for the main experiment, then change the observation family in smaller examples. These models generate tip responses conditional on predictors. For gain-and-loss evolution along branches, use [discrete CTMC simulation](pcm-simulate-discrete.md).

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
    width=700, height=720,
    layout="r",
    scale_bar=True,
    tip_labels_style={"font-size": 10},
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
    offset=35, depth=38,
)
count_mark = tree.annotate.add_tip_bars(
    axes,
    data="count",
    depth=85,
    color="darkcyan",
    offset=83,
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
    gap=45,
    label="Habitat",
)
count_scale = tree.annotate.add_axes_scale_bar_to_mark(
    axes,
    count_mark,
    label="Observed count",
)
```


<div class="toyplot" id="tb4b916c2a7cf48bb8fa0b22f0064cd9d" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="700.0px" height="720.0px" viewBox="0 0 700.0 720.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t21f08098e36a4b67af72d9c2e41f0446"><defs><linearGradient x1="0%" y1="0%" x2="100%" y2="0%" id="t0371109b382d484f89da6717410db573-gradient-0"><stop offset="0.0%" stop-color="rgb(2.0%,18.8%,38.0%)" stop-opacity="1.0"></stop><stop offset="0.39215686274509803%" stop-color="rgb(2.4%,19.7%,39.2%)" stop-opacity="1.0"></stop><stop offset="0.7843137254901961%" stop-color="rgb(2.8%,20.5%,40.3%)" stop-opacity="1.0"></stop><stop offset="1.1764705882352942%" stop-color="rgb(3.3%,21.3%,41.5%)" stop-opacity="1.0"></stop><stop offset="1.5686274509803921%" stop-color="rgb(3.7%,22.1%,42.7%)" stop-opacity="1.0"></stop><stop offset="1.9607843137254901%" stop-color="rgb(4.1%,23.0%,43.8%)" stop-opacity="1.0"></stop><stop offset="2.3529411764705883%" stop-color="rgb(4.5%,23.8%,45.0%)" stop-opacity="1.0"></stop><stop offset="2.7450980392156863%" stop-color="rgb(5.0%,24.6%,46.1%)" stop-opacity="1.0"></stop><stop offset="3.1372549019607843%" stop-color="rgb(5.4%,25.5%,47.3%)" stop-opacity="1.0"></stop><stop offset="3.5294117647058822%" stop-color="rgb(5.8%,26.3%,48.4%)" stop-opacity="1.0"></stop><stop offset="3.9215686274509802%" stop-color="rgb(6.3%,27.1%,49.6%)" stop-opacity="1.0"></stop><stop offset="4.313725490196078%" stop-color="rgb(6.7%,28.0%,50.7%)" stop-opacity="1.0"></stop><stop offset="4.705882352941177%" stop-color="rgb(7.1%,28.8%,51.9%)" stop-opacity="1.0"></stop><stop offset="5.098039215686274%" stop-color="rgb(7.6%,29.6%,53.0%)" stop-opacity="1.0"></stop><stop offset="5.490196078431373%" stop-color="rgb(8.0%,30.4%,54.2%)" stop-opacity="1.0"></stop><stop offset="5.88235294117647%" stop-color="rgb(8.4%,31.3%,55.3%)" stop-opacity="1.0"></stop><stop offset="6.2745098039215685%" stop-color="rgb(8.9%,32.1%,56.5%)" stop-opacity="1.0"></stop><stop offset="6.666666666666667%" stop-color="rgb(9.3%,32.9%,57.6%)" stop-opacity="1.0"></stop><stop offset="7.0588235294117645%" stop-color="rgb(9.7%,33.8%,58.8%)" stop-opacity="1.0"></stop><stop offset="7.450980392156863%" stop-color="rgb(10.1%,34.6%,60.0%)" stop-opacity="1.0"></stop><stop offset="7.8431372549019605%" stop-color="rgb(10.6%,35.4%,61.1%)" stop-opacity="1.0"></stop><stop offset="8.235294117647058%" stop-color="rgb(11.0%,36.3%,62.3%)" stop-opacity="1.0"></stop><stop offset="8.627450980392156%" stop-color="rgb(11.4%,37.1%,63.4%)" stop-opacity="1.0"></stop><stop offset="9.019607843137255%" stop-color="rgb(11.9%,37.9%,64.6%)" stop-opacity="1.0"></stop><stop offset="9.411764705882353%" stop-color="rgb(12.3%,38.8%,65.7%)" stop-opacity="1.0"></stop><stop offset="9.803921568627452%" stop-color="rgb(12.7%,39.6%,66.9%)" stop-opacity="1.0"></stop><stop offset="10.196078431372548%" stop-color="rgb(13.2%,40.3%,67.6%)" stop-opacity="1.0"></stop><stop offset="10.588235294117647%" stop-color="rgb(13.7%,41.0%,68.0%)" stop-opacity="1.0"></stop><stop offset="10.980392156862745%" stop-color="rgb(14.2%,41.7%,68.3%)" stop-opacity="1.0"></stop><stop offset="11.372549019607844%" stop-color="rgb(14.8%,42.4%,68.7%)" stop-opacity="1.0"></stop><stop offset="11.76470588235294%" stop-color="rgb(15.3%,43.1%,69.0%)" stop-opacity="1.0"></stop><stop offset="12.156862745098039%" stop-color="rgb(15.8%,43.8%,69.4%)" stop-opacity="1.0"></stop><stop offset="12.549019607843137%" stop-color="rgb(16.3%,44.5%,69.8%)" stop-opacity="1.0"></stop><stop offset="12.941176470588236%" stop-color="rgb(16.9%,45.2%,70.1%)" stop-opacity="1.0"></stop><stop offset="13.333333333333334%" stop-color="rgb(17.4%,45.9%,70.5%)" stop-opacity="1.0"></stop><stop offset="13.72549019607843%" stop-color="rgb(17.9%,46.6%,70.8%)" stop-opacity="1.0"></stop><stop offset="14.117647058823529%" stop-color="rgb(18.4%,47.3%,71.2%)" stop-opacity="1.0"></stop><stop offset="14.509803921568627%" stop-color="rgb(19.0%,48.0%,71.5%)" stop-opacity="1.0"></stop><stop offset="14.901960784313726%" stop-color="rgb(19.5%,48.7%,71.9%)" stop-opacity="1.0"></stop><stop offset="15.294117647058822%" stop-color="rgb(20.0%,49.3%,72.2%)" stop-opacity="1.0"></stop><stop offset="15.686274509803921%" stop-color="rgb(20.5%,50.0%,72.6%)" stop-opacity="1.0"></stop><stop offset="16.07843137254902%" stop-color="rgb(21.0%,50.7%,72.9%)" stop-opacity="1.0"></stop><stop offset="16.470588235294116%" stop-color="rgb(21.6%,51.4%,73.3%)" stop-opacity="1.0"></stop><stop offset="16.862745098039216%" stop-color="rgb(22.1%,52.1%,73.6%)" stop-opacity="1.0"></stop><stop offset="17.254901960784313%" stop-color="rgb(22.6%,52.8%,74.0%)" stop-opacity="1.0"></stop><stop offset="17.647058823529413%" stop-color="rgb(23.1%,53.5%,74.3%)" stop-opacity="1.0"></stop><stop offset="18.03921568627451%" stop-color="rgb(23.7%,54.2%,74.7%)" stop-opacity="1.0"></stop><stop offset="18.431372549019606%" stop-color="rgb(24.2%,54.9%,75.1%)" stop-opacity="1.0"></stop><stop offset="18.823529411764707%" stop-color="rgb(24.7%,55.6%,75.4%)" stop-opacity="1.0"></stop><stop offset="19.215686274509803%" stop-color="rgb(25.2%,56.3%,75.8%)" stop-opacity="1.0"></stop><stop offset="19.607843137254903%" stop-color="rgb(25.8%,57.0%,76.1%)" stop-opacity="1.0"></stop><stop offset="20.0%" stop-color="rgb(26.3%,57.6%,76.5%)" stop-opacity="1.0"></stop><stop offset="20.392156862745097%" stop-color="rgb(27.5%,58.4%,76.9%)" stop-opacity="1.0"></stop><stop offset="20.784313725490197%" stop-color="rgb(28.7%,59.2%,77.3%)" stop-opacity="1.0"></stop><stop offset="21.176470588235293%" stop-color="rgb(29.9%,60.0%,77.7%)" stop-opacity="1.0"></stop><stop offset="21.56862745098039%" stop-color="rgb(31.1%,60.7%,78.1%)" stop-opacity="1.0"></stop><stop offset="21.96078431372549%" stop-color="rgb(32.3%,61.5%,78.5%)" stop-opacity="1.0"></stop><stop offset="22.352941176470587%" stop-color="rgb(33.6%,62.3%,79.0%)" stop-opacity="1.0"></stop><stop offset="22.745098039215687%" stop-color="rgb(34.8%,63.0%,79.4%)" stop-opacity="1.0"></stop><stop offset="23.137254901960784%" stop-color="rgb(36.0%,63.8%,79.8%)" stop-opacity="1.0"></stop><stop offset="23.52941176470588%" stop-color="rgb(37.2%,64.6%,80.2%)" stop-opacity="1.0"></stop><stop offset="23.92156862745098%" stop-color="rgb(38.4%,65.3%,80.6%)" stop-opacity="1.0"></stop><stop offset="24.313725490196077%" stop-color="rgb(39.6%,66.1%,81.0%)" stop-opacity="1.0"></stop><stop offset="24.705882352941178%" stop-color="rgb(40.9%,66.9%,81.5%)" stop-opacity="1.0"></stop><stop offset="25.098039215686274%" stop-color="rgb(42.1%,67.6%,81.9%)" stop-opacity="1.0"></stop><stop offset="25.49019607843137%" stop-color="rgb(43.3%,68.4%,82.3%)" stop-opacity="1.0"></stop><stop offset="25.88235294117647%" stop-color="rgb(44.5%,69.2%,82.7%)" stop-opacity="1.0"></stop><stop offset="26.274509803921568%" stop-color="rgb(45.7%,70.0%,83.1%)" stop-opacity="1.0"></stop><stop offset="26.666666666666668%" stop-color="rgb(46.9%,70.7%,83.5%)" stop-opacity="1.0"></stop><stop offset="27.058823529411764%" stop-color="rgb(48.1%,71.5%,83.9%)" stop-opacity="1.0"></stop><stop offset="27.45098039215686%" stop-color="rgb(49.4%,72.3%,84.4%)" stop-opacity="1.0"></stop><stop offset="27.84313725490196%" stop-color="rgb(50.6%,73.0%,84.8%)" stop-opacity="1.0"></stop><stop offset="28.235294117647058%" stop-color="rgb(51.8%,73.8%,85.2%)" stop-opacity="1.0"></stop><stop offset="28.627450980392158%" stop-color="rgb(53.0%,74.6%,85.6%)" stop-opacity="1.0"></stop><stop offset="29.019607843137255%" stop-color="rgb(54.2%,75.3%,86.0%)" stop-opacity="1.0"></stop><stop offset="29.41176470588235%" stop-color="rgb(55.4%,76.1%,86.4%)" stop-opacity="1.0"></stop><stop offset="29.80392156862745%" stop-color="rgb(56.6%,76.9%,86.9%)" stop-opacity="1.0"></stop><stop offset="30.19607843137255%" stop-color="rgb(57.7%,77.5%,87.2%)" stop-opacity="1.0"></stop><stop offset="30.588235294117645%" stop-color="rgb(58.7%,78.0%,87.5%)" stop-opacity="1.0"></stop><stop offset="30.980392156862745%" stop-color="rgb(59.7%,78.5%,87.8%)" stop-opacity="1.0"></stop><stop offset="31.372549019607842%" stop-color="rgb(60.6%,79.0%,88.0%)" stop-opacity="1.0"></stop><stop offset="31.764705882352942%" stop-color="rgb(61.6%,79.5%,88.3%)" stop-opacity="1.0"></stop><stop offset="32.15686274509804%" stop-color="rgb(62.6%,80.0%,88.6%)" stop-opacity="1.0"></stop><stop offset="32.549019607843135%" stop-color="rgb(63.6%,80.5%,88.9%)" stop-opacity="1.0"></stop><stop offset="32.94117647058823%" stop-color="rgb(64.5%,80.9%,89.1%)" stop-opacity="1.0"></stop><stop offset="33.333333333333336%" stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0"></stop><stop offset="33.72549019607843%" stop-color="rgb(66.5%,81.9%,89.7%)" stop-opacity="1.0"></stop><stop offset="34.11764705882353%" stop-color="rgb(67.4%,82.4%,90.0%)" stop-opacity="1.0"></stop><stop offset="34.509803921568626%" stop-color="rgb(68.4%,82.9%,90.2%)" stop-opacity="1.0"></stop><stop offset="34.90196078431372%" stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0"></stop><stop offset="35.294117647058826%" stop-color="rgb(70.3%,83.9%,90.8%)" stop-opacity="1.0"></stop><stop offset="35.68627450980392%" stop-color="rgb(71.3%,84.4%,91.1%)" stop-opacity="1.0"></stop><stop offset="36.07843137254902%" stop-color="rgb(72.3%,84.9%,91.3%)" stop-opacity="1.0"></stop><stop offset="36.470588235294116%" stop-color="rgb(73.2%,85.4%,91.6%)" stop-opacity="1.0"></stop><stop offset="36.86274509803921%" stop-color="rgb(74.2%,85.9%,91.9%)" stop-opacity="1.0"></stop><stop offset="37.254901960784316%" stop-color="rgb(75.2%,86.4%,92.2%)" stop-opacity="1.0"></stop><stop offset="37.64705882352941%" stop-color="rgb(76.1%,86.9%,92.5%)" stop-opacity="1.0"></stop><stop offset="38.03921568627451%" stop-color="rgb(77.1%,87.3%,92.7%)" stop-opacity="1.0"></stop><stop offset="38.431372549019606%" stop-color="rgb(78.1%,87.8%,93.0%)" stop-opacity="1.0"></stop><stop offset="38.8235294117647%" stop-color="rgb(79.1%,88.3%,93.3%)" stop-opacity="1.0"></stop><stop offset="39.21568627450981%" stop-color="rgb(80.0%,88.8%,93.6%)" stop-opacity="1.0"></stop><stop offset="39.6078431372549%" stop-color="rgb(81.0%,89.3%,93.8%)" stop-opacity="1.0"></stop><stop offset="40.0%" stop-color="rgb(82.0%,89.8%,94.1%)" stop-opacity="1.0"></stop><stop offset="40.3921568627451%" stop-color="rgb(82.5%,90.1%,94.2%)" stop-opacity="1.0"></stop><stop offset="40.78431372549019%" stop-color="rgb(83.1%,90.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="41.1764705882353%" stop-color="rgb(83.7%,90.6%,94.4%)" stop-opacity="1.0"></stop><stop offset="41.568627450980394%" stop-color="rgb(84.3%,90.9%,94.5%)" stop-opacity="1.0"></stop><stop offset="41.96078431372549%" stop-color="rgb(84.9%,91.2%,94.7%)" stop-opacity="1.0"></stop><stop offset="42.35294117647059%" stop-color="rgb(85.5%,91.5%,94.8%)" stop-opacity="1.0"></stop><stop offset="42.745098039215684%" stop-color="rgb(86.1%,91.7%,94.9%)" stop-opacity="1.0"></stop><stop offset="43.13725490196078%" stop-color="rgb(86.6%,92.0%,95.0%)" stop-opacity="1.0"></stop><stop offset="43.529411764705884%" stop-color="rgb(87.2%,92.3%,95.1%)" stop-opacity="1.0"></stop><stop offset="43.92156862745098%" stop-color="rgb(87.8%,92.6%,95.2%)" stop-opacity="1.0"></stop><stop offset="44.31372549019608%" stop-color="rgb(88.4%,92.8%,95.3%)" stop-opacity="1.0"></stop><stop offset="44.705882352941174%" stop-color="rgb(89.0%,93.1%,95.4%)" stop-opacity="1.0"></stop><stop offset="45.09803921568627%" stop-color="rgb(89.6%,93.4%,95.5%)" stop-opacity="1.0"></stop><stop offset="45.490196078431374%" stop-color="rgb(90.1%,93.7%,95.6%)" stop-opacity="1.0"></stop><stop offset="45.88235294117647%" stop-color="rgb(90.7%,94.0%,95.7%)" stop-opacity="1.0"></stop><stop offset="46.27450980392157%" stop-color="rgb(91.3%,94.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="46.666666666666664%" stop-color="rgb(91.9%,94.5%,95.9%)" stop-opacity="1.0"></stop><stop offset="47.05882352941176%" stop-color="rgb(92.5%,94.8%,96.1%)" stop-opacity="1.0"></stop><stop offset="47.450980392156865%" stop-color="rgb(93.1%,95.1%,96.2%)" stop-opacity="1.0"></stop><stop offset="47.84313725490196%" stop-color="rgb(93.6%,95.3%,96.3%)" stop-opacity="1.0"></stop><stop offset="48.23529411764706%" stop-color="rgb(94.2%,95.6%,96.4%)" stop-opacity="1.0"></stop><stop offset="48.627450980392155%" stop-color="rgb(94.8%,95.9%,96.5%)" stop-opacity="1.0"></stop><stop offset="49.01960784313725%" stop-color="rgb(95.4%,96.2%,96.6%)" stop-opacity="1.0"></stop><stop offset="49.411764705882355%" stop-color="rgb(96.0%,96.4%,96.7%)" stop-opacity="1.0"></stop><stop offset="49.80392156862745%" stop-color="rgb(96.6%,96.7%,96.8%)" stop-opacity="1.0"></stop><stop offset="50.19607843137255%" stop-color="rgb(96.9%,96.6%,96.5%)" stop-opacity="1.0"></stop><stop offset="50.588235294117645%" stop-color="rgb(97.0%,96.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="50.98039215686274%" stop-color="rgb(97.1%,95.8%,95.0%)" stop-opacity="1.0"></stop><stop offset="51.372549019607845%" stop-color="rgb(97.2%,95.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="51.76470588235294%" stop-color="rgb(97.3%,94.9%,93.5%)" stop-opacity="1.0"></stop><stop offset="52.15686274509804%" stop-color="rgb(97.4%,94.5%,92.8%)" stop-opacity="1.0"></stop><stop offset="52.549019607843135%" stop-color="rgb(97.5%,94.1%,92.1%)" stop-opacity="1.0"></stop><stop offset="52.94117647058823%" stop-color="rgb(97.6%,93.6%,91.3%)" stop-opacity="1.0"></stop><stop offset="53.333333333333336%" stop-color="rgb(97.6%,93.2%,90.6%)" stop-opacity="1.0"></stop><stop offset="53.72549019607843%" stop-color="rgb(97.7%,92.8%,89.9%)" stop-opacity="1.0"></stop><stop offset="54.11764705882353%" stop-color="rgb(97.8%,92.3%,89.1%)" stop-opacity="1.0"></stop><stop offset="54.509803921568626%" stop-color="rgb(97.9%,91.9%,88.4%)" stop-opacity="1.0"></stop><stop offset="54.90196078431372%" stop-color="rgb(98.0%,91.5%,87.6%)" stop-opacity="1.0"></stop><stop offset="55.294117647058826%" stop-color="rgb(98.1%,91.0%,86.9%)" stop-opacity="1.0"></stop><stop offset="55.68627450980392%" stop-color="rgb(98.2%,90.6%,86.2%)" stop-opacity="1.0"></stop><stop offset="56.07843137254902%" stop-color="rgb(98.3%,90.2%,85.4%)" stop-opacity="1.0"></stop><stop offset="56.470588235294116%" stop-color="rgb(98.4%,89.8%,84.7%)" stop-opacity="1.0"></stop><stop offset="56.86274509803921%" stop-color="rgb(98.5%,89.3%,83.9%)" stop-opacity="1.0"></stop><stop offset="57.254901960784316%" stop-color="rgb(98.6%,88.9%,83.2%)" stop-opacity="1.0"></stop><stop offset="57.64705882352941%" stop-color="rgb(98.7%,88.5%,82.5%)" stop-opacity="1.0"></stop><stop offset="58.03921568627451%" stop-color="rgb(98.8%,88.0%,81.7%)" stop-opacity="1.0"></stop><stop offset="58.431372549019606%" stop-color="rgb(98.8%,87.6%,81.0%)" stop-opacity="1.0"></stop><stop offset="58.8235294117647%" stop-color="rgb(98.9%,87.2%,80.3%)" stop-opacity="1.0"></stop><stop offset="59.2156862745098%" stop-color="rgb(99.0%,86.7%,79.5%)" stop-opacity="1.0"></stop><stop offset="59.6078431372549%" stop-color="rgb(99.1%,86.3%,78.8%)" stop-opacity="1.0"></stop><stop offset="60.0%" stop-color="rgb(99.2%,85.9%,78.0%)" stop-opacity="1.0"></stop><stop offset="60.3921568627451%" stop-color="rgb(99.1%,85.1%,77.0%)" stop-opacity="1.0"></stop><stop offset="60.78431372549019%" stop-color="rgb(98.9%,84.2%,75.9%)" stop-opacity="1.0"></stop><stop offset="61.17647058823529%" stop-color="rgb(98.8%,83.4%,74.9%)" stop-opacity="1.0"></stop><stop offset="61.568627450980394%" stop-color="rgb(98.7%,82.6%,73.8%)" stop-opacity="1.0"></stop><stop offset="61.96078431372549%" stop-color="rgb(98.5%,81.7%,72.7%)" stop-opacity="1.0"></stop><stop offset="62.35294117647059%" stop-color="rgb(98.4%,80.9%,71.7%)" stop-opacity="1.0"></stop><stop offset="62.745098039215684%" stop-color="rgb(98.2%,80.1%,70.6%)" stop-opacity="1.0"></stop><stop offset="63.13725490196078%" stop-color="rgb(98.1%,79.2%,69.6%)" stop-opacity="1.0"></stop><stop offset="63.529411764705884%" stop-color="rgb(98.0%,78.4%,68.5%)" stop-opacity="1.0"></stop><stop offset="63.92156862745098%" stop-color="rgb(97.8%,77.6%,67.4%)" stop-opacity="1.0"></stop><stop offset="64.31372549019608%" stop-color="rgb(97.7%,76.7%,66.4%)" stop-opacity="1.0"></stop><stop offset="64.70588235294117%" stop-color="rgb(97.6%,75.9%,65.3%)" stop-opacity="1.0"></stop><stop offset="65.09803921568627%" stop-color="rgb(97.4%,75.1%,64.2%)" stop-opacity="1.0"></stop><stop offset="65.49019607843137%" stop-color="rgb(97.3%,74.3%,63.2%)" stop-opacity="1.0"></stop><stop offset="65.88235294117646%" stop-color="rgb(97.1%,73.4%,62.1%)" stop-opacity="1.0"></stop><stop offset="66.27450980392157%" stop-color="rgb(97.0%,72.6%,61.1%)" stop-opacity="1.0"></stop><stop offset="66.66666666666667%" stop-color="rgb(96.9%,71.8%,60.0%)" stop-opacity="1.0"></stop><stop offset="67.05882352941177%" stop-color="rgb(96.7%,70.9%,58.9%)" stop-opacity="1.0"></stop><stop offset="67.45098039215686%" stop-color="rgb(96.6%,70.1%,57.9%)" stop-opacity="1.0"></stop><stop offset="67.84313725490196%" stop-color="rgb(96.4%,69.3%,56.8%)" stop-opacity="1.0"></stop><stop offset="68.23529411764706%" stop-color="rgb(96.3%,68.4%,55.8%)" stop-opacity="1.0"></stop><stop offset="68.62745098039215%" stop-color="rgb(96.2%,67.6%,54.7%)" stop-opacity="1.0"></stop><stop offset="69.01960784313725%" stop-color="rgb(96.0%,66.8%,53.6%)" stop-opacity="1.0"></stop><stop offset="69.41176470588235%" stop-color="rgb(95.9%,66.0%,52.6%)" stop-opacity="1.0"></stop><stop offset="69.80392156862744%" stop-color="rgb(95.8%,65.1%,51.5%)" stop-opacity="1.0"></stop><stop offset="70.19607843137254%" stop-color="rgb(95.5%,64.2%,50.6%)" stop-opacity="1.0"></stop><stop offset="70.58823529411765%" stop-color="rgb(95.0%,63.1%,49.8%)" stop-opacity="1.0"></stop><stop offset="70.98039215686275%" stop-color="rgb(94.5%,62.1%,48.9%)" stop-opacity="1.0"></stop><stop offset="71.37254901960785%" stop-color="rgb(94.1%,61.0%,48.1%)" stop-opacity="1.0"></stop><stop offset="71.76470588235294%" stop-color="rgb(93.6%,59.9%,47.3%)" stop-opacity="1.0"></stop><stop offset="72.15686274509804%" stop-color="rgb(93.1%,58.9%,46.5%)" stop-opacity="1.0"></stop><stop offset="72.54901960784314%" stop-color="rgb(92.7%,57.8%,45.7%)" stop-opacity="1.0"></stop><stop offset="72.94117647058823%" stop-color="rgb(92.2%,56.7%,44.9%)" stop-opacity="1.0"></stop><stop offset="73.33333333333333%" stop-color="rgb(91.8%,55.7%,44.1%)" stop-opacity="1.0"></stop><stop offset="73.72549019607843%" stop-color="rgb(91.3%,54.6%,43.2%)" stop-opacity="1.0"></stop><stop offset="74.11764705882352%" stop-color="rgb(90.8%,53.6%,42.4%)" stop-opacity="1.0"></stop><stop offset="74.50980392156863%" stop-color="rgb(90.4%,52.5%,41.6%)" stop-opacity="1.0"></stop><stop offset="74.90196078431373%" stop-color="rgb(89.9%,51.4%,40.8%)" stop-opacity="1.0"></stop><stop offset="75.29411764705883%" stop-color="rgb(89.5%,50.4%,40.0%)" stop-opacity="1.0"></stop><stop offset="75.68627450980392%" stop-color="rgb(89.0%,49.3%,39.2%)" stop-opacity="1.0"></stop><stop offset="76.07843137254902%" stop-color="rgb(88.5%,48.3%,38.3%)" stop-opacity="1.0"></stop><stop offset="76.47058823529412%" stop-color="rgb(88.1%,47.2%,37.5%)" stop-opacity="1.0"></stop><stop offset="76.86274509803921%" stop-color="rgb(87.6%,46.1%,36.7%)" stop-opacity="1.0"></stop><stop offset="77.25490196078431%" stop-color="rgb(87.2%,45.1%,35.9%)" stop-opacity="1.0"></stop><stop offset="77.6470588235294%" stop-color="rgb(86.7%,44.0%,35.1%)" stop-opacity="1.0"></stop><stop offset="78.0392156862745%" stop-color="rgb(86.2%,43.0%,34.3%)" stop-opacity="1.0"></stop><stop offset="78.43137254901961%" stop-color="rgb(85.8%,41.9%,33.5%)" stop-opacity="1.0"></stop><stop offset="78.82352941176471%" stop-color="rgb(85.3%,40.8%,32.6%)" stop-opacity="1.0"></stop><stop offset="79.2156862745098%" stop-color="rgb(84.8%,39.8%,31.8%)" stop-opacity="1.0"></stop><stop offset="79.6078431372549%" stop-color="rgb(84.4%,38.7%,31.0%)" stop-opacity="1.0"></stop><stop offset="80.0%" stop-color="rgb(83.9%,37.6%,30.2%)" stop-opacity="1.0"></stop><stop offset="80.3921568627451%" stop-color="rgb(83.4%,36.5%,29.7%)" stop-opacity="1.0"></stop><stop offset="80.7843137254902%" stop-color="rgb(82.8%,35.4%,29.2%)" stop-opacity="1.0"></stop><stop offset="81.17647058823529%" stop-color="rgb(82.3%,34.3%,28.6%)" stop-opacity="1.0"></stop><stop offset="81.56862745098039%" stop-color="rgb(81.7%,33.2%,28.1%)" stop-opacity="1.0"></stop><stop offset="81.96078431372548%" stop-color="rgb(81.2%,32.1%,27.6%)" stop-opacity="1.0"></stop><stop offset="82.3529411764706%" stop-color="rgb(80.6%,31.0%,27.1%)" stop-opacity="1.0"></stop><stop offset="82.74509803921569%" stop-color="rgb(80.0%,29.9%,26.5%)" stop-opacity="1.0"></stop><stop offset="83.13725490196079%" stop-color="rgb(79.5%,28.8%,26.0%)" stop-opacity="1.0"></stop><stop offset="83.52941176470588%" stop-color="rgb(78.9%,27.7%,25.5%)" stop-opacity="1.0"></stop><stop offset="83.92156862745098%" stop-color="rgb(78.4%,26.6%,25.0%)" stop-opacity="1.0"></stop><stop offset="84.31372549019608%" stop-color="rgb(77.8%,25.5%,24.4%)" stop-opacity="1.0"></stop><stop offset="84.70588235294117%" stop-color="rgb(77.3%,24.4%,23.9%)" stop-opacity="1.0"></stop><stop offset="85.09803921568627%" stop-color="rgb(76.7%,23.3%,23.4%)" stop-opacity="1.0"></stop><stop offset="85.49019607843137%" stop-color="rgb(76.2%,22.1%,22.9%)" stop-opacity="1.0"></stop><stop offset="85.88235294117646%" stop-color="rgb(75.6%,21.0%,22.4%)" stop-opacity="1.0"></stop><stop offset="86.27450980392156%" stop-color="rgb(75.1%,19.9%,21.8%)" stop-opacity="1.0"></stop><stop offset="86.66666666666667%" stop-color="rgb(74.5%,18.8%,21.3%)" stop-opacity="1.0"></stop><stop offset="87.05882352941177%" stop-color="rgb(74.0%,17.7%,20.8%)" stop-opacity="1.0"></stop><stop offset="87.45098039215686%" stop-color="rgb(73.4%,16.6%,20.3%)" stop-opacity="1.0"></stop><stop offset="87.84313725490196%" stop-color="rgb(72.8%,15.5%,19.7%)" stop-opacity="1.0"></stop><stop offset="88.23529411764706%" stop-color="rgb(72.3%,14.4%,19.2%)" stop-opacity="1.0"></stop><stop offset="88.62745098039215%" stop-color="rgb(71.7%,13.3%,18.7%)" stop-opacity="1.0"></stop><stop offset="89.01960784313725%" stop-color="rgb(71.2%,12.2%,18.2%)" stop-opacity="1.0"></stop><stop offset="89.41176470588235%" stop-color="rgb(70.6%,11.1%,17.6%)" stop-opacity="1.0"></stop><stop offset="89.80392156862744%" stop-color="rgb(70.1%,10.0%,17.1%)" stop-opacity="1.0"></stop><stop offset="90.19607843137254%" stop-color="rgb(69.2%,9.2%,16.8%)" stop-opacity="1.0"></stop><stop offset="90.58823529411765%" stop-color="rgb(68.1%,8.9%,16.6%)" stop-opacity="1.0"></stop><stop offset="90.98039215686275%" stop-color="rgb(66.9%,8.5%,16.4%)" stop-opacity="1.0"></stop><stop offset="91.37254901960785%" stop-color="rgb(65.8%,8.1%,16.2%)" stop-opacity="1.0"></stop><stop offset="91.76470588235294%" stop-color="rgb(64.6%,7.8%,16.0%)" stop-opacity="1.0"></stop><stop offset="92.15686274509804%" stop-color="rgb(63.5%,7.4%,15.8%)" stop-opacity="1.0"></stop><stop offset="92.54901960784314%" stop-color="rgb(62.3%,7.0%,15.7%)" stop-opacity="1.0"></stop><stop offset="92.94117647058823%" stop-color="rgb(61.2%,6.6%,15.5%)" stop-opacity="1.0"></stop><stop offset="93.33333333333333%" stop-color="rgb(60.0%,6.3%,15.3%)" stop-opacity="1.0"></stop><stop offset="93.72549019607843%" stop-color="rgb(58.8%,5.9%,15.1%)" stop-opacity="1.0"></stop><stop offset="94.11764705882352%" stop-color="rgb(57.7%,5.5%,14.9%)" stop-opacity="1.0"></stop><stop offset="94.50980392156863%" stop-color="rgb(56.5%,5.2%,14.7%)" stop-opacity="1.0"></stop><stop offset="94.90196078431373%" stop-color="rgb(55.4%,4.8%,14.6%)" stop-opacity="1.0"></stop><stop offset="95.29411764705883%" stop-color="rgb(54.2%,4.4%,14.4%)" stop-opacity="1.0"></stop><stop offset="95.68627450980392%" stop-color="rgb(53.1%,4.1%,14.2%)" stop-opacity="1.0"></stop><stop offset="96.07843137254902%" stop-color="rgb(51.9%,3.7%,14.0%)" stop-opacity="1.0"></stop><stop offset="96.47058823529412%" stop-color="rgb(50.8%,3.3%,13.8%)" stop-opacity="1.0"></stop><stop offset="96.86274509803921%" stop-color="rgb(49.6%,3.0%,13.6%)" stop-opacity="1.0"></stop><stop offset="97.25490196078431%" stop-color="rgb(48.5%,2.6%,13.4%)" stop-opacity="1.0"></stop><stop offset="97.6470588235294%" stop-color="rgb(47.3%,2.2%,13.3%)" stop-opacity="1.0"></stop><stop offset="98.0392156862745%" stop-color="rgb(46.2%,1.8%,13.1%)" stop-opacity="1.0"></stop><stop offset="98.43137254901961%" stop-color="rgb(45.0%,1.5%,12.9%)" stop-opacity="1.0"></stop><stop offset="98.82352941176471%" stop-color="rgb(43.9%,1.1%,12.7%)" stop-opacity="1.0"></stop><stop offset="99.2156862745098%" stop-color="rgb(42.7%,0.7%,12.5%)" stop-opacity="1.0"></stop><stop offset="99.6078431372549%" stop-color="rgb(41.5%,0.4%,12.3%)" stop-opacity="1.0"></stop><stop offset="100.0%" stop-color="rgb(40.4%,0.0%,12.2%)" stop-opacity="1.0"></stop></linearGradient></defs><g class="toyplot-coordinates-Cartesian" id="t33ffe5a3f60a4a6a80d8094af7e716c2"><clipPath id="t9312ea9a890d42318db4fed1258e66f7"><rect x="50.0" y="-39.06534723223774" width="600.0" height="620.0"></rect></clipPath><g clip-path="url(#t9312ea9a890d42318db4fed1258e66f7)"></g><g class="toyplot-coordinates-Axis" id="tb0dcadc166d547109d962bc37ce6fd8f" transform="translate(50.0,580.9346527677623)"><line x1="5.492090926727846" y1="0" x2="432.24158623813196" y2="0" style=""></line><g><line x1="5.492090926727909" y1="0" x2="5.492090926727909" y2="-5.0" style=""></line><line x1="76.61700681196191" y1="0" x2="76.61700681196191" y2="-5.0" style=""></line><line x1="147.74192269719592" y1="0" x2="147.74192269719592" y2="-5.0" style=""></line><line x1="218.86683858242992" y1="0" x2="218.86683858242992" y2="-5.0" style=""></line><line x1="289.9917544676639" y1="0" x2="289.9917544676639" y2="-5.0" style=""></line><line x1="361.116670352898" y1="0" x2="361.116670352898" y2="-5.0" style=""></line><line x1="432.24158623813196" y1="0" x2="432.24158623813196" y2="-5.0" style=""></line></g><g><g transform="translate(5.492090926727909,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(76.61700681196191,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.5</text></g><g transform="translate(147.74192269719592,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(218.86683858242992,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(289.9917544676639,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(361.116670352898,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(432.24158623813196,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tea5460b76ebf4f9daded120ef1d4e945"><clipPath id="t97b3f12365ae4f8eb461e88007464a3f"><rect x="565.241586238132" y="126.2419234723415" width="85.0" height="454.69272929542075"></rect></clipPath><g clip-path="url(#t97b3f12365ae4f8eb461e88007464a3f)"></g><g class="toyplot-coordinates-Axis" id="tf9aa6569607946909bfe586075bcbe0c" transform="translate(565.241586238132,580.9346527677623)"><line x1="0" y1="0" x2="85.0" y2="0" style=""></line><g><line x1="0.0" y1="0" x2="0.0" y2="-5.0" style=""></line><line x1="28.333333333333332" y1="0" x2="28.333333333333332" y2="-5.0" style=""></line><line x1="56.666666666666664" y1="0" x2="56.666666666666664" y2="-5.0" style=""></line><line x1="85.0" y1="0" x2="85.0" y2="-5.0" style=""></line></g><g><g transform="translate(0.0,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(28.333333333333332,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(56.666666666666664,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">8</text></g><g transform="translate(85.0,6.0)"><text x="-5.56" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">12</text></g></g><g transform="translate(42.5,22)"><text x="-45.678000000000004" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Observed count</text></g></g></g><g class="toyplot-coordinates-Cartesian" id="t56f26b55ea53483aab29677b412fa7b7"><clipPath id="t0499be677c114dd6ba404c7ff52677e1"><rect x="35.0" y="35.0" width="630.0" height="650.0"></rect></clipPath><g clip-path="url(#t0499be677c114dd6ba404c7ff52677e1)"><g class="toytree-Annotation-TipTiles" id="t505808febe4d4d39ba5669fdc37c6e51" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 517.24159 553.40171 L 555.24159 553.40171 L 555.24159 566.46759 L 517.24159 566.46759 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 517.24159 540.33583 L 555.24159 540.33583 L 555.24159 553.40171 L 517.24159 553.40171 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 517.24159 527.26995 L 555.24159 527.26995 L 555.24159 540.33583 L 517.24159 540.33583 Z" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 517.24159 514.20406 L 555.24159 514.20406 L 555.24159 527.26995 L 517.24159 527.26995 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 517.24159 501.13818 L 555.24159 501.13818 L 555.24159 514.20406 L 517.24159 514.20406 Z" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 517.24159 488.0723 L 555.24159 488.0723 L 555.24159 501.13818 L 517.24159 501.13818 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 517.24159 475.00641 L 555.24159 475.00641 L 555.24159 488.0723 L 517.24159 488.0723 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 517.24159 461.94053 L 555.24159 461.94053 L 555.24159 475.00641 L 517.24159 475.00641 Z" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 517.24159 448.87465 L 555.24159 448.87465 L 555.24159 461.94053 L 517.24159 461.94053 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 517.24159 435.80876 L 555.24159 435.80876 L 555.24159 448.87465 L 517.24159 448.87465 Z" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 517.24159 422.74288 L 555.24159 422.74288 L 555.24159 435.80876 L 517.24159 435.80876 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 517.24159 409.677 L 555.24159 409.677 L 555.24159 422.74288 L 517.24159 422.74288 Z" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 517.24159 396.61111 L 555.24159 396.61111 L 555.24159 409.677 L 517.24159 409.677 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 517.24159 383.54523 L 555.24159 383.54523 L 555.24159 396.61111 L 517.24159 396.61111 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 517.24159 370.47935 L 555.24159 370.47935 L 555.24159 383.54523 L 517.24159 383.54523 Z" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 517.24159 357.41347 L 555.24159 357.41347 L 555.24159 370.47935 L 517.24159 370.47935 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 517.24159 344.34758 L 555.24159 344.34758 L 555.24159 357.41347 L 517.24159 357.41347 Z" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 517.24159 331.2817 L 555.24159 331.2817 L 555.24159 344.34758 L 517.24159 344.34758 Z" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 517.24159 318.21582 L 555.24159 318.21582 L 555.24159 331.2817 L 517.24159 331.2817 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 517.24159 305.14993 L 555.24159 305.14993 L 555.24159 318.21582 L 517.24159 318.21582 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 517.24159 292.08405 L 555.24159 292.08405 L 555.24159 305.14993 L 517.24159 305.14993 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 517.24159 279.01817 L 555.24159 279.01817 L 555.24159 292.08405 L 517.24159 292.08405 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 517.24159 265.95228 L 555.24159 265.95228 L 555.24159 279.01817 L 517.24159 279.01817 Z" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 517.24159 252.8864 L 555.24159 252.8864 L 555.24159 265.95228 L 517.24159 265.95228 Z" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 517.24159 239.82052 L 555.24159 239.82052 L 555.24159 252.8864 L 517.24159 252.8864 Z" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 517.24159 226.75464 L 555.24159 226.75464 L 555.24159 239.82052 L 517.24159 239.82052 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 517.24159 213.68875 L 555.24159 213.68875 L 555.24159 226.75464 L 517.24159 226.75464 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 517.24159 200.62287 L 555.24159 200.62287 L 555.24159 213.68875 L 517.24159 213.68875 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 517.24159 187.55699 L 555.24159 187.55699 L 555.24159 200.62287 L 517.24159 200.62287 Z" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 517.24159 174.4911 L 555.24159 174.4911 L 555.24159 187.55699 L 517.24159 187.55699 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 517.24159 161.42522 L 555.24159 161.42522 L 555.24159 174.4911 L 517.24159 174.4911 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 517.24159 148.35934 L 555.24159 148.35934 L 555.24159 161.42522 L 517.24159 161.42522 Z" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-32" d="M 517.24159 135.29345 L 555.24159 135.29345 L 555.24159 148.35934 L 517.24159 148.35934 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-33" d="M 517.24159 122.22757 L 555.24159 122.22757 L 555.24159 135.29345 L 517.24159 135.29345 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-34" d="M 517.24159 109.16169 L 555.24159 109.16169 L 555.24159 122.22757 L 517.24159 122.22757 Z" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-Annotation-TipBars" id="t40e2b5752c8641bc9305adc6a76e202c" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipBar-0" d="M 565.24159 554.7083 L 572.32492 554.7083 L 572.32492 565.16101 L 565.24159 565.16101 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r19: 1</title></path><path id="TipBar-1" d="M 565.24159 541.64242 L 579.40825 541.64242 L 579.40825 552.09512 L 565.24159 552.09512 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r16: 2</title></path><path id="TipBar-2" d="M 565.24159 528.57653 L 579.40825 528.57653 L 579.40825 539.02924 L 565.24159 539.02924 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r0: 2</title></path><path id="TipBar-3" d="M 565.24159 515.51065 L 565.24159 515.51065 L 565.24159 525.96336 L 565.24159 525.96336 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r21: 0</title></path><path id="TipBar-4" d="M 565.24159 502.44477 L 650.24159 502.44477 L 650.24159 512.89747 L 565.24159 512.89747 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r22: 12</title></path><path id="TipBar-5" d="M 565.24159 489.37888 L 572.32492 489.37888 L 572.32492 499.83159 L 565.24159 499.83159 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r1: 1</title></path><path id="TipBar-6" d="M 565.24159 476.313 L 565.24159 476.313 L 565.24159 486.76571 L 565.24159 486.76571 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r14: 0</title></path><path id="TipBar-7" d="M 565.24159 463.24712 L 600.65825 463.24712 L 600.65825 473.69982 L 565.24159 473.69982 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r12: 5</title></path><path id="TipBar-8" d="M 565.24159 450.18124 L 572.32492 450.18124 L 572.32492 460.63394 L 565.24159 460.63394 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r23: 1</title></path><path id="TipBar-9" d="M 565.24159 437.11535 L 586.49159 437.11535 L 586.49159 447.56806 L 565.24159 447.56806 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r9: 3</title></path><path id="TipBar-10" d="M 565.24159 424.04947 L 586.49159 424.04947 L 586.49159 434.50218 L 565.24159 434.50218 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r7: 3</title></path><path id="TipBar-11" d="M 565.24159 410.98359 L 579.40825 410.98359 L 579.40825 421.43629 L 565.24159 421.43629 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r34: 2</title></path><path id="TipBar-12" d="M 565.24159 397.9177 L 572.32492 397.9177 L 572.32492 408.37041 L 565.24159 408.37041 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r27: 1</title></path><path id="TipBar-13" d="M 565.24159 384.85182 L 579.40825 384.85182 L 579.40825 395.30453 L 565.24159 395.30453 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r33: 2</title></path><path id="TipBar-14" d="M 565.24159 371.78594 L 572.32492 371.78594 L 572.32492 382.23864 L 565.24159 382.23864 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r32: 1</title></path><path id="TipBar-15" d="M 565.24159 358.72005 L 579.40825 358.72005 L 579.40825 369.17276 L 565.24159 369.17276 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r6: 2</title></path><path id="TipBar-16" d="M 565.24159 345.65417 L 600.65825 345.65417 L 600.65825 356.10688 L 565.24159 356.10688 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r26: 5</title></path><path id="TipBar-17" d="M 565.24159 332.58829 L 579.40825 332.58829 L 579.40825 343.04099 L 565.24159 343.04099 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r13: 2</title></path><path id="TipBar-18" d="M 565.24159 319.52241 L 593.57492 319.52241 L 593.57492 329.97511 L 565.24159 329.97511 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r24: 4</title></path><path id="TipBar-19" d="M 565.24159 306.45652 L 621.90825 306.45652 L 621.90825 316.90923 L 565.24159 316.90923 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r30: 8</title></path><path id="TipBar-20" d="M 565.24159 293.39064 L 593.57492 293.39064 L 593.57492 303.84335 L 565.24159 303.84335 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r8: 4</title></path><path id="TipBar-21" d="M 565.24159 280.32476 L 586.49159 280.32476 L 586.49159 290.77746 L 565.24159 290.77746 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r2: 3</title></path><path id="TipBar-22" d="M 565.24159 267.25887 L 607.74159 267.25887 L 607.74159 277.71158 L 565.24159 277.71158 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r28: 6</title></path><path id="TipBar-23" d="M 565.24159 254.19299 L 600.65825 254.19299 L 600.65825 264.6457 L 565.24159 264.6457 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r18: 5</title></path><path id="TipBar-24" d="M 565.24159 241.12711 L 593.57492 241.12711 L 593.57492 251.57981 L 565.24159 251.57981 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r5: 4</title></path><path id="TipBar-25" d="M 565.24159 228.06122 L 565.24159 228.06122 L 565.24159 238.51393 L 565.24159 238.51393 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r10: 0</title></path><path id="TipBar-26" d="M 565.24159 214.99534 L 572.32492 214.99534 L 572.32492 225.44805 L 565.24159 225.44805 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r3: 1</title></path><path id="TipBar-27" d="M 565.24159 201.92946 L 572.32492 201.92946 L 572.32492 212.38216 L 565.24159 212.38216 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r29: 1</title></path><path id="TipBar-28" d="M 565.24159 188.86357 L 565.24159 188.86357 L 565.24159 199.31628 L 565.24159 199.31628 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r20: 0</title></path><path id="TipBar-29" d="M 565.24159 175.79769 L 579.40825 175.79769 L 579.40825 186.2504 L 565.24159 186.2504 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r17: 2</title></path><path id="TipBar-30" d="M 565.24159 162.73181 L 572.32492 162.73181 L 572.32492 173.18452 L 565.24159 173.18452 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r4: 1</title></path><path id="TipBar-31" d="M 565.24159 149.66593 L 600.65825 149.66593 L 600.65825 160.11863 L 565.24159 160.11863 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r31: 5</title></path><path id="TipBar-32" d="M 565.24159 136.60004 L 572.32492 136.60004 L 572.32492 147.05275 L 565.24159 147.05275 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r11: 1</title></path><path id="TipBar-33" d="M 565.24159 123.53416 L 572.32492 123.53416 L 572.32492 133.98687 L 565.24159 133.98687 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r25: 1</title></path><path id="TipBar-34" d="M 565.24159 110.46828 L 565.24159 110.46828 L 565.24159 120.92098 L 565.24159 120.92098 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r15: 0</title></path></g><g class="toytree-mark-Toytree" id="t39578dfe66ea480484e83addd4873cb0"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 412.3 550.1 L 412.3 559.9 L 482.2 559.9" id="36,0" style=""></path><path d="M 443.5 540.3 L 443.5 546.9 L 482.2 546.9" id="35,1" style=""></path><path d="M 443.5 540.3 L 443.5 533.8 L 482.2 533.8" id="35,2" style=""></path><path d="M 421.2 514.2 L 421.2 520.7 L 482.2 520.7" id="37,3" style=""></path><path d="M 421.2 514.2 L 421.2 507.7 L 482.2 507.7" id="37,4" style=""></path><path d="M 289.6 513.4 L 289.6 494.6 L 482.2 494.6" id="39,5" style=""></path><path d="M 426.7 475.0 L 426.7 481.5 L 482.2 481.5" id="40,6" style=""></path><path d="M 426.7 475.0 L 426.7 468.5 L 482.2 468.5" id="40,7" style=""></path><path d="M 333.3 465.2 L 333.3 455.4 L 482.2 455.4" id="41,8" style=""></path><path d="M 418.4 435.8 L 418.4 442.3 L 482.2 442.3" id="42,9" style=""></path><path d="M 418.4 435.8 L 418.4 429.3 L 482.2 429.3" id="42,10" style=""></path><path d="M 245.9 426.0 L 245.9 416.2 L 482.2 416.2" id="43,11" style=""></path><path d="M 346.5 396.6 L 346.5 403.1 L 482.2 403.1" id="45,12" style=""></path><path d="M 346.5 396.6 L 346.5 390.1 L 482.2 390.1" id="45,13" style=""></path><path d="M 365.1 367.2 L 365.1 377.0 L 482.2 377.0" id="47,14" style=""></path><path d="M 454.3 357.4 L 454.3 363.9 L 482.2 363.9" id="46,15" style=""></path><path d="M 454.3 357.4 L 454.3 350.9 L 482.2 350.9" id="46,16" style=""></path><path d="M 214.6 352.5 L 214.6 337.8 L 482.2 337.8" id="48,17" style=""></path><path d="M 417.5 318.2 L 417.5 324.7 L 482.2 324.7" id="50,18" style=""></path><path d="M 417.5 318.2 L 417.5 311.7 L 482.2 311.7" id="50,19" style=""></path><path d="M 414.2 308.4 L 414.2 298.6 L 482.2 298.6" id="51,20" style=""></path><path d="M 316.0 262.7 L 316.0 285.6 L 482.2 285.6" id="57,21" style=""></path><path d="M 472.6 266.0 L 472.6 272.5 L 482.2 272.5" id="52,22" style=""></path><path d="M 472.6 266.0 L 472.6 259.4 L 482.2 259.4" id="52,23" style=""></path><path d="M 449.2 256.2 L 449.2 246.4 L 482.2 246.4" id="53,24" style=""></path><path d="M 447.7 223.5 L 447.7 233.3 L 482.2 233.3" id="55,25" style=""></path><path d="M 458.5 213.7 L 458.5 220.2 L 482.2 220.2" id="54,26" style=""></path><path d="M 458.5 213.7 L 458.5 207.2 L 482.2 207.2" id="54,27" style=""></path><path d="M 298.4 187.6 L 298.4 194.1 L 482.2 194.1" id="58,28" style=""></path><path d="M 298.4 187.6 L 298.4 181.0 L 482.2 181.0" id="58,29" style=""></path><path d="M 342.4 161.4 L 342.4 168.0 L 482.2 168.0" id="59,30" style=""></path><path d="M 342.4 161.4 L 342.4 154.9 L 482.2 154.9" id="59,31" style=""></path><path d="M 412.7 135.3 L 412.7 141.8 L 482.2 141.8" id="63,32" style=""></path><path d="M 412.7 135.3 L 412.7 128.8 L 482.2 128.8" id="63,33" style=""></path><path d="M 55.5 277.8 L 55.5 115.7 L 482.2 115.7" id="68,34" style=""></path><path d="M 412.3 550.1 L 412.3 540.3 L 443.5 540.3" id="36,35" style=""></path><path d="M 394.8 532.2 L 394.8 550.1 L 412.3 550.1" id="38,36" style=""></path><path d="M 394.8 532.2 L 394.8 514.2 L 421.2 514.2" id="38,37" style=""></path><path d="M 289.6 513.4 L 289.6 532.2 L 394.8 532.2" id="39,38" style=""></path><path d="M 81.1 439.8 L 81.1 513.4 L 289.6 513.4" id="67,39" style=""></path><path d="M 333.3 465.2 L 333.3 475.0 L 426.7 475.0" id="41,40" style=""></path><path d="M 199.4 445.6 L 199.4 465.2 L 333.3 465.2" id="44,41" style=""></path><path d="M 245.9 426.0 L 245.9 435.8 L 418.4 435.8" id="43,42" style=""></path><path d="M 199.4 445.6 L 199.4 426.0 L 245.9 426.0" id="44,43" style=""></path><path d="M 133.1 366.3 L 133.1 445.6 L 199.4 445.6" id="66,44" style=""></path><path d="M 184.0 374.6 L 184.0 396.6 L 346.5 396.6" id="49,45" style=""></path><path d="M 365.1 367.2 L 365.1 357.4 L 454.3 357.4" id="47,46" style=""></path><path d="M 214.6 352.5 L 214.6 367.2 L 365.1 367.2" id="48,47" style=""></path><path d="M 184.0 374.6 L 184.0 352.5 L 214.6 352.5" id="49,48" style=""></path><path d="M 138.8 287.0 L 138.8 374.6 L 184.0 374.6" id="65,49" style=""></path><path d="M 414.2 308.4 L 414.2 318.2 L 417.5 318.2" id="51,50" style=""></path><path d="M 206.8 263.5 L 206.8 308.4 L 414.2 308.4" id="62,51" style=""></path><path d="M 449.2 256.2 L 449.2 266.0 L 472.6 266.0" id="53,52" style=""></path><path d="M 375.4 239.8 L 375.4 256.2 L 449.2 256.2" id="56,53" style=""></path><path d="M 447.7 223.5 L 447.7 213.7 L 458.5 213.7" id="55,54" style=""></path><path d="M 375.4 239.8 L 375.4 223.5 L 447.7 223.5" id="56,55" style=""></path><path d="M 316.0 262.7 L 316.0 239.8 L 375.4 239.8" id="57,56" style=""></path><path d="M 292.6 218.6 L 292.6 262.7 L 316.0 262.7" id="61,57" style=""></path><path d="M 295.7 174.5 L 295.7 187.6 L 298.4 187.6" id="60,58" style=""></path><path d="M 295.7 174.5 L 295.7 161.4 L 342.4 161.4" id="60,59" style=""></path><path d="M 292.6 218.6 L 292.6 174.5 L 295.7 174.5" id="61,60" style=""></path><path d="M 206.8 263.5 L 206.8 218.6 L 292.6 218.6" id="62,61" style=""></path><path d="M 206.3 199.4 L 206.3 263.5 L 206.8 263.5" id="64,62" style=""></path><path d="M 206.3 199.4 L 206.3 135.3 L 412.7 135.3" id="64,63" style=""></path><path d="M 138.8 287.0 L 138.8 199.4 L 206.3 199.4" id="65,64" style=""></path><path d="M 133.1 366.3 L 133.1 287.0 L 138.8 287.0" id="66,65" style=""></path><path d="M 81.1 439.8 L 81.1 366.3 L 133.1 366.3" id="67,66" style=""></path><path d="M 55.5 277.8 L 55.5 439.8 L 81.1 439.8" id="68,67" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(482.242,559.935)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(482.242,546.869)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(482.242,533.803)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(482.242,520.737)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(482.242,507.671)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(482.242,494.605)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(482.242,481.539)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(482.242,468.473)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(482.242,455.408)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(482.242,442.342)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(482.242,429.276)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(482.242,416.21)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r34</text></g><g class="toytree-TipLabel" transform="translate(482.242,403.144)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(482.242,390.078)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r33</text></g><g class="toytree-TipLabel" transform="translate(482.242,377.012)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r32</text></g><g class="toytree-TipLabel" transform="translate(482.242,363.946)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(482.242,350.881)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(482.242,337.815)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(482.242,324.749)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(482.242,311.683)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r30</text></g><g class="toytree-TipLabel" transform="translate(482.242,298.617)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(482.242,285.551)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(482.242,272.485)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r28</text></g><g class="toytree-TipLabel" transform="translate(482.242,259.419)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(482.242,246.353)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(482.242,233.288)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(482.242,220.222)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(482.242,207.156)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r29</text></g><g class="toytree-TipLabel" transform="translate(482.242,194.09)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(482.242,181.024)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(482.242,167.958)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(482.242,154.892)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r31</text></g><g class="toytree-TipLabel" transform="translate(482.242,141.826)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(482.242,128.761)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(482.242,115.695)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g></g></g><g class="toytree-Annotation-Markers" id="t3d62a287a6c8405b8cb04e1749fccc08" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Mark-0" style="fill:rgb(98.8%,83.6%,75.1%);fill-opacity:1.0" transform="translate(482.242,559.935)"><circle r="4.0"></circle></g><g id="Mark-1" style="fill:rgb(96.7%,70.7%,58.6%);fill-opacity:1.0" transform="translate(482.242,546.869)"><circle r="4.0"></circle></g><g id="Mark-2" style="fill:rgb(98.4%,80.9%,71.7%);fill-opacity:1.0" transform="translate(482.242,533.803)"><circle r="4.0"></circle></g><g id="Mark-3" style="fill:rgb(97.5%,75.6%,64.9%);fill-opacity:1.0" transform="translate(482.242,520.737)"><circle r="4.0"></circle></g><g id="Mark-4" style="fill:rgb(88.6%,48.3%,38.4%);fill-opacity:1.0" transform="translate(482.242,507.671)"><circle r="4.0"></circle></g><g id="Mark-5" style="fill:rgb(98.5%,81.9%,72.9%);fill-opacity:1.0" transform="translate(482.242,494.605)"><circle r="4.0"></circle></g><g id="Mark-6" style="fill:rgb(70.4%,83.9%,90.8%);fill-opacity:1.0" transform="translate(482.242,481.539)"><circle r="4.0"></circle></g><g id="Mark-7" style="fill:rgb(83.1%,90.3%,94.3%);fill-opacity:1.0" transform="translate(482.242,468.473)"><circle r="4.0"></circle></g><g id="Mark-8" style="fill:rgb(96.9%,96.5%,96.2%);fill-opacity:1.0" transform="translate(482.242,455.408)"><circle r="4.0"></circle></g><g id="Mark-9" style="fill:rgb(65.7%,81.5%,89.5%);fill-opacity:1.0" transform="translate(482.242,442.342)"><circle r="4.0"></circle></g><g id="Mark-10" style="fill:rgb(84.8%,91.1%,94.6%);fill-opacity:1.0" transform="translate(482.242,429.276)"><circle r="4.0"></circle></g><g id="Mark-11" style="fill:rgb(97.6%,93.5%,91.1%);fill-opacity:1.0" transform="translate(482.242,416.21)"><circle r="4.0"></circle></g><g id="Mark-12" style="fill:rgb(99.1%,85.0%,76.9%);fill-opacity:1.0" transform="translate(482.242,403.144)"><circle r="4.0"></circle></g><g id="Mark-13" style="fill:rgb(94.8%,62.7%,49.4%);fill-opacity:1.0" transform="translate(482.242,390.078)"><circle r="4.0"></circle></g><g id="Mark-14" style="fill:rgb(92.8%,94.9%,96.1%);fill-opacity:1.0" transform="translate(482.242,377.012)"><circle r="4.0"></circle></g><g id="Mark-15" style="fill:rgb(97.7%,76.6%,66.2%);fill-opacity:1.0" transform="translate(482.242,363.946)"><circle r="4.0"></circle></g><g id="Mark-16" style="fill:rgb(96.9%,72.0%,60.3%);fill-opacity:1.0" transform="translate(482.242,350.881)"><circle r="4.0"></circle></g><g id="Mark-17" style="fill:rgb(98.3%,80.7%,71.4%);fill-opacity:1.0" transform="translate(482.242,337.815)"><circle r="4.0"></circle></g><g id="Mark-18" style="fill:rgb(97.6%,93.6%,91.2%);fill-opacity:1.0" transform="translate(482.242,324.749)"><circle r="4.0"></circle></g><g id="Mark-19" style="fill:rgb(97.3%,94.8%,93.3%);fill-opacity:1.0" transform="translate(482.242,311.683)"><circle r="4.0"></circle></g><g id="Mark-20" style="fill:rgb(98.4%,89.9%,85.0%);fill-opacity:1.0" transform="translate(482.242,298.617)"><circle r="4.0"></circle></g><g id="Mark-21" style="fill:rgb(92.1%,94.6%,96.0%);fill-opacity:1.0" transform="translate(482.242,285.551)"><circle r="4.0"></circle></g><g id="Mark-22" style="fill:rgb(97.4%,74.8%,63.9%);fill-opacity:1.0" transform="translate(482.242,272.485)"><circle r="4.0"></circle></g><g id="Mark-23" style="fill:rgb(97.2%,74.0%,62.9%);fill-opacity:1.0" transform="translate(482.242,259.419)"><circle r="4.0"></circle></g><g id="Mark-24" style="fill:rgb(97.6%,93.5%,91.1%);fill-opacity:1.0" transform="translate(482.242,246.353)"><circle r="4.0"></circle></g><g id="Mark-25" style="fill:rgb(84.3%,90.9%,94.5%);fill-opacity:1.0" transform="translate(482.242,233.288)"><circle r="4.0"></circle></g><g id="Mark-26" style="fill:rgb(91.3%,94.2%,95.8%);fill-opacity:1.0" transform="translate(482.242,220.222)"><circle r="4.0"></circle></g><g id="Mark-27" style="fill:rgb(90.4%,93.8%,95.7%);fill-opacity:1.0" transform="translate(482.242,207.156)"><circle r="4.0"></circle></g><g id="Mark-28" style="fill:rgb(38.3%,65.2%,80.6%);fill-opacity:1.0" transform="translate(482.242,194.09)"><circle r="4.0"></circle></g><g id="Mark-29" style="fill:rgb(76.6%,87.1%,92.6%);fill-opacity:1.0" transform="translate(482.242,181.024)"><circle r="4.0"></circle></g><g id="Mark-30" style="fill:rgb(67.8%,82.6%,90.1%);fill-opacity:1.0" transform="translate(482.242,167.958)"><circle r="4.0"></circle></g><g id="Mark-31" style="fill:rgb(97.4%,94.3%,92.4%);fill-opacity:1.0" transform="translate(482.242,154.892)"><circle r="4.0"></circle></g><g id="Mark-32" style="fill:rgb(11.7%,37.6%,64.1%);fill-opacity:1.0" transform="translate(482.242,141.826)"><circle r="4.0"></circle></g><g id="Mark-33" style="fill:rgb(6.5%,27.6%,50.3%);fill-opacity:1.0" transform="translate(482.242,128.761)"><circle r="4.0"></circle></g><g id="Mark-34" style="fill:rgb(97.4%,94.2%,92.2%);fill-opacity:1.0" transform="translate(482.242,115.695)"><circle r="4.0"></circle></g><g id="Mark-35" style="fill:rgb(98.9%,87.2%,80.2%);fill-opacity:1.0" transform="translate(443.5,540.336)"><circle r="4.0"></circle></g><g id="Mark-36" style="fill:rgb(98.2%,80.0%,70.5%);fill-opacity:1.0" transform="translate(412.271,550.135)"><circle r="4.0"></circle></g><g id="Mark-37" style="fill:rgb(96.5%,69.3%,56.9%);fill-opacity:1.0" transform="translate(421.16,514.204)"><circle r="4.0"></circle></g><g id="Mark-38" style="fill:rgb(98.3%,80.5%,71.2%);fill-opacity:1.0" transform="translate(394.755,532.17)"><circle r="4.0"></circle></g><g id="Mark-39" style="fill:rgb(97.7%,92.9%,90.1%);fill-opacity:1.0" transform="translate(289.632,513.387)"><circle r="4.0"></circle></g><g id="Mark-40" style="fill:rgb(84.4%,91.0%,94.6%);fill-opacity:1.0" transform="translate(426.714,475.006)"><circle r="4.0"></circle></g><g id="Mark-41" style="fill:rgb(86.2%,91.8%,94.9%);fill-opacity:1.0" transform="translate(333.32,465.207)"><circle r="4.0"></circle></g><g id="Mark-42" style="fill:rgb(80.8%,89.2%,93.8%);fill-opacity:1.0" transform="translate(418.362,435.809)"><circle r="4.0"></circle></g><g id="Mark-43" style="fill:rgb(78.5%,88.1%,93.1%);fill-opacity:1.0" transform="translate(245.945,426.009)"><circle r="4.0"></circle></g><g id="Mark-44" style="fill:rgb(83.9%,90.7%,94.5%);fill-opacity:1.0" transform="translate(199.391,445.608)"><circle r="4.0"></circle></g><g id="Mark-45" style="fill:rgb(99.2%,85.9%,78.1%);fill-opacity:1.0" transform="translate(346.503,396.611)"><circle r="4.0"></circle></g><g id="Mark-46" style="fill:rgb(96.9%,72.1%,60.4%);fill-opacity:1.0" transform="translate(454.257,357.413)"><circle r="4.0"></circle></g><g id="Mark-47" style="fill:rgb(99.0%,84.4%,76.2%);fill-opacity:1.0" transform="translate(365.117,367.213)"><circle r="4.0"></circle></g><g id="Mark-48" style="fill:rgb(98.3%,90.2%,85.4%);fill-opacity:1.0" transform="translate(214.6,352.514)"><circle r="4.0"></circle></g><g id="Mark-49" style="fill:rgb(97.9%,92.2%,88.9%);fill-opacity:1.0" transform="translate(183.968,374.562)"><circle r="4.0"></circle></g><g id="Mark-50" style="fill:rgb(97.4%,94.2%,92.3%);fill-opacity:1.0" transform="translate(417.533,318.216)"><circle r="4.0"></circle></g><g id="Mark-51" style="fill:rgb(97.8%,92.7%,89.7%);fill-opacity:1.0" transform="translate(414.201,308.416)"><circle r="4.0"></circle></g><g id="Mark-52" style="fill:rgb(97.7%,76.7%,66.3%);fill-opacity:1.0" transform="translate(472.623,265.952)"><circle r="4.0"></circle></g><g id="Mark-53" style="fill:rgb(99.2%,85.8%,77.9%);fill-opacity:1.0" transform="translate(449.222,256.153)"><circle r="4.0"></circle></g><g id="Mark-54" style="fill:rgb(89.3%,93.3%,95.5%);fill-opacity:1.0" transform="translate(458.508,213.689)"><circle r="4.0"></circle></g><g id="Mark-55" style="fill:rgb(86.8%,92.1%,95.0%);fill-opacity:1.0" transform="translate(447.718,223.488)"><circle r="4.0"></circle></g><g id="Mark-56" style="fill:rgb(91.0%,94.1%,95.8%);fill-opacity:1.0" transform="translate(375.389,239.821)"><circle r="4.0"></circle></g><g id="Mark-57" style="fill:rgb(85.6%,91.5%,94.8%);fill-opacity:1.0" transform="translate(315.965,262.686)"><circle r="4.0"></circle></g><g id="Mark-58" style="fill:rgb(82.5%,90.1%,94.2%);fill-opacity:1.0" transform="translate(298.416,187.557)"><circle r="4.0"></circle></g><g id="Mark-59" style="fill:rgb(71.6%,84.5%,91.2%);fill-opacity:1.0" transform="translate(342.351,161.425)"><circle r="4.0"></circle></g><g id="Mark-60" style="fill:rgb(75.9%,86.7%,92.4%);fill-opacity:1.0" transform="translate(295.71,174.491)"><circle r="4.0"></circle></g><g id="Mark-61" style="fill:rgb(77.5%,87.5%,92.8%);fill-opacity:1.0" transform="translate(292.626,218.588)"><circle r="4.0"></circle></g><g id="Mark-62" style="fill:rgb(87.3%,92.3%,95.1%);fill-opacity:1.0" transform="translate(206.828,263.502)"><circle r="4.0"></circle></g><g id="Mark-63" style="fill:rgb(14.2%,41.6%,68.3%);fill-opacity:1.0" transform="translate(412.653,135.293)"><circle r="4.0"></circle></g><g id="Mark-64" style="fill:rgb(87.5%,92.4%,95.1%);fill-opacity:1.0" transform="translate(206.298,199.398)"><circle r="4.0"></circle></g><g id="Mark-65" style="fill:rgb(87.9%,92.6%,95.2%);fill-opacity:1.0" transform="translate(138.754,286.98)"><circle r="4.0"></circle></g><g id="Mark-66" style="fill:rgb(82.8%,90.2%,94.3%);fill-opacity:1.0" transform="translate(133.142,366.294)"><circle r="4.0"></circle></g><g id="Mark-67" style="fill:rgb(97.8%,92.5%,89.4%);fill-opacity:1.0" transform="translate(81.1458,439.841)"><circle r="4.0"></circle></g><g id="Mark-68" style="fill:rgb(96.9%,96.9%,96.9%);fill-opacity:1.0" transform="translate(55.4921,277.768)"><circle r="4.0"></circle></g></g><g id="t0371109b382d484f89da6717410db573" class="toytree-Annotation-ColorScale" transform="translate(55.492090926727855,72.69462989292592)"><rect style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.75;fill:url(#t0371109b382d484f89da6717410db573-gradient-0)" x="0.0" y="0" width="426.74949531140413" height="12.0"></rect><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="0.0" y1="12.0" x2="0.0" y2="17.0"></line><g transform="translate(0.0,17.0)"><text x="-5.334" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-4</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="106.68737382785099" y1="12.0" x2="106.68737382785099" y2="17.0"></line><g transform="translate(106.68737382785099,17.0)"><text x="-5.334" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-2</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="213.374747655702" y1="12.0" x2="213.374747655702" y2="17.0"></line><g transform="translate(213.374747655702,17.0)"><text x="-3.3360000000000003" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="320.0621214835531" y1="12.0" x2="320.0621214835531" y2="17.0"></line><g transform="translate(320.0621214835531,17.0)"><text x="-3.3360000000000003" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="426.74949531140413" y1="12.0" x2="426.74949531140413" y2="17.0"></line><g transform="translate(426.74949531140413,17.0)"><text x="-3.3360000000000003" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(213.374747655702,-15.575)"><text x="-39.012" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Centered size</text></g></g><g id="t995500440dcf486281e46a95c838753b" class="toytree-Annotation-Legend" transform="translate(242.77683858242986,633.3346527677622)"><g transform="translate(5.0,7.199999999999999)" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,7.199999999999999)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">closed</text></g><g transform="translate(5.0,29.599999999999998)" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,29.599999999999998)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">open</text></g><g transform="translate(26.09,-15.2)"><text x="-20.334" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Habitat</text></g></g></g><g transform="translate(350.0,42.0)"><text x="-204.218" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Resource counts depend on size, habitat, and latent variation</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t21f08098e36a4b67af72d9c2e41f0446";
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
        })(modules["toyplot.coordinates.Axis"],"tb0dcadc166d547109d962bc37ce6fd8f",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.1793224053337392, "min": -3.038608769222236}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 600.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tf9aa6569607946909bfe586075bcbe0c",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 12.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 85.0, "min": 0.0}, "scale": "linear"}]);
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


<div class="toyplot" id="t6283717b62294b0483d64ecc2d38d832" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="600.0px" height="330.0px" viewBox="0 0 600.0 330.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tb63fcdbeae3748459f3c89ceaad950df"><g class="toyplot-coordinates-Cartesian" id="tccf26257757f4900a9138e1ae6674b32"><clipPath id="t6b009d9d327c48dfb8cb3b1676b5cf39"><rect x="40.0" y="40.0" width="520.0" height="250.0"></rect></clipPath><g clip-path="url(#t6b009d9d327c48dfb8cb3b1676b5cf39)"><g class="toyplot-mark-Plot" style="fill:none;stroke-dasharray:4,4" id="t43f380384f5143519015256de764fc1b"><g class="toyplot-Series"><path d="M 50.0 280.0 L 483.4583915670159 80.60913987917269" style="stroke:rgb(53.3%,53.3%,53.3%);stroke-dasharray:4,4;stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Point" id="t6e50dbfda8eb4c74b52fa348db61586f"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(93.20851069687103, 264.66666666666663)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(128.7007456912519, 249.33333333333334)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(134.54142699853918, 249.33333333333334)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(108.03354590279994, 280.0)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(450.1250582336825, 95.99999999999999)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(133.92943224661377, 264.66666666666663)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(78.27350025861236, 280.0)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(162.9151910833191, 203.33333333333334)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(94.0280005694668, 264.66666666666663)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(99.53765075189378, 234.0)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(81.75924695325077, 234.0)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(133.93504432484528, 249.33333333333334)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(124.8819290842786, 264.66666666666663)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(111.27201136070795, 249.33333333333334)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(70.4014893379141, 264.66666666666663)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(96.58174525432045, 249.33333333333334)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(168.28211466702632, 203.33333333333334)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(158.63519128075598, 249.33333333333334)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(122.19341016381692, 218.66666666666669)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(167.15399729610564, 157.33333333333331)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(215.3694418694266, 218.66666666666669)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(135.95110379799092, 234.0)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(266.01916385070973, 188.0)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(333.28149629704706, 203.33333333333334)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(171.704169268417, 218.66666666666669)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(97.42289386318026, 280.0)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(108.977587629634, 264.66666666666663)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(115.52766332737428, 264.66666666666663)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(97.51663318782255, 280.0)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(126.64396779299751, 249.33333333333334)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(94.13451044941328, 264.66666666666663)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(169.2865519459072, 203.33333333333334)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(70.20897174634824, 264.66666666666663)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(58.73010864113324, 264.66666666666663)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(175.2969929041704, 280.0)"><circle r="3.5"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="t031f470a66fc443190e1df0d204cd2c9" transform="translate(50.0,280.0)translate(0,10.0)"><line x1="0" y1="0" x2="433.4583915670159" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(166.66666666666666,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(333.3333333333333,6)"><text x="-5.56" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text></g><g transform="translate(500.0,6)"><text x="-5.56" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">15</text></g></g><g transform="translate(250.0,22)"><text x="-93.342" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Conditional expected count (mu)</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t4e77db90bac04ae49e54c36c3dc644be" transform="translate(50.0,280.0)rotate(-90.0)translate(0,-10.0)"><line x1="0" y1="0" x2="199.3908601208273" y2="0" style=""></line><g><g transform="translate(0.0,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(76.66666666666666,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(153.33333333333331,-6)"><text x="-5.56" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text></g><g transform="translate(230.0,-6)"><text x="-5.56" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">15</text></g></g><g transform="translate(115.0,-22)"><text x="-72.69" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Observed resource count</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(300.0,42.0)"><text x="-171.14999999999998" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Observation sampling around the conditional mean</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t6283717b62294b0483d64ecc2d38d832";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "tb63fcdbeae3748459f3c89ceaad950df";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t43f380384f5143519015256de764fc1b","data","plot data",["x", "y0"],[[0.0, 13.003751747010476], [0.0, 13.003751747010476]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t6e50dbfda8eb4c74b52fa348db61586f","data","point",["x", "y0"],[[1.2962553209061312, 2.3610223707375577, 2.536242809956175, 1.7410063770839985, 12.003751747010476, 2.517882967398413, 0.8482050077583709, 3.387455732499573, 1.320840017084004, 1.486129522556813, 0.9527774085975229, 2.518051329745359, 2.246457872528358, 1.8381603408212384, 0.612044680137423, 1.3974523576296134, 3.54846344001079, 3.2590557384226795, 2.1658023049145076, 3.5146199188831693, 4.961083256082798, 2.5785331139397276, 6.4805749155212915, 8.498444888911411, 3.6511250780525093, 1.422686815895408, 1.7693276288890196, 1.9658298998212282, 1.4254989956346764, 2.299319033789925, 1.3240353134823983, 3.5785965583772166, 0.6062691523904472, 0.2619032592339972, 3.7589097871251114], [1.0, 2.0, 2.0, 0.0, 12.0, 1.0, 0.0, 5.0, 1.0, 3.0, 3.0, 2.0, 1.0, 2.0, 1.0, 2.0, 5.0, 2.0, 4.0, 8.0, 4.0, 3.0, 6.0, 5.0, 4.0, 0.0, 1.0, 1.0, 0.0, 2.0, 1.0, 5.0, 1.0, 1.0, 0.0]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t031f470a66fc443190e1df0d204cd2c9",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 15.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 500.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t4e77db90bac04ae49e54c36c3dc644be",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 15.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 230.0, "min": 0.0}, "scale": "linear"}]);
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
    width=700, height=720,
    layout="r",
    scale_bar=True,
    tip_labels_style={"font-size": 10},
    label="Binary occurrence sampled from size-dependent probabilities",
)
occurrence_mark = tree.annotate.add_tip_markers(axes, color="occurrence", size=9)
occurrence_legend = tree.annotate.add_legend_from_annotation_marker(
    axes,
    occurrence_mark,
    label="Occurrence",
)
```


<div class="toyplot" id="t49f36d454446428aae0ce8e03b444808" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="700.0px" height="720.0px" viewBox="0 0 700.0 720.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t5693c14aa6b142ebbd08fa89f8e737eb"><g class="toyplot-coordinates-Cartesian" id="t905565ce26c9463db423a108413120ab"><clipPath id="t6a246af1e2f44d7e84668a7920365cac"><rect x="50.0" y="65.0138882383983" width="600.0" height="620.0"></rect></clipPath><g clip-path="url(#t6a246af1e2f44d7e84668a7920365cac)"></g><g class="toyplot-coordinates-Axis" id="ta49c21b5ad90448c89d81f633c4cba5d" transform="translate(50.0,685.0138882383983)"><line x1="0.9998759229021599" y1="0" x2="570.5536540705288" y2="0" style=""></line><g><line x1="0.9998759229022443" y1="0" x2="0.9998759229022443" y2="-5.0" style=""></line><line x1="95.92550561417332" y1="0" x2="95.92550561417332" y2="-5.0" style=""></line><line x1="190.8511353054444" y1="0" x2="190.8511353054444" y2="-5.0" style=""></line><line x1="285.7767649967155" y1="0" x2="285.7767649967155" y2="-5.0" style=""></line><line x1="380.70239468798655" y1="0" x2="380.70239468798655" y2="-5.0" style=""></line><line x1="475.6280243792576" y1="0" x2="475.6280243792576" y2="-5.0" style=""></line><line x1="570.5536540705288" y1="0" x2="570.5536540705288" y2="-5.0" style=""></line></g><g><g transform="translate(0.9998759229022443,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(95.92550561417332,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.5</text></g><g transform="translate(190.8511353054444,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(285.7767649967155,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(380.70239468798655,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(475.6280243792576,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(570.5536540705288,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t7710c64d820a4fc1848851dc5635f992"><clipPath id="tc1cfd934361942379a3f3df27631b4ec"><rect x="35.0" y="35.0" width="630.0" height="650.0"></rect></clipPath><g clip-path="url(#tc1cfd934361942379a3f3df27631b4ec)"><g class="toytree-mark-Toytree" id="t054f2cd2570d4727a5f94bbf6b857b23"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 527.2 652.2 L 527.2 664.0 L 620.6 664.0" id="36,0" style=""></path><path d="M 568.8 640.5 L 568.8 648.3 L 620.6 648.3" id="35,1" style=""></path><path d="M 568.8 640.5 L 568.8 632.6 L 620.6 632.6" id="35,2" style=""></path><path d="M 539.0 609.0 L 539.0 616.9 L 620.6 616.9" id="37,3" style=""></path><path d="M 539.0 609.0 L 539.0 601.2 L 620.6 601.2" id="37,4" style=""></path><path d="M 363.5 608.1 L 363.5 585.5 L 620.6 585.5" id="39,5" style=""></path><path d="M 546.4 561.9 L 546.4 569.8 L 620.6 569.8" id="40,6" style=""></path><path d="M 546.4 561.9 L 546.4 554.1 L 620.6 554.1" id="40,7" style=""></path><path d="M 421.8 550.1 L 421.8 538.4 L 620.6 538.4" id="41,8" style=""></path><path d="M 535.3 514.8 L 535.3 522.7 L 620.6 522.7" id="42,9" style=""></path><path d="M 535.3 514.8 L 535.3 507.0 L 620.6 507.0" id="42,10" style=""></path><path d="M 305.2 503.0 L 305.2 491.2 L 620.6 491.2" id="43,11" style=""></path><path d="M 439.4 467.7 L 439.4 475.5 L 620.6 475.5" id="45,12" style=""></path><path d="M 439.4 467.7 L 439.4 459.8 L 620.6 459.8" id="45,13" style=""></path><path d="M 464.2 432.4 L 464.2 444.1 L 620.6 444.1" id="47,14" style=""></path><path d="M 583.2 420.6 L 583.2 428.4 L 620.6 428.4" id="46,15" style=""></path><path d="M 583.2 420.6 L 583.2 412.7 L 620.6 412.7" id="46,16" style=""></path><path d="M 263.4 414.7 L 263.4 397.0 L 620.6 397.0" id="48,17" style=""></path><path d="M 534.2 373.5 L 534.2 381.3 L 620.6 381.3" id="50,18" style=""></path><path d="M 534.2 373.5 L 534.2 365.6 L 620.6 365.6" id="50,19" style=""></path><path d="M 529.7 361.7 L 529.7 349.9 L 620.6 349.9" id="51,20" style=""></path><path d="M 398.6 306.7 L 398.6 334.2 L 620.6 334.2" id="57,21" style=""></path><path d="M 607.7 310.6 L 607.7 318.5 L 620.6 318.5" id="52,22" style=""></path><path d="M 607.7 310.6 L 607.7 302.8 L 620.6 302.8" id="52,23" style=""></path><path d="M 576.5 298.9 L 576.5 287.1 L 620.6 287.1" id="53,24" style=""></path><path d="M 574.5 259.6 L 574.5 271.4 L 620.6 271.4" id="55,25" style=""></path><path d="M 588.9 247.8 L 588.9 255.7 L 620.6 255.7" id="54,26" style=""></path><path d="M 588.9 247.8 L 588.9 240.0 L 620.6 240.0" id="54,27" style=""></path><path d="M 375.2 216.4 L 375.2 224.2 L 620.6 224.2" id="58,28" style=""></path><path d="M 375.2 216.4 L 375.2 208.5 L 620.6 208.5" id="58,29" style=""></path><path d="M 433.9 185.0 L 433.9 192.8 L 620.6 192.8" id="59,30" style=""></path><path d="M 433.9 185.0 L 433.9 177.1 L 620.6 177.1" id="59,31" style=""></path><path d="M 527.7 153.6 L 527.7 161.4 L 620.6 161.4" id="63,32" style=""></path><path d="M 527.7 153.6 L 527.7 145.7 L 620.6 145.7" id="63,33" style=""></path><path d="M 51.0 324.8 L 51.0 130.0 L 620.6 130.0" id="68,34" style=""></path><path d="M 527.2 652.2 L 527.2 640.5 L 568.8 640.5" id="36,35" style=""></path><path d="M 503.8 630.6 L 503.8 652.2 L 527.2 652.2" id="38,36" style=""></path><path d="M 503.8 630.6 L 503.8 609.0 L 539.0 609.0" id="38,37" style=""></path><path d="M 363.5 608.1 L 363.5 630.6 L 503.8 630.6" id="39,38" style=""></path><path d="M 85.2 519.7 L 85.2 608.1 L 363.5 608.1" id="67,39" style=""></path><path d="M 421.8 550.1 L 421.8 561.9 L 546.4 561.9" id="41,40" style=""></path><path d="M 243.1 526.6 L 243.1 550.1 L 421.8 550.1" id="44,41" style=""></path><path d="M 305.2 503.0 L 305.2 514.8 L 535.3 514.8" id="43,42" style=""></path><path d="M 243.1 526.6 L 243.1 503.0 L 305.2 503.0" id="44,43" style=""></path><path d="M 154.6 431.2 L 154.6 526.6 L 243.1 526.6" id="66,44" style=""></path><path d="M 222.5 441.2 L 222.5 467.7 L 439.4 467.7" id="49,45" style=""></path><path d="M 464.2 432.4 L 464.2 420.6 L 583.2 420.6" id="47,46" style=""></path><path d="M 263.4 414.7 L 263.4 432.4 L 464.2 432.4" id="48,47" style=""></path><path d="M 222.5 441.2 L 222.5 414.7 L 263.4 414.7" id="49,48" style=""></path><path d="M 162.1 335.9 L 162.1 441.2 L 222.5 441.2" id="65,49" style=""></path><path d="M 529.7 361.7 L 529.7 373.5 L 534.2 373.5" id="51,50" style=""></path><path d="M 253.0 307.7 L 253.0 361.7 L 529.7 361.7" id="62,51" style=""></path><path d="M 576.5 298.9 L 576.5 310.6 L 607.7 310.6" id="53,52" style=""></path><path d="M 477.9 279.2 L 477.9 298.9 L 576.5 298.9" id="56,53" style=""></path><path d="M 574.5 259.6 L 574.5 247.8 L 588.9 247.8" id="55,54" style=""></path><path d="M 477.9 279.2 L 477.9 259.6 L 574.5 259.6" id="56,55" style=""></path><path d="M 398.6 306.7 L 398.6 279.2 L 477.9 279.2" id="57,56" style=""></path><path d="M 367.5 253.7 L 367.5 306.7 L 398.6 306.7" id="61,57" style=""></path><path d="M 371.6 200.7 L 371.6 216.4 L 375.2 216.4" id="60,58" style=""></path><path d="M 371.6 200.7 L 371.6 185.0 L 433.9 185.0" id="60,59" style=""></path><path d="M 367.5 253.7 L 367.5 200.7 L 371.6 200.7" id="61,60" style=""></path><path d="M 253.0 307.7 L 253.0 253.7 L 367.5 253.7" id="62,61" style=""></path><path d="M 252.3 230.6 L 252.3 307.7 L 253.0 307.7" id="64,62" style=""></path><path d="M 252.3 230.6 L 252.3 153.6 L 527.7 153.6" id="64,63" style=""></path><path d="M 162.1 335.9 L 162.1 230.6 L 252.3 230.6" id="65,64" style=""></path><path d="M 154.6 431.2 L 154.6 335.9 L 162.1 335.9" id="66,65" style=""></path><path d="M 85.2 519.7 L 85.2 431.2 L 154.6 431.2" id="67,66" style=""></path><path d="M 51.0 324.8 L 51.0 519.7 L 85.2 519.7" id="68,67" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(620.554,664.014)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(620.554,648.308)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(620.554,632.602)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(620.554,616.896)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(620.554,601.19)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(620.554,585.485)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(620.554,569.779)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(620.554,554.073)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(620.554,538.367)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(620.554,522.661)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(620.554,506.955)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(620.554,491.249)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r34</text></g><g class="toytree-TipLabel" transform="translate(620.554,475.543)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(620.554,459.838)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r33</text></g><g class="toytree-TipLabel" transform="translate(620.554,444.132)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r32</text></g><g class="toytree-TipLabel" transform="translate(620.554,428.426)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(620.554,412.72)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(620.554,397.014)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(620.554,381.308)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(620.554,365.602)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r30</text></g><g class="toytree-TipLabel" transform="translate(620.554,349.897)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(620.554,334.191)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(620.554,318.485)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r28</text></g><g class="toytree-TipLabel" transform="translate(620.554,302.779)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(620.554,287.073)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(620.554,271.367)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(620.554,255.661)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(620.554,239.955)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r29</text></g><g class="toytree-TipLabel" transform="translate(620.554,224.25)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(620.554,208.544)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(620.554,192.838)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(620.554,177.132)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r31</text></g><g class="toytree-TipLabel" transform="translate(620.554,161.426)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(620.554,145.72)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(620.554,130.014)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g></g></g><g class="toytree-Annotation-Markers" id="tf1c5526bc716411b9ebe8555be191d79" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Mark-0" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(620.554,664.014)"><circle r="4.5"></circle></g><g id="Mark-1" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(620.554,648.308)"><circle r="4.5"></circle></g><g id="Mark-2" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(620.554,632.602)"><circle r="4.5"></circle></g><g id="Mark-3" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(620.554,616.896)"><circle r="4.5"></circle></g><g id="Mark-4" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(620.554,601.19)"><circle r="4.5"></circle></g><g id="Mark-5" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(620.554,585.485)"><circle r="4.5"></circle></g><g id="Mark-6" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(620.554,569.779)"><circle r="4.5"></circle></g><g id="Mark-7" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(620.554,554.073)"><circle r="4.5"></circle></g><g id="Mark-8" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(620.554,538.367)"><circle r="4.5"></circle></g><g id="Mark-9" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(620.554,522.661)"><circle r="4.5"></circle></g><g id="Mark-10" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(620.554,506.955)"><circle r="4.5"></circle></g><g id="Mark-11" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(620.554,491.249)"><circle r="4.5"></circle></g><g id="Mark-12" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(620.554,475.543)"><circle r="4.5"></circle></g><g id="Mark-13" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(620.554,459.838)"><circle r="4.5"></circle></g><g id="Mark-14" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(620.554,444.132)"><circle r="4.5"></circle></g><g id="Mark-15" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(620.554,428.426)"><circle r="4.5"></circle></g><g id="Mark-16" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(620.554,412.72)"><circle r="4.5"></circle></g><g id="Mark-17" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(620.554,397.014)"><circle r="4.5"></circle></g><g id="Mark-18" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(620.554,381.308)"><circle r="4.5"></circle></g><g id="Mark-19" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(620.554,365.602)"><circle r="4.5"></circle></g><g id="Mark-20" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(620.554,349.897)"><circle r="4.5"></circle></g><g id="Mark-21" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(620.554,334.191)"><circle r="4.5"></circle></g><g id="Mark-22" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(620.554,318.485)"><circle r="4.5"></circle></g><g id="Mark-23" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(620.554,302.779)"><circle r="4.5"></circle></g><g id="Mark-24" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(620.554,287.073)"><circle r="4.5"></circle></g><g id="Mark-25" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(620.554,271.367)"><circle r="4.5"></circle></g><g id="Mark-26" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(620.554,255.661)"><circle r="4.5"></circle></g><g id="Mark-27" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(620.554,239.955)"><circle r="4.5"></circle></g><g id="Mark-28" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(620.554,224.25)"><circle r="4.5"></circle></g><g id="Mark-29" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(620.554,208.544)"><circle r="4.5"></circle></g><g id="Mark-30" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(620.554,192.838)"><circle r="4.5"></circle></g><g id="Mark-31" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(620.554,177.132)"><circle r="4.5"></circle></g><g id="Mark-32" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(620.554,161.426)"><circle r="4.5"></circle></g><g id="Mark-33" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(620.554,145.72)"><circle r="4.5"></circle></g><g id="Mark-34" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(620.554,130.014)"><circle r="4.5"></circle></g></g><g id="t350caeae67e24451807791c7ea234b85" class="toytree-Annotation-Legend" transform="translate(307.1417649967155,72.2143605467421)"><g transform="translate(5.0,7.199999999999999)" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,7.199999999999999)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">absent</text></g><g transform="translate(5.0,29.599999999999998)" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,29.599999999999998)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">present</text></g><g transform="translate(28.635,-15.2)"><text x="-33.348" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Occurrence</text></g></g></g><g transform="translate(350.0,42.0)"><text x="-205.779" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Binary occurrence sampled from size-dependent probabilities</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t5693c14aa6b142ebbd08fa89f8e737eb";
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
        })(modules["toyplot.coordinates.Axis"],"ta49c21b5ad90448c89d81f633c4cba5d",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.15510218907812556, "min": -3.0052666278125}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 600.0, "min": 0.0}, "scale": "linear"}]);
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


<div class="toyplot" id="t5b5496500d3d4d6b8737c3d2d11f60cb" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="600.0px" height="320.0px" viewBox="0 0 600.0 320.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="taf81be686e504676a7e97df2066a4e1c"><g class="toyplot-coordinates-Cartesian" id="td8d55439d31e466a956b74a8ecdd9a82"><clipPath id="t301f9a01e1fc4f4fad7f1e1251aabfec"><rect x="40.0" y="40.0" width="520.0" height="240.0"></rect></clipPath><g clip-path="url(#t301f9a01e1fc4f4fad7f1e1251aabfec)"><g class="toyplot-mark-Plot" style="fill:none" id="t0316f1afa9bd403aad83fe345ab4a38e"><g class="toyplot-Series"><path d="M 77.20181864393763 251.6502365289938 L 107.88807956004673 248.8838390352184 L 205.88480187112987 233.34770762475722 L 268.14024937542564 215.8863849505257 L 273.7137504725511 213.97983818993464 L 280.6774742585598 211.51763283654898 L 297.0875022582133 205.36978424930956 L 316.10000351134266 197.668543387967 L 321.27657122290395 195.47155331318234 L 323.6802267146535 194.43774875789492 L 348.1613751179571 183.46458997208336 L 352.1976242111935 181.58737114395552 L 355.83521346936186 179.88173990595894 L 358.7162960616826 178.52217200338328 L 378.6861205810046 168.93000077065506 L 388.7777881179193 164.00709714331617 L 391.945604954293 162.4566161801371 L 392.57371985245226 162.14902253434394 L 396.03443782465723 160.45370436558608 L 396.5176241249521 160.21696062741432 L 396.6050783254404 160.1741109080841 L 417.8650409819241 149.79304873139853 L 444.57372178035894 137.08515182020153 L 448.95816243634135 135.05999276697753 L 454.2606824352634 132.63974800541683 L 457.17431201651965 131.32425316599253 L 457.91266409472166 130.99257704185774 L 470.35597542555877 125.51244850779898 L 473.6291685193002 124.10732651447657 L 476.0305795837288 123.08664797107936 L 478.45496191879147 122.06516094194434 L 484.7639258581755 119.45029702257355 L 488.80457060680914 117.8094249440772 L 512.0403703603505 108.91667970187169 L 546.7134187989152 97.46495411979598" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Point" id="t1c060630dd254a8ab01f1e3bcdd53569"><g class="toyplot-Series"><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(448.95816243634135, 60.000000000000014)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(488.80457060680914, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(457.17431201651965, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(473.6291685193002, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(546.7134187989152, 60.000000000000014)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(454.2606824352634, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(280.6774742585598, 60.000000000000014)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(316.10000351134266, 60.000000000000014)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(378.6861205810046, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(268.14024937542564, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(323.6802267146535, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(396.5176241249521, 60.000000000000014)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(444.57372178035894, 60.000000000000014)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(512.0403703603505, 60.000000000000014)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(358.7162960616826, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(470.35597542555877, 60.000000000000014)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(484.7639258581755, 60.000000000000014)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(457.91266409472166, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(396.03443782465723, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(388.7777881179193, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(417.8650409819241, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(355.83521346936186, 60.000000000000014)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(476.0305795837288, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(478.45496191879147, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(396.6050783254404, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(321.27657122290395, 60.000000000000014)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(352.1976242111935, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(348.1613751179571, 60.000000000000014)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(205.88480187112987, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(297.0875022582133, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(273.7137504725511, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(391.945604954293, 60.000000000000014)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(107.88807956004673, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(77.20181864393763, 260.0)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(392.57371985245226, 260.0)"><circle r="3.5"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="t0b344b27bcc74e6ba478a167327ef59d" transform="translate(50.0,270.0)translate(0,10.0)"><line x1="27.201818643937628" y1="0" x2="496.7134187989152" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-4</text></g><g transform="translate(163.27549611563543,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-2</text></g><g transform="translate(326.55099223127087,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(489.8264883469063,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g><g transform="translate(250.0,22)"><text x="-39.012" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Centered size</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="tc3e049835ec34fada2ab3af0d18eaa64" transform="translate(50.0,270.0)rotate(-90.0)translate(0,-10.0)"><line x1="10.0" y1="0" x2="209.99999999999997" y2="0" style=""></line><g><g transform="translate(10.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.0</text></g><g transform="translate(110.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(209.99999999999997,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.0</text></g></g><g transform="translate(110.0,-22)"><text x="-80.364" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Probability / observed 0 or 1</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(300.0,42.0)"><text x="-213.94100000000003" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">A logit link changes odds, with probabilities bounded by 0 and 1</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t5b5496500d3d4d6b8737c3d2d11f60cb";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "taf81be686e504676a7e97df2066a4e1c";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t0316f1afa9bd403aad83fe345ab4a38e","data","plot data",["x", "y0"],[[-3.6667985179518587, -3.2909152819961536, -2.0905303541600793, -1.3279487177802394, -1.2596775903946797, -1.1743772979236424, -0.973367000725935, -0.7404783958165463, -0.677069398940552, -0.647626456809821, -0.3477511052020641, -0.2983101396039213, -0.2537524522018611, -0.21846139309180024, 0.026153689935464963, 0.14976890197888723, 0.1885722363644735, 0.19626616366039065, 0.23865731303107163, 0.24457597580399115, 0.24564722289947005, 0.5060655117702862, 0.8332264322248675, 0.8869324782671618, 0.9518842943702555, 0.9875740292119459, 0.9966182776848347, 1.149039328324601, 1.1891334413006631, 1.2185488909126236, 1.2482457210278497, 1.3255257059548702, 1.3750205149710608, 1.659641297713442, 2.0843596328395955], [0.0417488173550311, 0.05558080482390802, 0.13326146187621393, 0.2205680752473716, 0.23010080905032673, 0.24241183581725512, 0.2731510787534523, 0.31165728306016505, 0.3226422334340883, 0.3278112562105254, 0.3826770501395832, 0.3920631442802225, 0.4005913004702053, 0.4073891399830837, 0.45534999614672467, 0.47996451428341924, 0.4877169190993145, 0.48925488732828026, 0.4977314781720696, 0.49891519686292835, 0.4991294454595796, 0.5510347563430072, 0.6145742408989923, 0.6247000361651124, 0.6368012599729159, 0.6433787341700374, 0.6450371147907114, 0.6724377574610051, 0.6794633674276171, 0.6845667601446033, 0.6896741952902783, 0.7027485148871323, 0.710952875279614, 0.7554166014906415, 0.8126752294010201]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t1c060630dd254a8ab01f1e3bcdd53569","data","point",["x", "y0"],[[0.8869324782671618, 1.3750205149710608, 0.9875740292119459, 1.1891334413006631, 2.0843596328395955, 0.9518842943702555, -1.1743772979236424, -0.7404783958165463, 0.026153689935464963, -1.3279487177802394, -0.647626456809821, 0.24457597580399115, 0.8332264322248675, 1.659641297713442, -0.21846139309180024, 1.149039328324601, 1.3255257059548702, 0.9966182776848347, 0.23865731303107163, 0.14976890197888723, 0.5060655117702862, -0.2537524522018611, 1.2185488909126236, 1.2482457210278497, 0.24564722289947005, -0.677069398940552, -0.2983101396039213, -0.3477511052020641, -2.0905303541600793, -0.973367000725935, -1.2596775903946797, 0.1885722363644735, -3.2909152819961536, -3.6667985179518587, 0.19626616366039065], [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t0b344b27bcc74e6ba478a167327ef59d",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.124617739895135, "min": -4.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 500.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tc3e049835ec34fada2ab3af0d18eaa64",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.05, "min": -0.05}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 220.0, "min": 0.0}, "scale": "linear"}]);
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


<div class="toyplot" id="tdc5f0451b1b24bc0a022493e73207296" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="600.0px" height="340.0px" viewBox="0 0 600.0 340.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t51a5491613cb4f8cbd472c7fc5a57dd8"><g class="toyplot-coordinates-Cartesian" id="t0e68ca07dab149f2b2900e03554c3fd0"><clipPath id="tfbe009f5746d4dd2acfdc12498218b98"><rect x="50.0" y="30.0" width="370.0" height="265.0"></rect></clipPath><g clip-path="url(#tfbe009f5746d4dd2acfdc12498218b98)"><g class="toyplot-mark-Point" id="t2f2941e35bd240468709903ebd6249d9"><g class="toyplot-Series"><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(274.8638681993507, 223.68094701240136)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(321.18784761409023, 281.68545659526495)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(283.6900250604905, 262.3506200676438)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(302.4717094809397, 262.3506200676438)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(406.8788273540515, 243.01578354002254)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(280.5193360470542, 262.3506200676438)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(154.20570533601685, 272.01803833145436)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(172.06065719502226, 262.3506200676438)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(212.27576813324328, 243.01578354002254)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(148.5929406681846, 262.3506200676438)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(176.30093306339867, 262.3506200676438)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(226.17842415613853, 243.01578354002254)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(270.2972987766782, 214.01352874859072)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(352.68243574783185, 233.34836527621198)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(198.0819166390429, 262.3506200676438)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(298.61405080024105, 233.34836527621198)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(316.0677217289893, 185.01127395715898)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(284.5007338937415, 243.01578354002254)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(225.78546787373614, 223.68094701240136)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(219.99446580374436, 185.01127395715898)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(244.50155097717206, 223.68094701240136)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(196.14638732360493, 223.68094701240136)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(305.3415254989101, 243.01578354002254)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(308.27324985094054, 223.68094701240136)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(226.24964667611576, 214.01352874859072)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(174.93927041625807, 252.68320180383313)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(193.7413364236975, 252.68320180383313)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(191.12239802330052, 262.3506200676438)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(125.30179493693853, 281.68545659526495)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(162.09307169400753, 272.01803833145436)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(151.04561357032745, 252.68320180383313)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(222.49716568240683, 243.01578354002254)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(100.40144502685916, 272.01803833145436)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(94.76156275920289, 272.01803833145436)"><circle r="3.5"></circle></g><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(222.9980325651766, 243.01578354002254)"><circle r="3.5"></circle></g></g></g><g class="toyplot-mark-Point" id="t58dff345fff64210aa854b20c69bc9c6"><g class="toyplot-Series"><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(274.8638681993507, 252.68320180383313)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(321.18784761409023, 243.01578354002254)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(283.6900250604905, 243.01578354002254)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(302.4717094809397, 252.68320180383313)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(406.8788273540515, 49.66741826381062)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(280.5193360470542, 262.3506200676438)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(154.20570533601685, 262.3506200676438)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(172.06065719502226, 272.01803833145436)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(212.27576813324328, 262.3506200676438)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(148.5929406681846, 243.01578354002254)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(176.30093306339867, 281.68545659526495)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(226.17842415613853, 281.68545659526495)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(270.2972987766782, 281.68545659526495)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(352.68243574783185, 281.68545659526495)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(198.0819166390429, 272.01803833145436)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(298.61405080024105, 272.01803833145436)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(316.0677217289893, 252.68320180383313)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(284.5007338937415, 281.68545659526495)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(225.78546787373614, 252.68320180383313)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(219.99446580374436, 252.68320180383313)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(244.50155097717206, 281.68545659526495)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(196.14638732360493, 252.68320180383313)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(305.3415254989101, 272.01803833145436)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(308.27324985094054, 194.67869222096957)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(226.24964667611576, 252.68320180383313)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(174.93927041625807, 272.01803833145436)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(193.7413364236975, 194.67869222096957)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(191.12239802330052, 281.68545659526495)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(125.30179493693853, 252.68320180383313)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(162.09307169400753, 272.01803833145436)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(151.04561357032745, 281.68545659526495)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(222.49716568240683, 262.3506200676438)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(100.40144502685916, 272.01803833145436)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(94.76156275920289, 281.68545659526495)"><circle r="3.5"></circle></g><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(222.9980325651766, 272.01803833145436)"><circle r="3.5"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="tcf71657cdf0c4112a485c2328125c618" transform="translate(60.0,285.0)translate(0,10.0)"><line x1="34.761562759202896" y1="0" x2="346.87882735405157" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(113.46817453073884,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(226.93634906147767,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(340.40452359221655,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">8</text></g></g><g transform="translate(175.0,22)"><text x="-76.02" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Conditional expected sites</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t3b93598a30f7459592b66cdd349e3b6b" transform="translate(60.0,285.0)rotate(-90.0)translate(0,-10.0)"><line x1="3.3145434047350624" y1="0" x2="235.33258173618938" y2="0" style=""></line><g><g transform="translate(3.3145434047350624,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(51.65163472378805,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(99.98872604284105,-6)"><text x="-5.56" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text></g><g transform="translate(148.32581736189405,-6)"><text x="-5.56" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">15</text></g><g transform="translate(196.662908680947,-6)"><text x="-5.56" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">20</text></g><g transform="translate(245.0,-6)"><text x="-5.56" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">25</text></g></g><g transform="translate(122.5,-22)"><text x="-43.02" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Observed sites</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(235.0,32.0)"><text x="-158.711" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Extra variation with negative-binomial sampling</text></g></g><g class="toyplot-coordinates-Table" id="t57056fc131a745b6a0db393c0886bf2a"><g transform="translate(502.5,108.75)"><g style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:1;stroke:rgb(26.7%,46.7%,66.7%);stroke-opacity:1.0" transform="translate(-5.55, -4.440892098500626e-16)"><circle r="5.55"></circle></g></g><g transform="translate(512.5,108.75)"><text x="0" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">poisson</text></g><g transform="translate(502.5,146.25)"><g style="fill:rgb(80%,40%,46.7%);fill-opacity:1.0;opacity:1;stroke:rgb(80%,40%,46.7%);stroke-opacity:1.0" transform="translate(-5.55, -4.440892098500626e-16)"><circle r="5.55"></circle></g></g><g transform="translate(512.5,146.25)"><text x="0" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">NB: alpha 0.7</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "tdc5f0451b1b24bc0a022493e73207296";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t51a5491613cb4f8cbd472c7fc5a57dd8";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t2f2941e35bd240468709903ebd6249d9","data","point",["x", "y0"],[[4.734011741352713, 5.7546498984024295, 4.928475010406822, 5.342284532286483, 7.642645807703575, 4.858616456972146, 2.0755975348509783, 2.468988719930995, 3.355032562280081, 1.9519336817255424, 2.5624130630543553, 3.6613443558819294, 4.633398299707996, 6.4485578656362215, 3.0423049725197644, 5.257290244314273, 5.6418401632878075, 4.946337041690126, 3.6526865034923164, 3.525095615255567, 4.06505065716004, 2.9996602105976966, 5.405514068450232, 5.470107606773973, 3.662913573864675, 2.5324120814405253, 2.9466706628709045, 2.8889686153314096, 1.4387689589394093, 2.249376799182361, 2.005972466439542, 3.580236624816456, 0.8901492685932457, 0.7658879439755569, 3.591272029343787], [6.0, 0.0, 2.0, 2.0, 4.0, 2.0, 1.0, 2.0, 4.0, 2.0, 2.0, 4.0, 7.0, 5.0, 2.0, 5.0, 10.0, 4.0, 6.0, 10.0, 6.0, 6.0, 4.0, 6.0, 7.0, 3.0, 3.0, 2.0, 0.0, 1.0, 3.0, 4.0, 1.0, 1.0, 4.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t58dff345fff64210aa854b20c69bc9c6","data","point",["x", "y0"],[[4.734011741352713, 5.7546498984024295, 4.928475010406822, 5.342284532286483, 7.642645807703575, 4.858616456972146, 2.0755975348509783, 2.468988719930995, 3.355032562280081, 1.9519336817255424, 2.5624130630543553, 3.6613443558819294, 4.633398299707996, 6.4485578656362215, 3.0423049725197644, 5.257290244314273, 5.6418401632878075, 4.946337041690126, 3.6526865034923164, 3.525095615255567, 4.06505065716004, 2.9996602105976966, 5.405514068450232, 5.470107606773973, 3.662913573864675, 2.5324120814405253, 2.9466706628709045, 2.8889686153314096, 1.4387689589394093, 2.249376799182361, 2.005972466439542, 3.580236624816456, 0.8901492685932457, 0.7658879439755569, 3.591272029343787], [3.0, 4.0, 4.0, 3.0, 24.0, 2.0, 2.0, 1.0, 2.0, 4.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 3.0, 0.0, 3.0, 3.0, 0.0, 3.0, 1.0, 9.0, 3.0, 1.0, 9.0, 0.0, 3.0, 1.0, 0.0, 2.0, 1.0, 0.0, 1.0]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tcf71657cdf0c4112a485c2328125c618",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 7.711413386340855, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 350.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t3b93598a30f7459592b66cdd349e3b6b",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 25.0, "min": -0.34285714285714286}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 245.0, "min": 0.0}, "scale": "linear"}]);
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
    height=720,
    layout="r",
    scale_bar=True,
    tip_labels_style={"font-size": 10},
    label="Positive durations sampled under a Gamma/log model",
)
duration_mark = tree.annotate.add_tip_bars(axes, data="duration", depth=80, color="darkcyan")
duration_scale = tree.annotate.add_axes_scale_bar_to_mark(axes, duration_mark, label="Duration (days)")
```


<div class="toyplot" id="t56bb6e451c3045d6837bbb07a2532e09" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="600.0px" height="720.0px" viewBox="0 0 600.0 720.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t80a944a2ec6e4083b404ff806d5b46c9"><g class="toyplot-coordinates-Cartesian" id="t394d9520ee3147ecbe7e0548a2a60a0e"><clipPath id="tbbf2322c7b65490d854df82d0edd4963"><rect x="50.0" y="65.0" width="500.0" height="620.0"></rect></clipPath><g clip-path="url(#tbbf2322c7b65490d854df82d0edd4963)"></g><g class="toyplot-coordinates-Axis" id="t85111eb9a2d04d218b16c2223f95f061" transform="translate(50.0,685.0)"><line x1="0.9974414218921315" y1="0" x2="380.8556221549871" y2="0" style=""></line><g><line x1="0.9974414218921875" y1="0" x2="0.9974414218921875" y2="-5.0" style=""></line><line x1="127.61683499959048" y1="0" x2="127.61683499959048" y2="-5.0" style=""></line><line x1="254.23622857728878" y1="0" x2="254.23622857728878" y2="-5.0" style=""></line><line x1="380.8556221549871" y1="0" x2="380.8556221549871" y2="-5.0" style=""></line></g><g><g transform="translate(0.9974414218921875,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(127.61683499959048,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(254.23622857728878,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(380.8556221549871,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tbba1243cf80b4b08b32b71251fc557db"><clipPath id="t47fb04e8c0e040c0b2288965596841e3"><rect x="470.3056221549871" y="64.99999999999997" width="80.0" height="620.0"></rect></clipPath><g clip-path="url(#t47fb04e8c0e040c0b2288965596841e3)"></g><g class="toyplot-coordinates-Axis" id="t2428173fe95144cd9920a1af616929d4" transform="translate(470.3056221549871,685.0)"><line x1="0" y1="0" x2="80.0" y2="0" style=""></line><g><line x1="0.0" y1="0" x2="0.0" y2="-5.0" style=""></line><line x1="25.860164012052543" y1="0" x2="25.860164012052543" y2="-5.0" style=""></line><line x1="51.720328024105086" y1="0" x2="51.720328024105086" y2="-5.0" style=""></line><line x1="77.58049203615764" y1="0" x2="77.58049203615764" y2="-5.0" style=""></line></g><g><g transform="translate(0.0,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(25.860164012052543,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(51.720328024105086,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">6</text></g><g transform="translate(77.58049203615764,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">9</text></g></g><g transform="translate(40.0,22)"><text x="-44.004" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Duration (days)</text></g></g></g><g class="toyplot-coordinates-Cartesian" id="t66b24dc271374f65b15615737e20c613"><clipPath id="t116241b7155444c3a9012f7d52981a5e"><rect x="35.0" y="35.0" width="530.0" height="650.0"></rect></clipPath><g clip-path="url(#t116241b7155444c3a9012f7d52981a5e)"><g class="toytree-Annotation-TipBars" id="t95ba6d545387426788f878df652697bc" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipBar-0" d="M 470.30562 655.74713 L 487.97519 655.74713 L 487.97519 670 L 470.30562 670 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r19: 2.04982070036</title></path><path id="TipBar-1" d="M 470.30562 637.93103 L 477.47546 637.93103 L 477.47546 652.18391 L 470.30562 652.18391 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r16: 0.831762891178</title></path><path id="TipBar-2" d="M 470.30562 620.11494 L 471.65488 620.11494 L 471.65488 634.36782 L 470.30562 634.36782 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r0: 0.156525375362</title></path><path id="TipBar-3" d="M 470.30562 602.29885 L 475.27588 602.29885 L 475.27588 616.55172 L 470.30562 616.55172 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r21: 0.576592007248</title></path><path id="TipBar-4" d="M 470.30562 584.48276 L 477.45306 584.48276 L 477.45306 598.73563 L 470.30562 598.73563 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r22: 0.829163686137</title></path><path id="TipBar-5" d="M 470.30562 566.66667 L 491.15306 566.66667 L 491.15306 580.91954 L 470.30562 580.91954 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r1: 2.41848077594</title></path><path id="TipBar-6" d="M 470.30562 548.85057 L 490.0339 548.85057 L 490.0339 563.10345 L 470.30562 563.10345 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r14: 2.28864925682</title></path><path id="TipBar-7" d="M 470.30562 531.03448 L 494.61329 531.03448 L 494.61329 545.28736 L 470.30562 545.28736 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r12: 2.81989774244</title></path><path id="TipBar-8" d="M 470.30562 513.21839 L 484.16998 513.21839 L 484.16998 527.47126 L 470.30562 527.47126 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r23: 1.60838371688</title></path><path id="TipBar-9" d="M 470.30562 495.4023 L 491.12545 495.4023 L 491.12545 509.65517 L 470.30562 509.65517 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r9: 2.41527751774</title></path><path id="TipBar-10" d="M 470.30562 477.58621 L 475.06621 477.58621 L 475.06621 491.83908 L 470.30562 491.83908 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r7: 0.55226911775</title></path><path id="TipBar-11" d="M 470.30562 459.77011 L 480.59092 459.77011 L 480.59092 474.02299 L 470.30562 474.02299 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r34: 1.19318288731</title></path><path id="TipBar-12" d="M 470.30562 441.95402 L 521.58177 441.95402 L 521.58177 456.2069 L 470.30562 456.2069 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r27: 5.94847166615</title></path><path id="TipBar-13" d="M 470.30562 424.13793 L 477.57213 424.13793 L 477.57213 438.3908 L 470.30562 438.3908 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r33: 0.842976648633</title></path><path id="TipBar-14" d="M 470.30562 406.32184 L 550.30562 406.32184 L 550.30562 420.57471 L 470.30562 420.57471 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r32: 9.28068359845</title></path><path id="TipBar-15" d="M 470.30562 388.50575 L 475.58532 388.50575 L 475.58532 402.75862 L 470.30562 402.75862 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r6: 0.612489622173</title></path><path id="TipBar-16" d="M 470.30562 370.68966 L 485.11411 370.68966 L 485.11411 384.94253 L 470.30562 384.94253 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r26: 1.71791109956</title></path><path id="TipBar-17" d="M 470.30562 352.87356 L 474.9865 352.87356 L 474.9865 367.12644 L 470.30562 367.12644 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r13: 0.543021518382</title></path><path id="TipBar-18" d="M 470.30562 335.05747 L 480.20286 335.05747 L 480.20286 349.31034 L 470.30562 349.31034 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r24: 1.148164525</title></path><path id="TipBar-19" d="M 470.30562 317.24138 L 478.50044 317.24138 L 478.50044 331.49425 L 470.30562 331.49425 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r30: 0.950668585184</title></path><path id="TipBar-20" d="M 470.30562 299.42529 L 477.94798 299.42529 L 477.94798 313.67816 L 470.30562 313.67816 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r8: 0.886578694211</title></path><path id="TipBar-21" d="M 470.30562 281.6092 L 479.24043 281.6092 L 479.24043 295.86207 L 470.30562 295.86207 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r2: 1.03651440728</title></path><path id="TipBar-22" d="M 470.30562 263.7931 L 474.96437 263.7931 L 474.96437 278.04598 L 470.30562 278.04598 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r28: 0.540454082169</title></path><path id="TipBar-23" d="M 470.30562 245.97701 L 471.96038 245.97701 L 471.96038 260.22989 L 470.30562 260.22989 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r18: 0.191966285632</title></path><path id="TipBar-24" d="M 470.30562 228.16092 L 472.82535 228.16092 L 472.82535 242.41379 L 470.30562 242.41379 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r5: 0.292309631758</title></path><path id="TipBar-25" d="M 470.30562 210.34483 L 486.91029 210.34483 L 486.91029 224.5977 L 470.30562 224.5977 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r10: 1.92628298202</title></path><path id="TipBar-26" d="M 470.30562 192.52874 L 480.70026 192.52874 L 480.70026 206.78161 L 470.30562 206.78161 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r3: 1.20586682313</title></path><path id="TipBar-27" d="M 470.30562 174.71264 L 482.51994 174.71264 L 482.51994 188.96552 L 470.30562 188.96552 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r29: 1.41696475662</title></path><path id="TipBar-28" d="M 470.30562 156.89655 L 513.38829 156.89655 L 513.38829 171.14943 L 470.30562 171.14943 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r20: 4.99795715368</title></path><path id="TipBar-29" d="M 470.30562 139.08046 L 488.32231 139.08046 L 488.32231 153.33333 L 470.30562 153.33333 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r17: 2.09008931058</title></path><path id="TipBar-30" d="M 470.30562 121.26437 L 479.73871 121.26437 L 479.73871 135.51724 L 470.30562 135.51724 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r4: 1.09431903299</title></path><path id="TipBar-31" d="M 470.30562 103.44828 L 485.95283 103.44828 L 485.95283 117.70115 L 470.30562 117.70115 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r31: 1.81520933528</title></path><path id="TipBar-32" d="M 470.30562 85.632184 L 485.60447 85.632184 L 485.60447 99.885057 L 470.30562 99.885057 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r11: 1.77479678115</title></path><path id="TipBar-33" d="M 470.30562 67.816092 L 507.54949 67.816092 L 507.54949 82.068966 L 470.30562 82.068966 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r25: 4.32060692431</title></path><path id="TipBar-34" d="M 470.30562 50 L 504.65517 50 L 504.65517 64.252874 L 470.30562 64.252874 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r15: 3.98484077764</title></path></g><g class="toytree-mark-Toytree" id="t16162d347cec434f90607edb119f3fa9"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 368.6 649.5 L 368.6 662.9 L 430.9 662.9" id="36,0" style=""></path><path d="M 396.4 636.1 L 396.4 645.1 L 430.9 645.1" id="35,1" style=""></path><path d="M 396.4 636.1 L 396.4 627.2 L 430.9 627.2" id="35,2" style=""></path><path d="M 376.5 600.5 L 376.5 609.4 L 430.9 609.4" id="37,3" style=""></path><path d="M 376.5 600.5 L 376.5 591.6 L 430.9 591.6" id="37,4" style=""></path><path d="M 259.4 599.4 L 259.4 573.8 L 430.9 573.8" id="39,5" style=""></path><path d="M 381.4 547.1 L 381.4 556.0 L 430.9 556.0" id="40,6" style=""></path><path d="M 381.4 547.1 L 381.4 538.2 L 430.9 538.2" id="40,7" style=""></path><path d="M 298.3 533.7 L 298.3 520.3 L 430.9 520.3" id="41,8" style=""></path><path d="M 374.0 493.6 L 374.0 502.5 L 430.9 502.5" id="42,9" style=""></path><path d="M 374.0 493.6 L 374.0 484.7 L 430.9 484.7" id="42,10" style=""></path><path d="M 220.5 480.3 L 220.5 466.9 L 430.9 466.9" id="43,11" style=""></path><path d="M 310.0 440.2 L 310.0 449.1 L 430.9 449.1" id="45,12" style=""></path><path d="M 310.0 440.2 L 310.0 431.3 L 430.9 431.3" id="45,13" style=""></path><path d="M 326.6 400.1 L 326.6 413.4 L 430.9 413.4" id="47,14" style=""></path><path d="M 405.9 386.7 L 405.9 395.6 L 430.9 395.6" id="46,15" style=""></path><path d="M 405.9 386.7 L 405.9 377.8 L 430.9 377.8" id="46,16" style=""></path><path d="M 192.6 380.0 L 192.6 360.0 L 430.9 360.0" id="48,17" style=""></path><path d="M 373.3 333.3 L 373.3 342.2 L 430.9 342.2" id="50,18" style=""></path><path d="M 373.3 333.3 L 373.3 324.4 L 430.9 324.4" id="50,19" style=""></path><path d="M 370.3 319.9 L 370.3 306.6 L 430.9 306.6" id="51,20" style=""></path><path d="M 282.8 257.6 L 282.8 288.7 L 430.9 288.7" id="57,21" style=""></path><path d="M 422.3 262.0 L 422.3 270.9 L 430.9 270.9" id="52,22" style=""></path><path d="M 422.3 262.0 L 422.3 253.1 L 430.9 253.1" id="52,23" style=""></path><path d="M 401.5 248.6 L 401.5 235.3 L 430.9 235.3" id="53,24" style=""></path><path d="M 400.1 204.1 L 400.1 217.5 L 430.9 217.5" id="55,25" style=""></path><path d="M 409.7 190.7 L 409.7 199.7 L 430.9 199.7" id="54,26" style=""></path><path d="M 409.7 190.7 L 409.7 181.8 L 430.9 181.8" id="54,27" style=""></path><path d="M 267.2 155.1 L 267.2 164.0 L 430.9 164.0" id="58,28" style=""></path><path d="M 267.2 155.1 L 267.2 146.2 L 430.9 146.2" id="58,29" style=""></path><path d="M 306.3 119.5 L 306.3 128.4 L 430.9 128.4" id="59,30" style=""></path><path d="M 306.3 119.5 L 306.3 110.6 L 430.9 110.6" id="59,31" style=""></path><path d="M 368.9 83.9 L 368.9 92.8 L 430.9 92.8" id="63,32" style=""></path><path d="M 368.9 83.9 L 368.9 74.9 L 430.9 74.9" id="63,33" style=""></path><path d="M 51.0 278.1 L 51.0 57.1 L 430.9 57.1" id="68,34" style=""></path><path d="M 368.6 649.5 L 368.6 636.1 L 396.4 636.1" id="36,35" style=""></path><path d="M 353.0 625.0 L 353.0 649.5 L 368.6 649.5" id="38,36" style=""></path><path d="M 353.0 625.0 L 353.0 600.5 L 376.5 600.5" id="38,37" style=""></path><path d="M 259.4 599.4 L 259.4 625.0 L 353.0 625.0" id="39,38" style=""></path><path d="M 73.8 499.1 L 73.8 599.4 L 259.4 599.4" id="67,39" style=""></path><path d="M 298.3 533.7 L 298.3 547.1 L 381.4 547.1" id="41,40" style=""></path><path d="M 179.1 507.0 L 179.1 533.7 L 298.3 533.7" id="44,41" style=""></path><path d="M 220.5 480.3 L 220.5 493.6 L 374.0 493.6" id="43,42" style=""></path><path d="M 179.1 507.0 L 179.1 480.3 L 220.5 480.3" id="44,43" style=""></path><path d="M 120.1 398.8 L 120.1 507.0 L 179.1 507.0" id="66,44" style=""></path><path d="M 165.4 410.1 L 165.4 440.2 L 310.0 440.2" id="49,45" style=""></path><path d="M 326.6 400.1 L 326.6 386.7 L 405.9 386.7" id="47,46" style=""></path><path d="M 192.6 380.0 L 192.6 400.1 L 326.6 400.1" id="48,47" style=""></path><path d="M 165.4 410.1 L 165.4 380.0 L 192.6 380.0" id="49,48" style=""></path><path d="M 125.1 290.7 L 125.1 410.1 L 165.4 410.1" id="65,49" style=""></path><path d="M 370.3 319.9 L 370.3 333.3 L 373.3 333.3" id="51,50" style=""></path><path d="M 185.7 258.7 L 185.7 319.9 L 370.3 319.9" id="62,51" style=""></path><path d="M 401.5 248.6 L 401.5 262.0 L 422.3 262.0" id="53,52" style=""></path><path d="M 335.7 226.4 L 335.7 248.6 L 401.5 248.6" id="56,53" style=""></path><path d="M 400.1 204.1 L 400.1 190.7 L 409.7 190.7" id="55,54" style=""></path><path d="M 335.7 226.4 L 335.7 204.1 L 400.1 204.1" id="56,55" style=""></path><path d="M 282.8 257.6 L 282.8 226.4 L 335.7 226.4" id="57,56" style=""></path><path d="M 262.1 197.4 L 262.1 257.6 L 282.8 257.6" id="61,57" style=""></path><path d="M 264.8 137.3 L 264.8 155.1 L 267.2 155.1" id="60,58" style=""></path><path d="M 264.8 137.3 L 264.8 119.5 L 306.3 119.5" id="60,59" style=""></path><path d="M 262.1 197.4 L 262.1 137.3 L 264.8 137.3" id="61,60" style=""></path><path d="M 185.7 258.7 L 185.7 197.4 L 262.1 197.4" id="62,61" style=""></path><path d="M 185.2 171.3 L 185.2 258.7 L 185.7 258.7" id="64,62" style=""></path><path d="M 185.2 171.3 L 185.2 83.9 L 368.9 83.9" id="64,63" style=""></path><path d="M 125.1 290.7 L 125.1 171.3 L 185.2 171.3" id="65,64" style=""></path><path d="M 120.1 398.8 L 120.1 290.7 L 125.1 290.7" id="66,65" style=""></path><path d="M 73.8 499.1 L 73.8 398.8 L 120.1 398.8" id="67,66" style=""></path><path d="M 51.0 278.1 L 51.0 499.1 L 73.8 499.1" id="68,67" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(430.856,662.874)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(430.856,645.057)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(430.856,627.241)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(430.856,609.425)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(430.856,591.609)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(430.856,573.793)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(430.856,555.977)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(430.856,538.161)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(430.856,520.345)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(430.856,502.529)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(430.856,484.713)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(430.856,466.897)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r34</text></g><g class="toytree-TipLabel" transform="translate(430.856,449.08)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(430.856,431.264)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r33</text></g><g class="toytree-TipLabel" transform="translate(430.856,413.448)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r32</text></g><g class="toytree-TipLabel" transform="translate(430.856,395.632)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(430.856,377.816)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(430.856,360)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(430.856,342.184)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(430.856,324.368)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r30</text></g><g class="toytree-TipLabel" transform="translate(430.856,306.552)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(430.856,288.736)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(430.856,270.92)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r28</text></g><g class="toytree-TipLabel" transform="translate(430.856,253.103)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(430.856,235.287)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(430.856,217.471)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(430.856,199.655)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(430.856,181.839)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r29</text></g><g class="toytree-TipLabel" transform="translate(430.856,164.023)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(430.856,146.207)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(430.856,128.391)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(430.856,110.575)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r31</text></g><g class="toytree-TipLabel" transform="translate(430.856,92.7586)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(430.856,74.9425)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(430.856,57.1264)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g></g></g></g><g transform="translate(300.0,42.0)"><text x="-180.88700000000003" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Positive durations sampled under a Gamma/log model</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t80a944a2ec6e4083b404ff806d5b46c9";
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
        })(modules["toyplot.coordinates.Axis"],"t85111eb9a2d04d218b16c2223f95f061",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.9409646854129146, "min": -3.0078774774835746}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 500.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t2428173fe95144cd9920a1af616929d4",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 9.280683598454525, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 80.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


### Optional: a positive predictor for the inverse link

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
    width=700, height=720,
    layout="r",
    scale_bar=True,
    tip_labels_style={"font-size": 10},
    label="Proportion of activity allocated to foraging",
)
proportion_map = toyplot.color.brewer.map("BlueRed", domain_min=0, domain_max=1)
allocation_mark = tree.annotate.add_tip_tiles(axes, color=("allocation", proportion_map), offset=35, depth=30)
allocation_scale = tree.annotate.add_color_scale_from_annotation_marker(
    axes,
    allocation_mark,
    side="height",
    ticks=[0, 0.25, 0.5, 0.75, 1],
    label="Foraging proportion",
)
```


<div class="toyplot" id="t58aefcc207e2464a82a93e85263259c2" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="700.0px" height="720.0px" viewBox="0 0 700.0 720.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tebb7c7fea5db4d45ac124aea5ede0aa3"><defs><linearGradient x1="0%" y1="0%" x2="100%" y2="0%" id="t9609537062d441f2926643a61407cd38-gradient-0"><stop offset="0.0%" stop-color="rgb(2.0%,18.8%,38.0%)" stop-opacity="1.0"></stop><stop offset="0.39215686274509803%" stop-color="rgb(2.4%,19.7%,39.2%)" stop-opacity="1.0"></stop><stop offset="0.7843137254901961%" stop-color="rgb(2.8%,20.5%,40.3%)" stop-opacity="1.0"></stop><stop offset="1.1764705882352942%" stop-color="rgb(3.3%,21.3%,41.5%)" stop-opacity="1.0"></stop><stop offset="1.5686274509803921%" stop-color="rgb(3.7%,22.1%,42.7%)" stop-opacity="1.0"></stop><stop offset="1.9607843137254901%" stop-color="rgb(4.1%,23.0%,43.8%)" stop-opacity="1.0"></stop><stop offset="2.3529411764705883%" stop-color="rgb(4.5%,23.8%,45.0%)" stop-opacity="1.0"></stop><stop offset="2.7450980392156863%" stop-color="rgb(5.0%,24.6%,46.1%)" stop-opacity="1.0"></stop><stop offset="3.1372549019607843%" stop-color="rgb(5.4%,25.5%,47.3%)" stop-opacity="1.0"></stop><stop offset="3.5294117647058822%" stop-color="rgb(5.8%,26.3%,48.4%)" stop-opacity="1.0"></stop><stop offset="3.9215686274509802%" stop-color="rgb(6.3%,27.1%,49.6%)" stop-opacity="1.0"></stop><stop offset="4.313725490196078%" stop-color="rgb(6.7%,28.0%,50.7%)" stop-opacity="1.0"></stop><stop offset="4.705882352941177%" stop-color="rgb(7.1%,28.8%,51.9%)" stop-opacity="1.0"></stop><stop offset="5.098039215686274%" stop-color="rgb(7.6%,29.6%,53.0%)" stop-opacity="1.0"></stop><stop offset="5.490196078431373%" stop-color="rgb(8.0%,30.4%,54.2%)" stop-opacity="1.0"></stop><stop offset="5.88235294117647%" stop-color="rgb(8.4%,31.3%,55.3%)" stop-opacity="1.0"></stop><stop offset="6.2745098039215685%" stop-color="rgb(8.9%,32.1%,56.5%)" stop-opacity="1.0"></stop><stop offset="6.666666666666667%" stop-color="rgb(9.3%,32.9%,57.6%)" stop-opacity="1.0"></stop><stop offset="7.0588235294117645%" stop-color="rgb(9.7%,33.8%,58.8%)" stop-opacity="1.0"></stop><stop offset="7.450980392156863%" stop-color="rgb(10.1%,34.6%,60.0%)" stop-opacity="1.0"></stop><stop offset="7.8431372549019605%" stop-color="rgb(10.6%,35.4%,61.1%)" stop-opacity="1.0"></stop><stop offset="8.235294117647058%" stop-color="rgb(11.0%,36.3%,62.3%)" stop-opacity="1.0"></stop><stop offset="8.627450980392156%" stop-color="rgb(11.4%,37.1%,63.4%)" stop-opacity="1.0"></stop><stop offset="9.019607843137255%" stop-color="rgb(11.9%,37.9%,64.6%)" stop-opacity="1.0"></stop><stop offset="9.411764705882353%" stop-color="rgb(12.3%,38.8%,65.7%)" stop-opacity="1.0"></stop><stop offset="9.803921568627452%" stop-color="rgb(12.7%,39.6%,66.9%)" stop-opacity="1.0"></stop><stop offset="10.196078431372548%" stop-color="rgb(13.2%,40.3%,67.6%)" stop-opacity="1.0"></stop><stop offset="10.588235294117647%" stop-color="rgb(13.7%,41.0%,68.0%)" stop-opacity="1.0"></stop><stop offset="10.980392156862745%" stop-color="rgb(14.2%,41.7%,68.3%)" stop-opacity="1.0"></stop><stop offset="11.372549019607844%" stop-color="rgb(14.8%,42.4%,68.7%)" stop-opacity="1.0"></stop><stop offset="11.76470588235294%" stop-color="rgb(15.3%,43.1%,69.0%)" stop-opacity="1.0"></stop><stop offset="12.156862745098039%" stop-color="rgb(15.8%,43.8%,69.4%)" stop-opacity="1.0"></stop><stop offset="12.549019607843137%" stop-color="rgb(16.3%,44.5%,69.8%)" stop-opacity="1.0"></stop><stop offset="12.941176470588236%" stop-color="rgb(16.9%,45.2%,70.1%)" stop-opacity="1.0"></stop><stop offset="13.333333333333334%" stop-color="rgb(17.4%,45.9%,70.5%)" stop-opacity="1.0"></stop><stop offset="13.72549019607843%" stop-color="rgb(17.9%,46.6%,70.8%)" stop-opacity="1.0"></stop><stop offset="14.117647058823529%" stop-color="rgb(18.4%,47.3%,71.2%)" stop-opacity="1.0"></stop><stop offset="14.509803921568627%" stop-color="rgb(19.0%,48.0%,71.5%)" stop-opacity="1.0"></stop><stop offset="14.901960784313726%" stop-color="rgb(19.5%,48.7%,71.9%)" stop-opacity="1.0"></stop><stop offset="15.294117647058822%" stop-color="rgb(20.0%,49.3%,72.2%)" stop-opacity="1.0"></stop><stop offset="15.686274509803921%" stop-color="rgb(20.5%,50.0%,72.6%)" stop-opacity="1.0"></stop><stop offset="16.07843137254902%" stop-color="rgb(21.0%,50.7%,72.9%)" stop-opacity="1.0"></stop><stop offset="16.470588235294116%" stop-color="rgb(21.6%,51.4%,73.3%)" stop-opacity="1.0"></stop><stop offset="16.862745098039216%" stop-color="rgb(22.1%,52.1%,73.6%)" stop-opacity="1.0"></stop><stop offset="17.254901960784313%" stop-color="rgb(22.6%,52.8%,74.0%)" stop-opacity="1.0"></stop><stop offset="17.647058823529413%" stop-color="rgb(23.1%,53.5%,74.3%)" stop-opacity="1.0"></stop><stop offset="18.03921568627451%" stop-color="rgb(23.7%,54.2%,74.7%)" stop-opacity="1.0"></stop><stop offset="18.431372549019606%" stop-color="rgb(24.2%,54.9%,75.1%)" stop-opacity="1.0"></stop><stop offset="18.823529411764707%" stop-color="rgb(24.7%,55.6%,75.4%)" stop-opacity="1.0"></stop><stop offset="19.215686274509803%" stop-color="rgb(25.2%,56.3%,75.8%)" stop-opacity="1.0"></stop><stop offset="19.607843137254903%" stop-color="rgb(25.8%,57.0%,76.1%)" stop-opacity="1.0"></stop><stop offset="20.0%" stop-color="rgb(26.3%,57.6%,76.5%)" stop-opacity="1.0"></stop><stop offset="20.392156862745097%" stop-color="rgb(27.5%,58.4%,76.9%)" stop-opacity="1.0"></stop><stop offset="20.784313725490197%" stop-color="rgb(28.7%,59.2%,77.3%)" stop-opacity="1.0"></stop><stop offset="21.176470588235293%" stop-color="rgb(29.9%,60.0%,77.7%)" stop-opacity="1.0"></stop><stop offset="21.56862745098039%" stop-color="rgb(31.1%,60.7%,78.1%)" stop-opacity="1.0"></stop><stop offset="21.96078431372549%" stop-color="rgb(32.3%,61.5%,78.5%)" stop-opacity="1.0"></stop><stop offset="22.352941176470587%" stop-color="rgb(33.6%,62.3%,79.0%)" stop-opacity="1.0"></stop><stop offset="22.745098039215687%" stop-color="rgb(34.8%,63.0%,79.4%)" stop-opacity="1.0"></stop><stop offset="23.137254901960784%" stop-color="rgb(36.0%,63.8%,79.8%)" stop-opacity="1.0"></stop><stop offset="23.52941176470588%" stop-color="rgb(37.2%,64.6%,80.2%)" stop-opacity="1.0"></stop><stop offset="23.92156862745098%" stop-color="rgb(38.4%,65.3%,80.6%)" stop-opacity="1.0"></stop><stop offset="24.313725490196077%" stop-color="rgb(39.6%,66.1%,81.0%)" stop-opacity="1.0"></stop><stop offset="24.705882352941178%" stop-color="rgb(40.9%,66.9%,81.5%)" stop-opacity="1.0"></stop><stop offset="25.098039215686274%" stop-color="rgb(42.1%,67.6%,81.9%)" stop-opacity="1.0"></stop><stop offset="25.49019607843137%" stop-color="rgb(43.3%,68.4%,82.3%)" stop-opacity="1.0"></stop><stop offset="25.88235294117647%" stop-color="rgb(44.5%,69.2%,82.7%)" stop-opacity="1.0"></stop><stop offset="26.274509803921568%" stop-color="rgb(45.7%,70.0%,83.1%)" stop-opacity="1.0"></stop><stop offset="26.666666666666668%" stop-color="rgb(46.9%,70.7%,83.5%)" stop-opacity="1.0"></stop><stop offset="27.058823529411764%" stop-color="rgb(48.1%,71.5%,83.9%)" stop-opacity="1.0"></stop><stop offset="27.45098039215686%" stop-color="rgb(49.4%,72.3%,84.4%)" stop-opacity="1.0"></stop><stop offset="27.84313725490196%" stop-color="rgb(50.6%,73.0%,84.8%)" stop-opacity="1.0"></stop><stop offset="28.235294117647058%" stop-color="rgb(51.8%,73.8%,85.2%)" stop-opacity="1.0"></stop><stop offset="28.627450980392158%" stop-color="rgb(53.0%,74.6%,85.6%)" stop-opacity="1.0"></stop><stop offset="29.019607843137255%" stop-color="rgb(54.2%,75.3%,86.0%)" stop-opacity="1.0"></stop><stop offset="29.41176470588235%" stop-color="rgb(55.4%,76.1%,86.4%)" stop-opacity="1.0"></stop><stop offset="29.80392156862745%" stop-color="rgb(56.6%,76.9%,86.9%)" stop-opacity="1.0"></stop><stop offset="30.19607843137255%" stop-color="rgb(57.7%,77.5%,87.2%)" stop-opacity="1.0"></stop><stop offset="30.588235294117645%" stop-color="rgb(58.7%,78.0%,87.5%)" stop-opacity="1.0"></stop><stop offset="30.980392156862745%" stop-color="rgb(59.7%,78.5%,87.8%)" stop-opacity="1.0"></stop><stop offset="31.372549019607842%" stop-color="rgb(60.6%,79.0%,88.0%)" stop-opacity="1.0"></stop><stop offset="31.764705882352942%" stop-color="rgb(61.6%,79.5%,88.3%)" stop-opacity="1.0"></stop><stop offset="32.15686274509804%" stop-color="rgb(62.6%,80.0%,88.6%)" stop-opacity="1.0"></stop><stop offset="32.549019607843135%" stop-color="rgb(63.6%,80.5%,88.9%)" stop-opacity="1.0"></stop><stop offset="32.94117647058823%" stop-color="rgb(64.5%,80.9%,89.1%)" stop-opacity="1.0"></stop><stop offset="33.333333333333336%" stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0"></stop><stop offset="33.72549019607843%" stop-color="rgb(66.5%,81.9%,89.7%)" stop-opacity="1.0"></stop><stop offset="34.11764705882353%" stop-color="rgb(67.4%,82.4%,90.0%)" stop-opacity="1.0"></stop><stop offset="34.509803921568626%" stop-color="rgb(68.4%,82.9%,90.2%)" stop-opacity="1.0"></stop><stop offset="34.90196078431372%" stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0"></stop><stop offset="35.294117647058826%" stop-color="rgb(70.3%,83.9%,90.8%)" stop-opacity="1.0"></stop><stop offset="35.68627450980392%" stop-color="rgb(71.3%,84.4%,91.1%)" stop-opacity="1.0"></stop><stop offset="36.07843137254902%" stop-color="rgb(72.3%,84.9%,91.3%)" stop-opacity="1.0"></stop><stop offset="36.470588235294116%" stop-color="rgb(73.2%,85.4%,91.6%)" stop-opacity="1.0"></stop><stop offset="36.86274509803921%" stop-color="rgb(74.2%,85.9%,91.9%)" stop-opacity="1.0"></stop><stop offset="37.254901960784316%" stop-color="rgb(75.2%,86.4%,92.2%)" stop-opacity="1.0"></stop><stop offset="37.64705882352941%" stop-color="rgb(76.1%,86.9%,92.5%)" stop-opacity="1.0"></stop><stop offset="38.03921568627451%" stop-color="rgb(77.1%,87.3%,92.7%)" stop-opacity="1.0"></stop><stop offset="38.431372549019606%" stop-color="rgb(78.1%,87.8%,93.0%)" stop-opacity="1.0"></stop><stop offset="38.8235294117647%" stop-color="rgb(79.1%,88.3%,93.3%)" stop-opacity="1.0"></stop><stop offset="39.21568627450981%" stop-color="rgb(80.0%,88.8%,93.6%)" stop-opacity="1.0"></stop><stop offset="39.6078431372549%" stop-color="rgb(81.0%,89.3%,93.8%)" stop-opacity="1.0"></stop><stop offset="40.0%" stop-color="rgb(82.0%,89.8%,94.1%)" stop-opacity="1.0"></stop><stop offset="40.3921568627451%" stop-color="rgb(82.5%,90.1%,94.2%)" stop-opacity="1.0"></stop><stop offset="40.78431372549019%" stop-color="rgb(83.1%,90.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="41.1764705882353%" stop-color="rgb(83.7%,90.6%,94.4%)" stop-opacity="1.0"></stop><stop offset="41.568627450980394%" stop-color="rgb(84.3%,90.9%,94.5%)" stop-opacity="1.0"></stop><stop offset="41.96078431372549%" stop-color="rgb(84.9%,91.2%,94.7%)" stop-opacity="1.0"></stop><stop offset="42.35294117647059%" stop-color="rgb(85.5%,91.5%,94.8%)" stop-opacity="1.0"></stop><stop offset="42.745098039215684%" stop-color="rgb(86.1%,91.7%,94.9%)" stop-opacity="1.0"></stop><stop offset="43.13725490196078%" stop-color="rgb(86.6%,92.0%,95.0%)" stop-opacity="1.0"></stop><stop offset="43.529411764705884%" stop-color="rgb(87.2%,92.3%,95.1%)" stop-opacity="1.0"></stop><stop offset="43.92156862745098%" stop-color="rgb(87.8%,92.6%,95.2%)" stop-opacity="1.0"></stop><stop offset="44.31372549019608%" stop-color="rgb(88.4%,92.8%,95.3%)" stop-opacity="1.0"></stop><stop offset="44.705882352941174%" stop-color="rgb(89.0%,93.1%,95.4%)" stop-opacity="1.0"></stop><stop offset="45.09803921568627%" stop-color="rgb(89.6%,93.4%,95.5%)" stop-opacity="1.0"></stop><stop offset="45.490196078431374%" stop-color="rgb(90.1%,93.7%,95.6%)" stop-opacity="1.0"></stop><stop offset="45.88235294117647%" stop-color="rgb(90.7%,94.0%,95.7%)" stop-opacity="1.0"></stop><stop offset="46.27450980392157%" stop-color="rgb(91.3%,94.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="46.666666666666664%" stop-color="rgb(91.9%,94.5%,95.9%)" stop-opacity="1.0"></stop><stop offset="47.05882352941176%" stop-color="rgb(92.5%,94.8%,96.1%)" stop-opacity="1.0"></stop><stop offset="47.450980392156865%" stop-color="rgb(93.1%,95.1%,96.2%)" stop-opacity="1.0"></stop><stop offset="47.84313725490196%" stop-color="rgb(93.6%,95.3%,96.3%)" stop-opacity="1.0"></stop><stop offset="48.23529411764706%" stop-color="rgb(94.2%,95.6%,96.4%)" stop-opacity="1.0"></stop><stop offset="48.627450980392155%" stop-color="rgb(94.8%,95.9%,96.5%)" stop-opacity="1.0"></stop><stop offset="49.01960784313725%" stop-color="rgb(95.4%,96.2%,96.6%)" stop-opacity="1.0"></stop><stop offset="49.411764705882355%" stop-color="rgb(96.0%,96.4%,96.7%)" stop-opacity="1.0"></stop><stop offset="49.80392156862745%" stop-color="rgb(96.6%,96.7%,96.8%)" stop-opacity="1.0"></stop><stop offset="50.19607843137255%" stop-color="rgb(96.9%,96.6%,96.5%)" stop-opacity="1.0"></stop><stop offset="50.588235294117645%" stop-color="rgb(97.0%,96.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="50.98039215686274%" stop-color="rgb(97.1%,95.8%,95.0%)" stop-opacity="1.0"></stop><stop offset="51.372549019607845%" stop-color="rgb(97.2%,95.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="51.76470588235294%" stop-color="rgb(97.3%,94.9%,93.5%)" stop-opacity="1.0"></stop><stop offset="52.15686274509804%" stop-color="rgb(97.4%,94.5%,92.8%)" stop-opacity="1.0"></stop><stop offset="52.549019607843135%" stop-color="rgb(97.5%,94.1%,92.1%)" stop-opacity="1.0"></stop><stop offset="52.94117647058823%" stop-color="rgb(97.6%,93.6%,91.3%)" stop-opacity="1.0"></stop><stop offset="53.333333333333336%" stop-color="rgb(97.6%,93.2%,90.6%)" stop-opacity="1.0"></stop><stop offset="53.72549019607843%" stop-color="rgb(97.7%,92.8%,89.9%)" stop-opacity="1.0"></stop><stop offset="54.11764705882353%" stop-color="rgb(97.8%,92.3%,89.1%)" stop-opacity="1.0"></stop><stop offset="54.509803921568626%" stop-color="rgb(97.9%,91.9%,88.4%)" stop-opacity="1.0"></stop><stop offset="54.90196078431372%" stop-color="rgb(98.0%,91.5%,87.6%)" stop-opacity="1.0"></stop><stop offset="55.294117647058826%" stop-color="rgb(98.1%,91.0%,86.9%)" stop-opacity="1.0"></stop><stop offset="55.68627450980392%" stop-color="rgb(98.2%,90.6%,86.2%)" stop-opacity="1.0"></stop><stop offset="56.07843137254902%" stop-color="rgb(98.3%,90.2%,85.4%)" stop-opacity="1.0"></stop><stop offset="56.470588235294116%" stop-color="rgb(98.4%,89.8%,84.7%)" stop-opacity="1.0"></stop><stop offset="56.86274509803921%" stop-color="rgb(98.5%,89.3%,83.9%)" stop-opacity="1.0"></stop><stop offset="57.254901960784316%" stop-color="rgb(98.6%,88.9%,83.2%)" stop-opacity="1.0"></stop><stop offset="57.64705882352941%" stop-color="rgb(98.7%,88.5%,82.5%)" stop-opacity="1.0"></stop><stop offset="58.03921568627451%" stop-color="rgb(98.8%,88.0%,81.7%)" stop-opacity="1.0"></stop><stop offset="58.431372549019606%" stop-color="rgb(98.8%,87.6%,81.0%)" stop-opacity="1.0"></stop><stop offset="58.8235294117647%" stop-color="rgb(98.9%,87.2%,80.3%)" stop-opacity="1.0"></stop><stop offset="59.2156862745098%" stop-color="rgb(99.0%,86.7%,79.5%)" stop-opacity="1.0"></stop><stop offset="59.6078431372549%" stop-color="rgb(99.1%,86.3%,78.8%)" stop-opacity="1.0"></stop><stop offset="60.0%" stop-color="rgb(99.2%,85.9%,78.0%)" stop-opacity="1.0"></stop><stop offset="60.3921568627451%" stop-color="rgb(99.1%,85.1%,77.0%)" stop-opacity="1.0"></stop><stop offset="60.78431372549019%" stop-color="rgb(98.9%,84.2%,75.9%)" stop-opacity="1.0"></stop><stop offset="61.17647058823529%" stop-color="rgb(98.8%,83.4%,74.9%)" stop-opacity="1.0"></stop><stop offset="61.568627450980394%" stop-color="rgb(98.7%,82.6%,73.8%)" stop-opacity="1.0"></stop><stop offset="61.96078431372549%" stop-color="rgb(98.5%,81.7%,72.7%)" stop-opacity="1.0"></stop><stop offset="62.35294117647059%" stop-color="rgb(98.4%,80.9%,71.7%)" stop-opacity="1.0"></stop><stop offset="62.745098039215684%" stop-color="rgb(98.2%,80.1%,70.6%)" stop-opacity="1.0"></stop><stop offset="63.13725490196078%" stop-color="rgb(98.1%,79.2%,69.6%)" stop-opacity="1.0"></stop><stop offset="63.529411764705884%" stop-color="rgb(98.0%,78.4%,68.5%)" stop-opacity="1.0"></stop><stop offset="63.92156862745098%" stop-color="rgb(97.8%,77.6%,67.4%)" stop-opacity="1.0"></stop><stop offset="64.31372549019608%" stop-color="rgb(97.7%,76.7%,66.4%)" stop-opacity="1.0"></stop><stop offset="64.70588235294117%" stop-color="rgb(97.6%,75.9%,65.3%)" stop-opacity="1.0"></stop><stop offset="65.09803921568627%" stop-color="rgb(97.4%,75.1%,64.2%)" stop-opacity="1.0"></stop><stop offset="65.49019607843137%" stop-color="rgb(97.3%,74.3%,63.2%)" stop-opacity="1.0"></stop><stop offset="65.88235294117646%" stop-color="rgb(97.1%,73.4%,62.1%)" stop-opacity="1.0"></stop><stop offset="66.27450980392157%" stop-color="rgb(97.0%,72.6%,61.1%)" stop-opacity="1.0"></stop><stop offset="66.66666666666667%" stop-color="rgb(96.9%,71.8%,60.0%)" stop-opacity="1.0"></stop><stop offset="67.05882352941177%" stop-color="rgb(96.7%,70.9%,58.9%)" stop-opacity="1.0"></stop><stop offset="67.45098039215686%" stop-color="rgb(96.6%,70.1%,57.9%)" stop-opacity="1.0"></stop><stop offset="67.84313725490196%" stop-color="rgb(96.4%,69.3%,56.8%)" stop-opacity="1.0"></stop><stop offset="68.23529411764706%" stop-color="rgb(96.3%,68.4%,55.8%)" stop-opacity="1.0"></stop><stop offset="68.62745098039215%" stop-color="rgb(96.2%,67.6%,54.7%)" stop-opacity="1.0"></stop><stop offset="69.01960784313725%" stop-color="rgb(96.0%,66.8%,53.6%)" stop-opacity="1.0"></stop><stop offset="69.41176470588235%" stop-color="rgb(95.9%,66.0%,52.6%)" stop-opacity="1.0"></stop><stop offset="69.80392156862744%" stop-color="rgb(95.8%,65.1%,51.5%)" stop-opacity="1.0"></stop><stop offset="70.19607843137254%" stop-color="rgb(95.5%,64.2%,50.6%)" stop-opacity="1.0"></stop><stop offset="70.58823529411765%" stop-color="rgb(95.0%,63.1%,49.8%)" stop-opacity="1.0"></stop><stop offset="70.98039215686275%" stop-color="rgb(94.5%,62.1%,48.9%)" stop-opacity="1.0"></stop><stop offset="71.37254901960785%" stop-color="rgb(94.1%,61.0%,48.1%)" stop-opacity="1.0"></stop><stop offset="71.76470588235294%" stop-color="rgb(93.6%,59.9%,47.3%)" stop-opacity="1.0"></stop><stop offset="72.15686274509804%" stop-color="rgb(93.1%,58.9%,46.5%)" stop-opacity="1.0"></stop><stop offset="72.54901960784314%" stop-color="rgb(92.7%,57.8%,45.7%)" stop-opacity="1.0"></stop><stop offset="72.94117647058823%" stop-color="rgb(92.2%,56.7%,44.9%)" stop-opacity="1.0"></stop><stop offset="73.33333333333333%" stop-color="rgb(91.8%,55.7%,44.1%)" stop-opacity="1.0"></stop><stop offset="73.72549019607843%" stop-color="rgb(91.3%,54.6%,43.2%)" stop-opacity="1.0"></stop><stop offset="74.11764705882352%" stop-color="rgb(90.8%,53.6%,42.4%)" stop-opacity="1.0"></stop><stop offset="74.50980392156863%" stop-color="rgb(90.4%,52.5%,41.6%)" stop-opacity="1.0"></stop><stop offset="74.90196078431373%" stop-color="rgb(89.9%,51.4%,40.8%)" stop-opacity="1.0"></stop><stop offset="75.29411764705883%" stop-color="rgb(89.5%,50.4%,40.0%)" stop-opacity="1.0"></stop><stop offset="75.68627450980392%" stop-color="rgb(89.0%,49.3%,39.2%)" stop-opacity="1.0"></stop><stop offset="76.07843137254902%" stop-color="rgb(88.5%,48.3%,38.3%)" stop-opacity="1.0"></stop><stop offset="76.47058823529412%" stop-color="rgb(88.1%,47.2%,37.5%)" stop-opacity="1.0"></stop><stop offset="76.86274509803921%" stop-color="rgb(87.6%,46.1%,36.7%)" stop-opacity="1.0"></stop><stop offset="77.25490196078431%" stop-color="rgb(87.2%,45.1%,35.9%)" stop-opacity="1.0"></stop><stop offset="77.6470588235294%" stop-color="rgb(86.7%,44.0%,35.1%)" stop-opacity="1.0"></stop><stop offset="78.0392156862745%" stop-color="rgb(86.2%,43.0%,34.3%)" stop-opacity="1.0"></stop><stop offset="78.43137254901961%" stop-color="rgb(85.8%,41.9%,33.5%)" stop-opacity="1.0"></stop><stop offset="78.82352941176471%" stop-color="rgb(85.3%,40.8%,32.6%)" stop-opacity="1.0"></stop><stop offset="79.2156862745098%" stop-color="rgb(84.8%,39.8%,31.8%)" stop-opacity="1.0"></stop><stop offset="79.6078431372549%" stop-color="rgb(84.4%,38.7%,31.0%)" stop-opacity="1.0"></stop><stop offset="80.0%" stop-color="rgb(83.9%,37.6%,30.2%)" stop-opacity="1.0"></stop><stop offset="80.3921568627451%" stop-color="rgb(83.4%,36.5%,29.7%)" stop-opacity="1.0"></stop><stop offset="80.7843137254902%" stop-color="rgb(82.8%,35.4%,29.2%)" stop-opacity="1.0"></stop><stop offset="81.17647058823529%" stop-color="rgb(82.3%,34.3%,28.6%)" stop-opacity="1.0"></stop><stop offset="81.56862745098039%" stop-color="rgb(81.7%,33.2%,28.1%)" stop-opacity="1.0"></stop><stop offset="81.96078431372548%" stop-color="rgb(81.2%,32.1%,27.6%)" stop-opacity="1.0"></stop><stop offset="82.3529411764706%" stop-color="rgb(80.6%,31.0%,27.1%)" stop-opacity="1.0"></stop><stop offset="82.74509803921569%" stop-color="rgb(80.0%,29.9%,26.5%)" stop-opacity="1.0"></stop><stop offset="83.13725490196079%" stop-color="rgb(79.5%,28.8%,26.0%)" stop-opacity="1.0"></stop><stop offset="83.52941176470588%" stop-color="rgb(78.9%,27.7%,25.5%)" stop-opacity="1.0"></stop><stop offset="83.92156862745098%" stop-color="rgb(78.4%,26.6%,25.0%)" stop-opacity="1.0"></stop><stop offset="84.31372549019608%" stop-color="rgb(77.8%,25.5%,24.4%)" stop-opacity="1.0"></stop><stop offset="84.70588235294117%" stop-color="rgb(77.3%,24.4%,23.9%)" stop-opacity="1.0"></stop><stop offset="85.09803921568627%" stop-color="rgb(76.7%,23.3%,23.4%)" stop-opacity="1.0"></stop><stop offset="85.49019607843137%" stop-color="rgb(76.2%,22.1%,22.9%)" stop-opacity="1.0"></stop><stop offset="85.88235294117646%" stop-color="rgb(75.6%,21.0%,22.4%)" stop-opacity="1.0"></stop><stop offset="86.27450980392156%" stop-color="rgb(75.1%,19.9%,21.8%)" stop-opacity="1.0"></stop><stop offset="86.66666666666667%" stop-color="rgb(74.5%,18.8%,21.3%)" stop-opacity="1.0"></stop><stop offset="87.05882352941177%" stop-color="rgb(74.0%,17.7%,20.8%)" stop-opacity="1.0"></stop><stop offset="87.45098039215686%" stop-color="rgb(73.4%,16.6%,20.3%)" stop-opacity="1.0"></stop><stop offset="87.84313725490196%" stop-color="rgb(72.8%,15.5%,19.7%)" stop-opacity="1.0"></stop><stop offset="88.23529411764706%" stop-color="rgb(72.3%,14.4%,19.2%)" stop-opacity="1.0"></stop><stop offset="88.62745098039215%" stop-color="rgb(71.7%,13.3%,18.7%)" stop-opacity="1.0"></stop><stop offset="89.01960784313725%" stop-color="rgb(71.2%,12.2%,18.2%)" stop-opacity="1.0"></stop><stop offset="89.41176470588235%" stop-color="rgb(70.6%,11.1%,17.6%)" stop-opacity="1.0"></stop><stop offset="89.80392156862744%" stop-color="rgb(70.1%,10.0%,17.1%)" stop-opacity="1.0"></stop><stop offset="90.19607843137254%" stop-color="rgb(69.2%,9.2%,16.8%)" stop-opacity="1.0"></stop><stop offset="90.58823529411765%" stop-color="rgb(68.1%,8.9%,16.6%)" stop-opacity="1.0"></stop><stop offset="90.98039215686275%" stop-color="rgb(66.9%,8.5%,16.4%)" stop-opacity="1.0"></stop><stop offset="91.37254901960785%" stop-color="rgb(65.8%,8.1%,16.2%)" stop-opacity="1.0"></stop><stop offset="91.76470588235294%" stop-color="rgb(64.6%,7.8%,16.0%)" stop-opacity="1.0"></stop><stop offset="92.15686274509804%" stop-color="rgb(63.5%,7.4%,15.8%)" stop-opacity="1.0"></stop><stop offset="92.54901960784314%" stop-color="rgb(62.3%,7.0%,15.7%)" stop-opacity="1.0"></stop><stop offset="92.94117647058823%" stop-color="rgb(61.2%,6.6%,15.5%)" stop-opacity="1.0"></stop><stop offset="93.33333333333333%" stop-color="rgb(60.0%,6.3%,15.3%)" stop-opacity="1.0"></stop><stop offset="93.72549019607843%" stop-color="rgb(58.8%,5.9%,15.1%)" stop-opacity="1.0"></stop><stop offset="94.11764705882352%" stop-color="rgb(57.7%,5.5%,14.9%)" stop-opacity="1.0"></stop><stop offset="94.50980392156863%" stop-color="rgb(56.5%,5.2%,14.7%)" stop-opacity="1.0"></stop><stop offset="94.90196078431373%" stop-color="rgb(55.4%,4.8%,14.6%)" stop-opacity="1.0"></stop><stop offset="95.29411764705883%" stop-color="rgb(54.2%,4.4%,14.4%)" stop-opacity="1.0"></stop><stop offset="95.68627450980392%" stop-color="rgb(53.1%,4.1%,14.2%)" stop-opacity="1.0"></stop><stop offset="96.07843137254902%" stop-color="rgb(51.9%,3.7%,14.0%)" stop-opacity="1.0"></stop><stop offset="96.47058823529412%" stop-color="rgb(50.8%,3.3%,13.8%)" stop-opacity="1.0"></stop><stop offset="96.86274509803921%" stop-color="rgb(49.6%,3.0%,13.6%)" stop-opacity="1.0"></stop><stop offset="97.25490196078431%" stop-color="rgb(48.5%,2.6%,13.4%)" stop-opacity="1.0"></stop><stop offset="97.6470588235294%" stop-color="rgb(47.3%,2.2%,13.3%)" stop-opacity="1.0"></stop><stop offset="98.0392156862745%" stop-color="rgb(46.2%,1.8%,13.1%)" stop-opacity="1.0"></stop><stop offset="98.43137254901961%" stop-color="rgb(45.0%,1.5%,12.9%)" stop-opacity="1.0"></stop><stop offset="98.82352941176471%" stop-color="rgb(43.9%,1.1%,12.7%)" stop-opacity="1.0"></stop><stop offset="99.2156862745098%" stop-color="rgb(42.7%,0.7%,12.5%)" stop-opacity="1.0"></stop><stop offset="99.6078431372549%" stop-color="rgb(41.5%,0.4%,12.3%)" stop-opacity="1.0"></stop><stop offset="100.0%" stop-color="rgb(40.4%,0.0%,12.2%)" stop-opacity="1.0"></stop></linearGradient></defs><g class="toyplot-coordinates-Cartesian" id="t4f9b323a540a44579018af6dde9aa759"><clipPath id="tff6c5517e6bc4909854bc5dc57bc054c"><rect x="50.0" y="62.96686032054038" width="600.0" height="620.0"></rect></clipPath><g clip-path="url(#tff6c5517e6bc4909854bc5dc57bc054c)"></g><g class="toyplot-coordinates-Axis" id="t7b23ca742c9b4d91a719b19796c14e37" transform="translate(50.0,682.9668603205404)"><line x1="3.331632026049532" y1="0" x2="535.0851074061098" y2="0" style=""></line><g><line x1="3.331632026049611" y1="0" x2="3.331632026049611" y2="-5.0" style=""></line><line x1="91.95721125605964" y1="0" x2="91.95721125605964" y2="-5.0" style=""></line><line x1="180.58279048606968" y1="0" x2="180.58279048606968" y2="-5.0" style=""></line><line x1="269.2083697160797" y1="0" x2="269.2083697160797" y2="-5.0" style=""></line><line x1="357.8339489460898" y1="0" x2="357.8339489460898" y2="-5.0" style=""></line><line x1="446.45952817609975" y1="0" x2="446.45952817609975" y2="-5.0" style=""></line><line x1="535.0851074061098" y1="0" x2="535.0851074061098" y2="-5.0" style=""></line></g><g><g transform="translate(3.331632026049611,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(91.95721125605964,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.5</text></g><g transform="translate(180.58279048606968,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(269.2083697160797,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(357.8339489460898,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(446.45952817609975,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(535.0851074061098,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tf5ac33aad5374a4db263c9c74ec1755f"><clipPath id="t2e86ef9eb7434749989c5165287fce29"><rect x="35.0" y="35.0" width="630.0" height="650.0"></rect></clipPath><g clip-path="url(#t2e86ef9eb7434749989c5165287fce29)"><g class="toytree-Annotation-TipTiles" id="t3eee063b2f224707816813f87f447b73" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 620.08511 653.93372 L 650.08511 653.93372 L 650.08511 670 L 620.08511 670 Z" style="fill:rgb(78.0%,25.9%,24.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 620.08511 637.86744 L 650.08511 637.86744 L 650.08511 653.93372 L 620.08511 653.93372 Z" style="fill:rgb(89.0%,49.4%,39.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 620.08511 621.80116 L 650.08511 621.80116 L 650.08511 637.86744 L 620.08511 637.86744 Z" style="fill:rgb(92.5%,57.4%,45.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 620.08511 605.73488 L 650.08511 605.73488 L 650.08511 621.80116 L 620.08511 621.80116 Z" style="fill:rgb(94.2%,61.3%,48.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 620.08511 589.6686 L 650.08511 589.6686 L 650.08511 605.73488 L 620.08511 605.73488 Z" style="fill:rgb(95.7%,65.1%,51.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 620.08511 573.60232 L 650.08511 573.60232 L 650.08511 589.6686 L 620.08511 589.6686 Z" style="fill:rgb(72.6%,15.0%,19.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 620.08511 557.53604 L 650.08511 557.53604 L 650.08511 573.60232 L 620.08511 573.60232 Z" style="fill:rgb(66.7%,82.1%,89.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 620.08511 541.46977 L 650.08511 541.46977 L 650.08511 557.53604 L 620.08511 557.53604 Z" style="fill:rgb(87.1%,92.2%,95.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 620.08511 525.40349 L 650.08511 525.40349 L 650.08511 541.46977 L 620.08511 541.46977 Z" style="fill:rgb(97.8%,92.7%,89.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 620.08511 509.33721 L 650.08511 509.33721 L 650.08511 525.40349 L 620.08511 525.40349 Z" style="fill:rgb(92.1%,94.6%,96.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 620.08511 493.27093 L 650.08511 493.27093 L 650.08511 509.33721 L 620.08511 509.33721 Z" style="fill:rgb(97.5%,94.1%,92.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 620.08511 477.20465 L 650.08511 477.20465 L 650.08511 493.27093 L 620.08511 493.27093 Z" style="fill:rgb(87.4%,45.6%,36.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 620.08511 461.13837 L 650.08511 461.13837 L 650.08511 477.20465 L 620.08511 477.20465 Z" style="fill:rgb(92.9%,58.3%,46.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 620.08511 445.07209 L 650.08511 445.07209 L 650.08511 461.13837 L 620.08511 461.13837 Z" style="fill:rgb(62.3%,7.0%,15.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 620.08511 429.00581 L 650.08511 429.00581 L 650.08511 445.07209 L 620.08511 445.07209 Z" style="fill:rgb(90.2%,93.7%,95.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 620.08511 412.93953 L 650.08511 412.93953 L 650.08511 429.00581 L 620.08511 429.00581 Z" style="fill:rgb(71.1%,12.0%,18.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 620.08511 396.87325 L 650.08511 396.87325 L 650.08511 412.93953 L 620.08511 412.93953 Z" style="fill:rgb(81.5%,32.8%,27.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 620.08511 380.80697 L 650.08511 380.80697 L 650.08511 396.87325 L 620.08511 396.87325 Z" style="fill:rgb(97.4%,75.1%,64.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 620.08511 364.74069 L 650.08511 364.74069 L 650.08511 380.80697 L 620.08511 380.80697 Z" style="fill:rgb(97.3%,74.3%,63.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 620.08511 348.67441 L 650.08511 348.67441 L 650.08511 364.74069 L 620.08511 364.74069 Z" style="fill:rgb(98.3%,89.9%,85.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 620.08511 332.60813 L 650.08511 332.60813 L 650.08511 348.67441 L 620.08511 348.67441 Z" style="fill:rgb(83.0%,35.9%,29.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 620.08511 316.54185 L 650.08511 316.54185 L 650.08511 332.60813 L 620.08511 332.60813 Z" style="fill:rgb(75.3%,86.4%,92.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 620.08511 300.47557 L 650.08511 300.47557 L 650.08511 316.54185 L 620.08511 316.54185 Z" style="fill:rgb(72.7%,15.2%,19.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 620.08511 284.4093 L 650.08511 284.4093 L 650.08511 300.47557 L 620.08511 300.47557 Z" style="fill:rgb(86.5%,43.7%,34.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 620.08511 268.34302 L 650.08511 268.34302 L 650.08511 284.4093 L 620.08511 284.4093 Z" style="fill:rgb(98.2%,90.6%,86.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 620.08511 252.27674 L 650.08511 252.27674 L 650.08511 268.34302 L 620.08511 268.34302 Z" style="fill:rgb(86.9%,44.6%,35.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 620.08511 236.21046 L 650.08511 236.21046 L 650.08511 252.27674 L 620.08511 252.27674 Z" style="fill:rgb(98.6%,88.7%,82.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 620.08511 220.14418 L 650.08511 220.14418 L 650.08511 236.21046 L 620.08511 236.21046 Z" style="fill:rgb(64.5%,80.9%,89.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 620.08511 204.0779 L 650.08511 204.0779 L 650.08511 220.14418 L 620.08511 220.14418 Z" style="fill:rgb(98.9%,83.9%,75.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 620.08511 188.01162 L 650.08511 188.01162 L 650.08511 204.0779 L 620.08511 204.0779 Z" style="fill:rgb(86.8%,92.1%,95.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 620.08511 171.94534 L 650.08511 171.94534 L 650.08511 188.01162 L 620.08511 188.01162 Z" style="fill:rgb(96.9%,96.6%,96.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 620.08511 155.87906 L 650.08511 155.87906 L 650.08511 171.94534 L 620.08511 171.94534 Z" style="fill:rgb(79.1%,88.3%,93.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-32" d="M 620.08511 139.81278 L 650.08511 139.81278 L 650.08511 155.87906 L 620.08511 155.87906 Z" style="fill:rgb(8.4%,31.3%,55.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-33" d="M 620.08511 123.7465 L 650.08511 123.7465 L 650.08511 139.81278 L 620.08511 139.81278 Z" style="fill:rgb(19.3%,48.4%,71.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-34" d="M 620.08511 107.68022 L 650.08511 107.68022 L 650.08511 123.7465 L 620.08511 123.7465 Z" style="fill:rgb(94.2%,61.3%,48.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="ta3454bfdd4d24c5f902f58876b69aff8"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 497.9 649.9 L 497.9 662.0 L 585.1 662.0" id="36,0" style=""></path><path d="M 536.8 637.9 L 536.8 645.9 L 585.1 645.9" id="35,1" style=""></path><path d="M 536.8 637.9 L 536.8 629.8 L 585.1 629.8" id="35,2" style=""></path><path d="M 509.0 605.7 L 509.0 613.8 L 585.1 613.8" id="37,3" style=""></path><path d="M 509.0 605.7 L 509.0 597.7 L 585.1 597.7" id="37,4" style=""></path><path d="M 345.1 604.7 L 345.1 581.6 L 585.1 581.6" id="39,5" style=""></path><path d="M 515.9 557.5 L 515.9 565.6 L 585.1 565.6" id="40,6" style=""></path><path d="M 515.9 557.5 L 515.9 549.5 L 585.1 549.5" id="40,7" style=""></path><path d="M 399.5 545.5 L 399.5 533.4 L 585.1 533.4" id="41,8" style=""></path><path d="M 505.5 509.3 L 505.5 517.4 L 585.1 517.4" id="42,9" style=""></path><path d="M 505.5 509.3 L 505.5 501.3 L 585.1 501.3" id="42,10" style=""></path><path d="M 290.6 497.3 L 290.6 485.2 L 585.1 485.2" id="43,11" style=""></path><path d="M 415.9 461.1 L 415.9 469.2 L 585.1 469.2" id="45,12" style=""></path><path d="M 415.9 461.1 L 415.9 453.1 L 585.1 453.1" id="45,13" style=""></path><path d="M 439.1 425.0 L 439.1 437.0 L 585.1 437.0" id="47,14" style=""></path><path d="M 550.2 412.9 L 550.2 421.0 L 585.1 421.0" id="46,15" style=""></path><path d="M 550.2 412.9 L 550.2 404.9 L 585.1 404.9" id="46,16" style=""></path><path d="M 251.6 406.9 L 251.6 388.8 L 585.1 388.8" id="48,17" style=""></path><path d="M 504.5 364.7 L 504.5 372.8 L 585.1 372.8" id="50,18" style=""></path><path d="M 504.5 364.7 L 504.5 356.7 L 585.1 356.7" id="50,19" style=""></path><path d="M 500.3 352.7 L 500.3 340.6 L 585.1 340.6" id="51,20" style=""></path><path d="M 377.9 296.5 L 377.9 324.6 L 585.1 324.6" id="57,21" style=""></path><path d="M 573.1 300.5 L 573.1 308.5 L 585.1 308.5" id="52,22" style=""></path><path d="M 573.1 300.5 L 573.1 292.4 L 585.1 292.4" id="52,23" style=""></path><path d="M 543.9 288.4 L 543.9 276.4 L 585.1 276.4" id="53,24" style=""></path><path d="M 542.1 248.3 L 542.1 260.3 L 585.1 260.3" id="55,25" style=""></path><path d="M 555.5 236.2 L 555.5 244.2 L 585.1 244.2" id="54,26" style=""></path><path d="M 555.5 236.2 L 555.5 228.2 L 585.1 228.2" id="54,27" style=""></path><path d="M 356.0 204.1 L 356.0 212.1 L 585.1 212.1" id="58,28" style=""></path><path d="M 356.0 204.1 L 356.0 196.0 L 585.1 196.0" id="58,29" style=""></path><path d="M 410.8 171.9 L 410.8 180.0 L 585.1 180.0" id="59,30" style=""></path><path d="M 410.8 171.9 L 410.8 163.9 L 585.1 163.9" id="59,31" style=""></path><path d="M 498.4 139.8 L 498.4 147.8 L 585.1 147.8" id="63,32" style=""></path><path d="M 498.4 139.8 L 498.4 131.8 L 585.1 131.8" id="63,33" style=""></path><path d="M 53.3 315.0 L 53.3 115.7 L 585.1 115.7" id="68,34" style=""></path><path d="M 497.9 649.9 L 497.9 637.9 L 536.8 637.9" id="36,35" style=""></path><path d="M 476.1 627.8 L 476.1 649.9 L 497.9 649.9" id="38,36" style=""></path><path d="M 476.1 627.8 L 476.1 605.7 L 509.0 605.7" id="38,37" style=""></path><path d="M 345.1 604.7 L 345.1 627.8 L 476.1 627.8" id="39,38" style=""></path><path d="M 85.3 514.3 L 85.3 604.7 L 345.1 604.7" id="67,39" style=""></path><path d="M 399.5 545.5 L 399.5 557.5 L 515.9 557.5" id="41,40" style=""></path><path d="M 232.6 521.4 L 232.6 545.5 L 399.5 545.5" id="44,41" style=""></path><path d="M 290.6 497.3 L 290.6 509.3 L 505.5 509.3" id="43,42" style=""></path><path d="M 232.6 521.4 L 232.6 497.3 L 290.6 497.3" id="44,43" style=""></path><path d="M 150.1 423.9 L 150.1 521.4 L 232.6 521.4" id="66,44" style=""></path><path d="M 213.4 434.0 L 213.4 461.1 L 415.9 461.1" id="49,45" style=""></path><path d="M 439.1 425.0 L 439.1 412.9 L 550.2 412.9" id="47,46" style=""></path><path d="M 251.6 406.9 L 251.6 425.0 L 439.1 425.0" id="48,47" style=""></path><path d="M 213.4 434.0 L 213.4 406.9 L 251.6 406.9" id="49,48" style=""></path><path d="M 157.1 326.3 L 157.1 434.0 L 213.4 434.0" id="65,49" style=""></path><path d="M 500.3 352.7 L 500.3 364.7 L 504.5 364.7" id="51,50" style=""></path><path d="M 241.9 297.5 L 241.9 352.7 L 500.3 352.7" id="62,51" style=""></path><path d="M 543.9 288.4 L 543.9 300.5 L 573.1 300.5" id="53,52" style=""></path><path d="M 451.9 268.3 L 451.9 288.4 L 543.9 288.4" id="56,53" style=""></path><path d="M 542.1 248.3 L 542.1 236.2 L 555.5 236.2" id="55,54" style=""></path><path d="M 451.9 268.3 L 451.9 248.3 L 542.1 248.3" id="56,55" style=""></path><path d="M 377.9 296.5 L 377.9 268.3 L 451.9 268.3" id="57,56" style=""></path><path d="M 348.8 242.2 L 348.8 296.5 L 377.9 296.5" id="61,57" style=""></path><path d="M 352.7 188.0 L 352.7 204.1 L 356.0 204.1" id="60,58" style=""></path><path d="M 352.7 188.0 L 352.7 171.9 L 410.8 171.9" id="60,59" style=""></path><path d="M 348.8 242.2 L 348.8 188.0 L 352.7 188.0" id="61,60" style=""></path><path d="M 241.9 297.5 L 241.9 242.2 L 348.8 242.2" id="62,61" style=""></path><path d="M 241.2 218.6 L 241.2 297.5 L 241.9 297.5" id="64,62" style=""></path><path d="M 241.2 218.6 L 241.2 139.8 L 498.4 139.8" id="64,63" style=""></path><path d="M 157.1 326.3 L 157.1 218.6 L 241.2 218.6" id="65,64" style=""></path><path d="M 150.1 423.9 L 150.1 326.3 L 157.1 326.3" id="66,65" style=""></path><path d="M 85.3 514.3 L 85.3 423.9 L 150.1 423.9" id="67,66" style=""></path><path d="M 53.3 315.0 L 53.3 514.3 L 85.3 514.3" id="68,67" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(585.085,661.967)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(585.085,645.901)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(585.085,629.834)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(585.085,613.768)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(585.085,597.702)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(585.085,581.635)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(585.085,565.569)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(585.085,549.503)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(585.085,533.437)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(585.085,517.37)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(585.085,501.304)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(585.085,485.238)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r34</text></g><g class="toytree-TipLabel" transform="translate(585.085,469.172)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(585.085,453.105)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r33</text></g><g class="toytree-TipLabel" transform="translate(585.085,437.039)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r32</text></g><g class="toytree-TipLabel" transform="translate(585.085,420.973)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(585.085,404.906)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(585.085,388.84)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(585.085,372.774)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(585.085,356.708)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r30</text></g><g class="toytree-TipLabel" transform="translate(585.085,340.641)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(585.085,324.575)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(585.085,308.509)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r28</text></g><g class="toytree-TipLabel" transform="translate(585.085,292.442)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(585.085,276.376)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(585.085,260.31)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(585.085,244.244)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(585.085,228.177)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r29</text></g><g class="toytree-TipLabel" transform="translate(585.085,212.111)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(585.085,196.045)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(585.085,179.978)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(585.085,163.912)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r31</text></g><g class="toytree-TipLabel" transform="translate(585.085,147.846)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(585.085,131.78)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(585.085,115.713)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g></g></g><g id="t9609537062d441f2926643a61407cd38" class="toytree-Annotation-ColorScale" transform="translate(53.33163202604953,72.71336211728902)"><rect style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.75;fill:url(#t9609537062d441f2926643a61407cd38-gradient-0)" x="0.0" y="0" width="531.7534753800603" height="12.0"></rect><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="0.0" y1="12.0" x2="0.0" y2="17.0"></line><g transform="translate(0.0,17.0)"><text x="-3.3360000000000003" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="132.93836884501502" y1="12.0" x2="132.93836884501502" y2="17.0"></line><g transform="translate(132.93836884501502,17.0)"><text x="-11.676" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.25</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="265.87673769003015" y1="12.0" x2="265.87673769003015" y2="17.0"></line><g transform="translate(265.87673769003015,17.0)"><text x="-8.340000000000002" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="398.8151065350452" y1="12.0" x2="398.8151065350452" y2="17.0"></line><g transform="translate(398.8151065350452,17.0)"><text x="-11.676" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.75</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="531.7534753800603" y1="12.0" x2="531.7534753800603" y2="17.0"></line><g transform="translate(531.7534753800603,17.0)"><text x="-3.3360000000000003" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(265.87673769003015,-15.575)"><text x="-57.666000000000004" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Foraging proportion</text></g></g></g><g transform="translate(350.0,42.0)"><text x="-141.19000000000003" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Proportion of activity allocated to foraging</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tebb7c7fea5db4d45ac124aea5ede0aa3";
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
        })(modules["toyplot.coordinates.Axis"],"t7b23ca742c9b4d91a719b19796c14e37",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3662311330311116, "min": -3.018796108612182}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 600.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Applications

- Use the [PGLM analysis page](pcm-pglm.md) to examine coefficient estimates, convergence, dispersion, and uncertainty for supported fitting paths. In simulation studies, compare repeated estimates with the known generating values and report failures.
- Use [PGLS simulation](pcm-simulate-pgls.md) when the response is Gaussian and the effects are additive on its original scale.
- Use [multivariate simulation](pcm-simulate-multivariate.md) when the scientific question concerns joint evolutionary changes among continuous traits, rather than a response conditional on supplied predictors.
- Use [discrete CTMC simulation](pcm-simulate-discrete.md) when a binary or categorical trait itself evolves through transitions along branches. Binary PGLM responses are sampled at tips from latent probabilities; they do not supply a complete discrete transition history.

For repeated studies, keep the predictors fixed when assessing conditional regression performance, or regenerate them when predictor evolution is part of the experiment. Those choices answer different questions.

For repeated recovery experiments, follow [design a simulation study](pcm-simulation-study.md). Retain the generating settings and fitting diagnostics for every replicate.

## Validation

Independent latent-Gaussian and observation-distribution calculations check the response families, links, dispersion, and dependence between species. The recorded study includes both Gamma links and response distributions broader than the current fitting interface. Correct generation does not guarantee recovery by the approximate PGLM fitter; retain its convergence failures when evaluating performance.

Detailed evidence: [analytic validation record](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_simulation/results-pglm-analytic.json); [regression tests](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/tests/pcm/test_sim_pglm.py).

## References

- Grafen, A. (1989). [The phylogenetic regression](https://doi.org/10.1098/rstb.1989.0106). *Philosophical Transactions of the Royal Society B*, 326, 119–157. Regression with phylogenetic dependence.
- Pagel, M. (1999). [Inferring the historical patterns of biological evolution](https://doi.org/10.1038/44766). *Nature*, 401, 877–884. Covariance transformations and likelihood-based comparative inference.

These references explain the comparative framework. The latent Gaussian process, family parameterizations, and root conditioning for this implementation are specified explicitly above.
