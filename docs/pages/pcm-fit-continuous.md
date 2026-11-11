<div class="nb-md-page-hook" aria-hidden="true"></div>

# Fit continuous trait models: BM, OU, and EB

This notebook demonstrates fitting univariate continuous-trait models on a
phylogeny with `toytree.pcm.fit_continuous_ml()`. It focuses on model fitting
and comparison using AIC or AICc, then connects the selected model to ancestral
reconstruction. For simulation details, see [simulate continuous traits](pcm-simulate-continuous.md).

A continuous trait might be body size, a physiological measurement, or a
transformed ecological quantity. Related species tend to share part of their
history, so we model the expected **covariance among taxa**, rather than treat
all tip measurements as independent draws. BM, OU, and EB make different
assumptions about how that covariance accumulates along branches.


Related tutorials: [investigate ancestral states](pcm-asr-continuous.md).

## Theory background: what is each model asking?

- **Brownian motion (BM)** is a random walk with constant variance rate
  $\sigma^2$. A branch of duration t adds variance $\sigma^2t$. It is a useful
  reference model for accumulated change without a preferred direction;
  selecting BM does not establish a particular genetic mechanism of neutrality.
- **Ornstein–Uhlenbeck (OU)** adds a pull toward an optimum with strength
  $\alpha$. The influence of the initial state decays as $e^{-\alpha t}$.
  In this fitter the root is conditioned at the fitted optimum $\mu$; it does
  not estimate an independent root state and optimum or multiple regimes.
- **Early burst (EB)** lets the instantaneous variance rate change as
  $\sigma^2e^{rt}$, where time is measured from the root. Negative r describes
  slowing evolution, zero gives BM, and positive r describes acceleration.
  Although the model is named early burst, positive bounds also permit a
  late increase in rate.

These models are fitted by a Gaussian likelihood. For each candidate covariance,
the mean and diffusion scale are estimated; OU and EB additionally search over
alpha or r. Comparing them asks which covariance pattern best describes this
trait on this tree, not which evolutionary story has been proven.

The Brownian comparative framework follows [Felsenstein (1985)](#references); [Hansen (1997)](#references) develops OU adaptation models, and [Harmon et al. (2010)](#references) examine early-burst models in comparative data. The root conventions and parameter ranges used here are specified below.


```python
import numpy as np
import pandas as pd
import toyplot
import toytree

```


```python
np.set_printoptions(precision=4, suppress=True)

```

## Main demonstration: simulate a tree with continuous data "X"

We begin with a birth–death tree and a trait evolving under BM. Branch lengths are in Myr, the root state is 5 trait units, and the
diffusion variance rate is 0.7 trait²/Myr. Keeping these quantities separate
will help when we interpret a fitted mean and rate later.


```python
tree = toytree.rtree.birth_death_conditioned_tree(
    ntips=40,
    crown_age=3.0,
    seed=1234,
)
trait = tree.pcm.simulate_continuous_trait(
    model="BM",
    params=0.7,
    root_state=5.0,
    name="X",
    tips_only=True,
    seed=456,
)
tree = tree.set_node_data("X", trait, default=np.nan)
tree.get_node_data(["name", "X"]).head(10)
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
      <th>name</th>
      <th>X</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>r31</td>
      <td>4.908815</td>
    </tr>
    <tr>
      <th>1</th>
      <td>r3</td>
      <td>5.608468</td>
    </tr>
    <tr>
      <th>2</th>
      <td>r20</td>
      <td>5.266785</td>
    </tr>
    <tr>
      <th>3</th>
      <td>r14</td>
      <td>4.925744</td>
    </tr>
    <tr>
      <th>4</th>
      <td>r18</td>
      <td>4.953856</td>
    </tr>
    <tr>
      <th>5</th>
      <td>r24</td>
      <td>5.119485</td>
    </tr>
    <tr>
      <th>6</th>
      <td>r19</td>
      <td>5.627054</td>
    </tr>
    <tr>
      <th>7</th>
      <td>r36</td>
      <td>6.181490</td>
    </tr>
    <tr>
      <th>8</th>
      <td>r7</td>
      <td>6.383417</td>
    </tr>
    <tr>
      <th>9</th>
      <td>r11</td>
      <td>6.042183</td>
    </tr>
  </tbody>
</table>
</div>



### Visualize the observed trait

Closely related tips may share similar colors because some of their evolutionary
increments were inherited from the same ancestors. Other sister tips may differ
substantially. A single BM realization need not look uniformly smooth across
the whole tree. The color scale shows actual trait values, and branch lengths
show elapsed time; neither has been standardized for the plot.


```python
# Draw the tree, then attach trait markers and their color scale.
canvas, axes, mark = tree.draw(
    width=820, height=430, layout="d", scale_bar=True,
    tip_labels_style={"font-size": 10},
    label="Observed trait X on a birth–death tree; time in Myr",
)
trait_mark = tree.annotate.add_tip_markers(
    axes, color=("X", "BlueRed"), size=9,
)
tree.annotate.add_color_scale_from_annotation_marker(
    axes, trait_mark, side="height+", label="X",
);
```


<div class="toyplot" id="tdb5c5f2f539546b1bf438e19ae727bfa" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="430.0px" viewBox="0 0 820.0 430.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t8583f1e3e06547729cceab6e45c0d45c"><defs><linearGradient x1="0%" y1="100%" x2="0%" y2="0%" id="tbc1c15a89ba24662b63af769d6cf2156-gradient-0"><stop offset="0.0%" stop-color="rgb(2.0%,18.8%,38.0%)" stop-opacity="1.0"></stop><stop offset="0.39215686274509803%" stop-color="rgb(2.4%,19.7%,39.2%)" stop-opacity="1.0"></stop><stop offset="0.7843137254901961%" stop-color="rgb(2.8%,20.5%,40.3%)" stop-opacity="1.0"></stop><stop offset="1.1764705882352942%" stop-color="rgb(3.3%,21.3%,41.5%)" stop-opacity="1.0"></stop><stop offset="1.5686274509803921%" stop-color="rgb(3.7%,22.1%,42.7%)" stop-opacity="1.0"></stop><stop offset="1.9607843137254901%" stop-color="rgb(4.1%,23.0%,43.8%)" stop-opacity="1.0"></stop><stop offset="2.3529411764705883%" stop-color="rgb(4.5%,23.8%,45.0%)" stop-opacity="1.0"></stop><stop offset="2.7450980392156863%" stop-color="rgb(5.0%,24.6%,46.1%)" stop-opacity="1.0"></stop><stop offset="3.1372549019607843%" stop-color="rgb(5.4%,25.5%,47.3%)" stop-opacity="1.0"></stop><stop offset="3.5294117647058822%" stop-color="rgb(5.8%,26.3%,48.4%)" stop-opacity="1.0"></stop><stop offset="3.9215686274509802%" stop-color="rgb(6.3%,27.1%,49.6%)" stop-opacity="1.0"></stop><stop offset="4.313725490196078%" stop-color="rgb(6.7%,28.0%,50.7%)" stop-opacity="1.0"></stop><stop offset="4.705882352941177%" stop-color="rgb(7.1%,28.8%,51.9%)" stop-opacity="1.0"></stop><stop offset="5.098039215686274%" stop-color="rgb(7.6%,29.6%,53.0%)" stop-opacity="1.0"></stop><stop offset="5.490196078431373%" stop-color="rgb(8.0%,30.4%,54.2%)" stop-opacity="1.0"></stop><stop offset="5.88235294117647%" stop-color="rgb(8.4%,31.3%,55.3%)" stop-opacity="1.0"></stop><stop offset="6.2745098039215685%" stop-color="rgb(8.9%,32.1%,56.5%)" stop-opacity="1.0"></stop><stop offset="6.666666666666667%" stop-color="rgb(9.3%,32.9%,57.6%)" stop-opacity="1.0"></stop><stop offset="7.0588235294117645%" stop-color="rgb(9.7%,33.8%,58.8%)" stop-opacity="1.0"></stop><stop offset="7.450980392156863%" stop-color="rgb(10.1%,34.6%,60.0%)" stop-opacity="1.0"></stop><stop offset="7.8431372549019605%" stop-color="rgb(10.6%,35.4%,61.1%)" stop-opacity="1.0"></stop><stop offset="8.235294117647058%" stop-color="rgb(11.0%,36.3%,62.3%)" stop-opacity="1.0"></stop><stop offset="8.627450980392156%" stop-color="rgb(11.4%,37.1%,63.4%)" stop-opacity="1.0"></stop><stop offset="9.019607843137255%" stop-color="rgb(11.9%,37.9%,64.6%)" stop-opacity="1.0"></stop><stop offset="9.411764705882353%" stop-color="rgb(12.3%,38.8%,65.7%)" stop-opacity="1.0"></stop><stop offset="9.803921568627452%" stop-color="rgb(12.7%,39.6%,66.9%)" stop-opacity="1.0"></stop><stop offset="10.196078431372548%" stop-color="rgb(13.2%,40.3%,67.6%)" stop-opacity="1.0"></stop><stop offset="10.588235294117647%" stop-color="rgb(13.7%,41.0%,68.0%)" stop-opacity="1.0"></stop><stop offset="10.980392156862745%" stop-color="rgb(14.2%,41.7%,68.3%)" stop-opacity="1.0"></stop><stop offset="11.372549019607844%" stop-color="rgb(14.8%,42.4%,68.7%)" stop-opacity="1.0"></stop><stop offset="11.76470588235294%" stop-color="rgb(15.3%,43.1%,69.0%)" stop-opacity="1.0"></stop><stop offset="12.156862745098039%" stop-color="rgb(15.8%,43.8%,69.4%)" stop-opacity="1.0"></stop><stop offset="12.549019607843137%" stop-color="rgb(16.3%,44.5%,69.8%)" stop-opacity="1.0"></stop><stop offset="12.941176470588236%" stop-color="rgb(16.9%,45.2%,70.1%)" stop-opacity="1.0"></stop><stop offset="13.333333333333334%" stop-color="rgb(17.4%,45.9%,70.5%)" stop-opacity="1.0"></stop><stop offset="13.72549019607843%" stop-color="rgb(17.9%,46.6%,70.8%)" stop-opacity="1.0"></stop><stop offset="14.117647058823529%" stop-color="rgb(18.4%,47.3%,71.2%)" stop-opacity="1.0"></stop><stop offset="14.509803921568627%" stop-color="rgb(19.0%,48.0%,71.5%)" stop-opacity="1.0"></stop><stop offset="14.901960784313726%" stop-color="rgb(19.5%,48.7%,71.9%)" stop-opacity="1.0"></stop><stop offset="15.294117647058822%" stop-color="rgb(20.0%,49.3%,72.2%)" stop-opacity="1.0"></stop><stop offset="15.686274509803921%" stop-color="rgb(20.5%,50.0%,72.6%)" stop-opacity="1.0"></stop><stop offset="16.07843137254902%" stop-color="rgb(21.0%,50.7%,72.9%)" stop-opacity="1.0"></stop><stop offset="16.470588235294116%" stop-color="rgb(21.6%,51.4%,73.3%)" stop-opacity="1.0"></stop><stop offset="16.862745098039216%" stop-color="rgb(22.1%,52.1%,73.6%)" stop-opacity="1.0"></stop><stop offset="17.254901960784313%" stop-color="rgb(22.6%,52.8%,74.0%)" stop-opacity="1.0"></stop><stop offset="17.647058823529413%" stop-color="rgb(23.1%,53.5%,74.3%)" stop-opacity="1.0"></stop><stop offset="18.03921568627451%" stop-color="rgb(23.7%,54.2%,74.7%)" stop-opacity="1.0"></stop><stop offset="18.431372549019606%" stop-color="rgb(24.2%,54.9%,75.1%)" stop-opacity="1.0"></stop><stop offset="18.823529411764707%" stop-color="rgb(24.7%,55.6%,75.4%)" stop-opacity="1.0"></stop><stop offset="19.215686274509803%" stop-color="rgb(25.2%,56.3%,75.8%)" stop-opacity="1.0"></stop><stop offset="19.607843137254903%" stop-color="rgb(25.8%,57.0%,76.1%)" stop-opacity="1.0"></stop><stop offset="20.0%" stop-color="rgb(26.3%,57.6%,76.5%)" stop-opacity="1.0"></stop><stop offset="20.392156862745097%" stop-color="rgb(27.5%,58.4%,76.9%)" stop-opacity="1.0"></stop><stop offset="20.784313725490197%" stop-color="rgb(28.7%,59.2%,77.3%)" stop-opacity="1.0"></stop><stop offset="21.176470588235293%" stop-color="rgb(29.9%,60.0%,77.7%)" stop-opacity="1.0"></stop><stop offset="21.56862745098039%" stop-color="rgb(31.1%,60.7%,78.1%)" stop-opacity="1.0"></stop><stop offset="21.96078431372549%" stop-color="rgb(32.3%,61.5%,78.5%)" stop-opacity="1.0"></stop><stop offset="22.352941176470587%" stop-color="rgb(33.6%,62.3%,79.0%)" stop-opacity="1.0"></stop><stop offset="22.745098039215687%" stop-color="rgb(34.8%,63.0%,79.4%)" stop-opacity="1.0"></stop><stop offset="23.137254901960784%" stop-color="rgb(36.0%,63.8%,79.8%)" stop-opacity="1.0"></stop><stop offset="23.52941176470588%" stop-color="rgb(37.2%,64.6%,80.2%)" stop-opacity="1.0"></stop><stop offset="23.92156862745098%" stop-color="rgb(38.4%,65.3%,80.6%)" stop-opacity="1.0"></stop><stop offset="24.313725490196077%" stop-color="rgb(39.6%,66.1%,81.0%)" stop-opacity="1.0"></stop><stop offset="24.705882352941178%" stop-color="rgb(40.9%,66.9%,81.5%)" stop-opacity="1.0"></stop><stop offset="25.098039215686274%" stop-color="rgb(42.1%,67.6%,81.9%)" stop-opacity="1.0"></stop><stop offset="25.49019607843137%" stop-color="rgb(43.3%,68.4%,82.3%)" stop-opacity="1.0"></stop><stop offset="25.88235294117647%" stop-color="rgb(44.5%,69.2%,82.7%)" stop-opacity="1.0"></stop><stop offset="26.274509803921568%" stop-color="rgb(45.7%,70.0%,83.1%)" stop-opacity="1.0"></stop><stop offset="26.666666666666668%" stop-color="rgb(46.9%,70.7%,83.5%)" stop-opacity="1.0"></stop><stop offset="27.058823529411764%" stop-color="rgb(48.1%,71.5%,83.9%)" stop-opacity="1.0"></stop><stop offset="27.45098039215686%" stop-color="rgb(49.4%,72.3%,84.4%)" stop-opacity="1.0"></stop><stop offset="27.84313725490196%" stop-color="rgb(50.6%,73.0%,84.8%)" stop-opacity="1.0"></stop><stop offset="28.235294117647058%" stop-color="rgb(51.8%,73.8%,85.2%)" stop-opacity="1.0"></stop><stop offset="28.627450980392158%" stop-color="rgb(53.0%,74.6%,85.6%)" stop-opacity="1.0"></stop><stop offset="29.019607843137255%" stop-color="rgb(54.2%,75.3%,86.0%)" stop-opacity="1.0"></stop><stop offset="29.41176470588235%" stop-color="rgb(55.4%,76.1%,86.4%)" stop-opacity="1.0"></stop><stop offset="29.80392156862745%" stop-color="rgb(56.6%,76.9%,86.9%)" stop-opacity="1.0"></stop><stop offset="30.19607843137255%" stop-color="rgb(57.7%,77.5%,87.2%)" stop-opacity="1.0"></stop><stop offset="30.588235294117645%" stop-color="rgb(58.7%,78.0%,87.5%)" stop-opacity="1.0"></stop><stop offset="30.980392156862745%" stop-color="rgb(59.7%,78.5%,87.8%)" stop-opacity="1.0"></stop><stop offset="31.372549019607842%" stop-color="rgb(60.6%,79.0%,88.0%)" stop-opacity="1.0"></stop><stop offset="31.764705882352942%" stop-color="rgb(61.6%,79.5%,88.3%)" stop-opacity="1.0"></stop><stop offset="32.15686274509804%" stop-color="rgb(62.6%,80.0%,88.6%)" stop-opacity="1.0"></stop><stop offset="32.549019607843135%" stop-color="rgb(63.6%,80.5%,88.9%)" stop-opacity="1.0"></stop><stop offset="32.94117647058823%" stop-color="rgb(64.5%,80.9%,89.1%)" stop-opacity="1.0"></stop><stop offset="33.333333333333336%" stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0"></stop><stop offset="33.72549019607843%" stop-color="rgb(66.5%,81.9%,89.7%)" stop-opacity="1.0"></stop><stop offset="34.11764705882353%" stop-color="rgb(67.4%,82.4%,90.0%)" stop-opacity="1.0"></stop><stop offset="34.509803921568626%" stop-color="rgb(68.4%,82.9%,90.2%)" stop-opacity="1.0"></stop><stop offset="34.90196078431372%" stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0"></stop><stop offset="35.294117647058826%" stop-color="rgb(70.3%,83.9%,90.8%)" stop-opacity="1.0"></stop><stop offset="35.68627450980392%" stop-color="rgb(71.3%,84.4%,91.1%)" stop-opacity="1.0"></stop><stop offset="36.07843137254902%" stop-color="rgb(72.3%,84.9%,91.3%)" stop-opacity="1.0"></stop><stop offset="36.470588235294116%" stop-color="rgb(73.2%,85.4%,91.6%)" stop-opacity="1.0"></stop><stop offset="36.86274509803921%" stop-color="rgb(74.2%,85.9%,91.9%)" stop-opacity="1.0"></stop><stop offset="37.254901960784316%" stop-color="rgb(75.2%,86.4%,92.2%)" stop-opacity="1.0"></stop><stop offset="37.64705882352941%" stop-color="rgb(76.1%,86.9%,92.5%)" stop-opacity="1.0"></stop><stop offset="38.03921568627451%" stop-color="rgb(77.1%,87.3%,92.7%)" stop-opacity="1.0"></stop><stop offset="38.431372549019606%" stop-color="rgb(78.1%,87.8%,93.0%)" stop-opacity="1.0"></stop><stop offset="38.8235294117647%" stop-color="rgb(79.1%,88.3%,93.3%)" stop-opacity="1.0"></stop><stop offset="39.21568627450981%" stop-color="rgb(80.0%,88.8%,93.6%)" stop-opacity="1.0"></stop><stop offset="39.6078431372549%" stop-color="rgb(81.0%,89.3%,93.8%)" stop-opacity="1.0"></stop><stop offset="40.0%" stop-color="rgb(82.0%,89.8%,94.1%)" stop-opacity="1.0"></stop><stop offset="40.3921568627451%" stop-color="rgb(82.5%,90.1%,94.2%)" stop-opacity="1.0"></stop><stop offset="40.78431372549019%" stop-color="rgb(83.1%,90.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="41.1764705882353%" stop-color="rgb(83.7%,90.6%,94.4%)" stop-opacity="1.0"></stop><stop offset="41.568627450980394%" stop-color="rgb(84.3%,90.9%,94.5%)" stop-opacity="1.0"></stop><stop offset="41.96078431372549%" stop-color="rgb(84.9%,91.2%,94.7%)" stop-opacity="1.0"></stop><stop offset="42.35294117647059%" stop-color="rgb(85.5%,91.5%,94.8%)" stop-opacity="1.0"></stop><stop offset="42.745098039215684%" stop-color="rgb(86.1%,91.7%,94.9%)" stop-opacity="1.0"></stop><stop offset="43.13725490196078%" stop-color="rgb(86.6%,92.0%,95.0%)" stop-opacity="1.0"></stop><stop offset="43.529411764705884%" stop-color="rgb(87.2%,92.3%,95.1%)" stop-opacity="1.0"></stop><stop offset="43.92156862745098%" stop-color="rgb(87.8%,92.6%,95.2%)" stop-opacity="1.0"></stop><stop offset="44.31372549019608%" stop-color="rgb(88.4%,92.8%,95.3%)" stop-opacity="1.0"></stop><stop offset="44.705882352941174%" stop-color="rgb(89.0%,93.1%,95.4%)" stop-opacity="1.0"></stop><stop offset="45.09803921568627%" stop-color="rgb(89.6%,93.4%,95.5%)" stop-opacity="1.0"></stop><stop offset="45.490196078431374%" stop-color="rgb(90.1%,93.7%,95.6%)" stop-opacity="1.0"></stop><stop offset="45.88235294117647%" stop-color="rgb(90.7%,94.0%,95.7%)" stop-opacity="1.0"></stop><stop offset="46.27450980392157%" stop-color="rgb(91.3%,94.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="46.666666666666664%" stop-color="rgb(91.9%,94.5%,95.9%)" stop-opacity="1.0"></stop><stop offset="47.05882352941176%" stop-color="rgb(92.5%,94.8%,96.1%)" stop-opacity="1.0"></stop><stop offset="47.450980392156865%" stop-color="rgb(93.1%,95.1%,96.2%)" stop-opacity="1.0"></stop><stop offset="47.84313725490196%" stop-color="rgb(93.6%,95.3%,96.3%)" stop-opacity="1.0"></stop><stop offset="48.23529411764706%" stop-color="rgb(94.2%,95.6%,96.4%)" stop-opacity="1.0"></stop><stop offset="48.627450980392155%" stop-color="rgb(94.8%,95.9%,96.5%)" stop-opacity="1.0"></stop><stop offset="49.01960784313725%" stop-color="rgb(95.4%,96.2%,96.6%)" stop-opacity="1.0"></stop><stop offset="49.411764705882355%" stop-color="rgb(96.0%,96.4%,96.7%)" stop-opacity="1.0"></stop><stop offset="49.80392156862745%" stop-color="rgb(96.6%,96.7%,96.8%)" stop-opacity="1.0"></stop><stop offset="50.19607843137255%" stop-color="rgb(96.9%,96.6%,96.5%)" stop-opacity="1.0"></stop><stop offset="50.588235294117645%" stop-color="rgb(97.0%,96.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="50.98039215686274%" stop-color="rgb(97.1%,95.8%,95.0%)" stop-opacity="1.0"></stop><stop offset="51.372549019607845%" stop-color="rgb(97.2%,95.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="51.76470588235294%" stop-color="rgb(97.3%,94.9%,93.5%)" stop-opacity="1.0"></stop><stop offset="52.15686274509804%" stop-color="rgb(97.4%,94.5%,92.8%)" stop-opacity="1.0"></stop><stop offset="52.549019607843135%" stop-color="rgb(97.5%,94.1%,92.1%)" stop-opacity="1.0"></stop><stop offset="52.94117647058823%" stop-color="rgb(97.6%,93.6%,91.3%)" stop-opacity="1.0"></stop><stop offset="53.333333333333336%" stop-color="rgb(97.6%,93.2%,90.6%)" stop-opacity="1.0"></stop><stop offset="53.72549019607843%" stop-color="rgb(97.7%,92.8%,89.9%)" stop-opacity="1.0"></stop><stop offset="54.11764705882353%" stop-color="rgb(97.8%,92.3%,89.1%)" stop-opacity="1.0"></stop><stop offset="54.509803921568626%" stop-color="rgb(97.9%,91.9%,88.4%)" stop-opacity="1.0"></stop><stop offset="54.90196078431372%" stop-color="rgb(98.0%,91.5%,87.6%)" stop-opacity="1.0"></stop><stop offset="55.294117647058826%" stop-color="rgb(98.1%,91.0%,86.9%)" stop-opacity="1.0"></stop><stop offset="55.68627450980392%" stop-color="rgb(98.2%,90.6%,86.2%)" stop-opacity="1.0"></stop><stop offset="56.07843137254902%" stop-color="rgb(98.3%,90.2%,85.4%)" stop-opacity="1.0"></stop><stop offset="56.470588235294116%" stop-color="rgb(98.4%,89.8%,84.7%)" stop-opacity="1.0"></stop><stop offset="56.86274509803921%" stop-color="rgb(98.5%,89.3%,83.9%)" stop-opacity="1.0"></stop><stop offset="57.254901960784316%" stop-color="rgb(98.6%,88.9%,83.2%)" stop-opacity="1.0"></stop><stop offset="57.64705882352941%" stop-color="rgb(98.7%,88.5%,82.5%)" stop-opacity="1.0"></stop><stop offset="58.03921568627451%" stop-color="rgb(98.8%,88.0%,81.7%)" stop-opacity="1.0"></stop><stop offset="58.431372549019606%" stop-color="rgb(98.8%,87.6%,81.0%)" stop-opacity="1.0"></stop><stop offset="58.8235294117647%" stop-color="rgb(98.9%,87.2%,80.3%)" stop-opacity="1.0"></stop><stop offset="59.2156862745098%" stop-color="rgb(99.0%,86.7%,79.5%)" stop-opacity="1.0"></stop><stop offset="59.6078431372549%" stop-color="rgb(99.1%,86.3%,78.8%)" stop-opacity="1.0"></stop><stop offset="60.0%" stop-color="rgb(99.2%,85.9%,78.0%)" stop-opacity="1.0"></stop><stop offset="60.3921568627451%" stop-color="rgb(99.1%,85.1%,77.0%)" stop-opacity="1.0"></stop><stop offset="60.78431372549019%" stop-color="rgb(98.9%,84.2%,75.9%)" stop-opacity="1.0"></stop><stop offset="61.17647058823529%" stop-color="rgb(98.8%,83.4%,74.9%)" stop-opacity="1.0"></stop><stop offset="61.568627450980394%" stop-color="rgb(98.7%,82.6%,73.8%)" stop-opacity="1.0"></stop><stop offset="61.96078431372549%" stop-color="rgb(98.5%,81.7%,72.7%)" stop-opacity="1.0"></stop><stop offset="62.35294117647059%" stop-color="rgb(98.4%,80.9%,71.7%)" stop-opacity="1.0"></stop><stop offset="62.745098039215684%" stop-color="rgb(98.2%,80.1%,70.6%)" stop-opacity="1.0"></stop><stop offset="63.13725490196078%" stop-color="rgb(98.1%,79.2%,69.6%)" stop-opacity="1.0"></stop><stop offset="63.529411764705884%" stop-color="rgb(98.0%,78.4%,68.5%)" stop-opacity="1.0"></stop><stop offset="63.92156862745098%" stop-color="rgb(97.8%,77.6%,67.4%)" stop-opacity="1.0"></stop><stop offset="64.31372549019608%" stop-color="rgb(97.7%,76.7%,66.4%)" stop-opacity="1.0"></stop><stop offset="64.70588235294117%" stop-color="rgb(97.6%,75.9%,65.3%)" stop-opacity="1.0"></stop><stop offset="65.09803921568627%" stop-color="rgb(97.4%,75.1%,64.2%)" stop-opacity="1.0"></stop><stop offset="65.49019607843137%" stop-color="rgb(97.3%,74.3%,63.2%)" stop-opacity="1.0"></stop><stop offset="65.88235294117646%" stop-color="rgb(97.1%,73.4%,62.1%)" stop-opacity="1.0"></stop><stop offset="66.27450980392157%" stop-color="rgb(97.0%,72.6%,61.1%)" stop-opacity="1.0"></stop><stop offset="66.66666666666667%" stop-color="rgb(96.9%,71.8%,60.0%)" stop-opacity="1.0"></stop><stop offset="67.05882352941177%" stop-color="rgb(96.7%,70.9%,58.9%)" stop-opacity="1.0"></stop><stop offset="67.45098039215686%" stop-color="rgb(96.6%,70.1%,57.9%)" stop-opacity="1.0"></stop><stop offset="67.84313725490196%" stop-color="rgb(96.4%,69.3%,56.8%)" stop-opacity="1.0"></stop><stop offset="68.23529411764706%" stop-color="rgb(96.3%,68.4%,55.8%)" stop-opacity="1.0"></stop><stop offset="68.62745098039215%" stop-color="rgb(96.2%,67.6%,54.7%)" stop-opacity="1.0"></stop><stop offset="69.01960784313725%" stop-color="rgb(96.0%,66.8%,53.6%)" stop-opacity="1.0"></stop><stop offset="69.41176470588235%" stop-color="rgb(95.9%,66.0%,52.6%)" stop-opacity="1.0"></stop><stop offset="69.80392156862744%" stop-color="rgb(95.8%,65.1%,51.5%)" stop-opacity="1.0"></stop><stop offset="70.19607843137254%" stop-color="rgb(95.5%,64.2%,50.6%)" stop-opacity="1.0"></stop><stop offset="70.58823529411765%" stop-color="rgb(95.0%,63.1%,49.8%)" stop-opacity="1.0"></stop><stop offset="70.98039215686275%" stop-color="rgb(94.5%,62.1%,48.9%)" stop-opacity="1.0"></stop><stop offset="71.37254901960785%" stop-color="rgb(94.1%,61.0%,48.1%)" stop-opacity="1.0"></stop><stop offset="71.76470588235294%" stop-color="rgb(93.6%,59.9%,47.3%)" stop-opacity="1.0"></stop><stop offset="72.15686274509804%" stop-color="rgb(93.1%,58.9%,46.5%)" stop-opacity="1.0"></stop><stop offset="72.54901960784314%" stop-color="rgb(92.7%,57.8%,45.7%)" stop-opacity="1.0"></stop><stop offset="72.94117647058823%" stop-color="rgb(92.2%,56.7%,44.9%)" stop-opacity="1.0"></stop><stop offset="73.33333333333333%" stop-color="rgb(91.8%,55.7%,44.1%)" stop-opacity="1.0"></stop><stop offset="73.72549019607843%" stop-color="rgb(91.3%,54.6%,43.2%)" stop-opacity="1.0"></stop><stop offset="74.11764705882352%" stop-color="rgb(90.8%,53.6%,42.4%)" stop-opacity="1.0"></stop><stop offset="74.50980392156863%" stop-color="rgb(90.4%,52.5%,41.6%)" stop-opacity="1.0"></stop><stop offset="74.90196078431373%" stop-color="rgb(89.9%,51.4%,40.8%)" stop-opacity="1.0"></stop><stop offset="75.29411764705883%" stop-color="rgb(89.5%,50.4%,40.0%)" stop-opacity="1.0"></stop><stop offset="75.68627450980392%" stop-color="rgb(89.0%,49.3%,39.2%)" stop-opacity="1.0"></stop><stop offset="76.07843137254902%" stop-color="rgb(88.5%,48.3%,38.3%)" stop-opacity="1.0"></stop><stop offset="76.47058823529412%" stop-color="rgb(88.1%,47.2%,37.5%)" stop-opacity="1.0"></stop><stop offset="76.86274509803921%" stop-color="rgb(87.6%,46.1%,36.7%)" stop-opacity="1.0"></stop><stop offset="77.25490196078431%" stop-color="rgb(87.2%,45.1%,35.9%)" stop-opacity="1.0"></stop><stop offset="77.6470588235294%" stop-color="rgb(86.7%,44.0%,35.1%)" stop-opacity="1.0"></stop><stop offset="78.0392156862745%" stop-color="rgb(86.2%,43.0%,34.3%)" stop-opacity="1.0"></stop><stop offset="78.43137254901961%" stop-color="rgb(85.8%,41.9%,33.5%)" stop-opacity="1.0"></stop><stop offset="78.82352941176471%" stop-color="rgb(85.3%,40.8%,32.6%)" stop-opacity="1.0"></stop><stop offset="79.2156862745098%" stop-color="rgb(84.8%,39.8%,31.8%)" stop-opacity="1.0"></stop><stop offset="79.6078431372549%" stop-color="rgb(84.4%,38.7%,31.0%)" stop-opacity="1.0"></stop><stop offset="80.0%" stop-color="rgb(83.9%,37.6%,30.2%)" stop-opacity="1.0"></stop><stop offset="80.3921568627451%" stop-color="rgb(83.4%,36.5%,29.7%)" stop-opacity="1.0"></stop><stop offset="80.7843137254902%" stop-color="rgb(82.8%,35.4%,29.2%)" stop-opacity="1.0"></stop><stop offset="81.17647058823529%" stop-color="rgb(82.3%,34.3%,28.6%)" stop-opacity="1.0"></stop><stop offset="81.56862745098039%" stop-color="rgb(81.7%,33.2%,28.1%)" stop-opacity="1.0"></stop><stop offset="81.96078431372548%" stop-color="rgb(81.2%,32.1%,27.6%)" stop-opacity="1.0"></stop><stop offset="82.3529411764706%" stop-color="rgb(80.6%,31.0%,27.1%)" stop-opacity="1.0"></stop><stop offset="82.74509803921569%" stop-color="rgb(80.0%,29.9%,26.5%)" stop-opacity="1.0"></stop><stop offset="83.13725490196079%" stop-color="rgb(79.5%,28.8%,26.0%)" stop-opacity="1.0"></stop><stop offset="83.52941176470588%" stop-color="rgb(78.9%,27.7%,25.5%)" stop-opacity="1.0"></stop><stop offset="83.92156862745098%" stop-color="rgb(78.4%,26.6%,25.0%)" stop-opacity="1.0"></stop><stop offset="84.31372549019608%" stop-color="rgb(77.8%,25.5%,24.4%)" stop-opacity="1.0"></stop><stop offset="84.70588235294117%" stop-color="rgb(77.3%,24.4%,23.9%)" stop-opacity="1.0"></stop><stop offset="85.09803921568627%" stop-color="rgb(76.7%,23.3%,23.4%)" stop-opacity="1.0"></stop><stop offset="85.49019607843137%" stop-color="rgb(76.2%,22.1%,22.9%)" stop-opacity="1.0"></stop><stop offset="85.88235294117646%" stop-color="rgb(75.6%,21.0%,22.4%)" stop-opacity="1.0"></stop><stop offset="86.27450980392156%" stop-color="rgb(75.1%,19.9%,21.8%)" stop-opacity="1.0"></stop><stop offset="86.66666666666667%" stop-color="rgb(74.5%,18.8%,21.3%)" stop-opacity="1.0"></stop><stop offset="87.05882352941177%" stop-color="rgb(74.0%,17.7%,20.8%)" stop-opacity="1.0"></stop><stop offset="87.45098039215686%" stop-color="rgb(73.4%,16.6%,20.3%)" stop-opacity="1.0"></stop><stop offset="87.84313725490196%" stop-color="rgb(72.8%,15.5%,19.7%)" stop-opacity="1.0"></stop><stop offset="88.23529411764706%" stop-color="rgb(72.3%,14.4%,19.2%)" stop-opacity="1.0"></stop><stop offset="88.62745098039215%" stop-color="rgb(71.7%,13.3%,18.7%)" stop-opacity="1.0"></stop><stop offset="89.01960784313725%" stop-color="rgb(71.2%,12.2%,18.2%)" stop-opacity="1.0"></stop><stop offset="89.41176470588235%" stop-color="rgb(70.6%,11.1%,17.6%)" stop-opacity="1.0"></stop><stop offset="89.80392156862744%" stop-color="rgb(70.1%,10.0%,17.1%)" stop-opacity="1.0"></stop><stop offset="90.19607843137254%" stop-color="rgb(69.2%,9.2%,16.8%)" stop-opacity="1.0"></stop><stop offset="90.58823529411765%" stop-color="rgb(68.1%,8.9%,16.6%)" stop-opacity="1.0"></stop><stop offset="90.98039215686275%" stop-color="rgb(66.9%,8.5%,16.4%)" stop-opacity="1.0"></stop><stop offset="91.37254901960785%" stop-color="rgb(65.8%,8.1%,16.2%)" stop-opacity="1.0"></stop><stop offset="91.76470588235294%" stop-color="rgb(64.6%,7.8%,16.0%)" stop-opacity="1.0"></stop><stop offset="92.15686274509804%" stop-color="rgb(63.5%,7.4%,15.8%)" stop-opacity="1.0"></stop><stop offset="92.54901960784314%" stop-color="rgb(62.3%,7.0%,15.7%)" stop-opacity="1.0"></stop><stop offset="92.94117647058823%" stop-color="rgb(61.2%,6.6%,15.5%)" stop-opacity="1.0"></stop><stop offset="93.33333333333333%" stop-color="rgb(60.0%,6.3%,15.3%)" stop-opacity="1.0"></stop><stop offset="93.72549019607843%" stop-color="rgb(58.8%,5.9%,15.1%)" stop-opacity="1.0"></stop><stop offset="94.11764705882352%" stop-color="rgb(57.7%,5.5%,14.9%)" stop-opacity="1.0"></stop><stop offset="94.50980392156863%" stop-color="rgb(56.5%,5.2%,14.7%)" stop-opacity="1.0"></stop><stop offset="94.90196078431373%" stop-color="rgb(55.4%,4.8%,14.6%)" stop-opacity="1.0"></stop><stop offset="95.29411764705883%" stop-color="rgb(54.2%,4.4%,14.4%)" stop-opacity="1.0"></stop><stop offset="95.68627450980392%" stop-color="rgb(53.1%,4.1%,14.2%)" stop-opacity="1.0"></stop><stop offset="96.07843137254902%" stop-color="rgb(51.9%,3.7%,14.0%)" stop-opacity="1.0"></stop><stop offset="96.47058823529412%" stop-color="rgb(50.8%,3.3%,13.8%)" stop-opacity="1.0"></stop><stop offset="96.86274509803921%" stop-color="rgb(49.6%,3.0%,13.6%)" stop-opacity="1.0"></stop><stop offset="97.25490196078431%" stop-color="rgb(48.5%,2.6%,13.4%)" stop-opacity="1.0"></stop><stop offset="97.6470588235294%" stop-color="rgb(47.3%,2.2%,13.3%)" stop-opacity="1.0"></stop><stop offset="98.0392156862745%" stop-color="rgb(46.2%,1.8%,13.1%)" stop-opacity="1.0"></stop><stop offset="98.43137254901961%" stop-color="rgb(45.0%,1.5%,12.9%)" stop-opacity="1.0"></stop><stop offset="98.82352941176471%" stop-color="rgb(43.9%,1.1%,12.7%)" stop-opacity="1.0"></stop><stop offset="99.2156862745098%" stop-color="rgb(42.7%,0.7%,12.5%)" stop-opacity="1.0"></stop><stop offset="99.6078431372549%" stop-color="rgb(41.5%,0.4%,12.3%)" stop-opacity="1.0"></stop><stop offset="100.0%" stop-color="rgb(40.4%,0.0%,12.2%)" stop-opacity="1.0"></stop></linearGradient></defs><g class="toyplot-coordinates-Cartesian" id="tc6032b441a2a406e9b81cd2b7e53fb4a"><clipPath id="tcbabd0155de94e1983ab5926786d392e"><rect x="34.99283991453387" y="50.0" width="720.0" height="330.0"></rect></clipPath><g clip-path="url(#tcbabd0155de94e1983ab5926786d392e)"></g><g class="toyplot-coordinates-Axis" id="t8624f046b28f429bb8be84ffdad29154" transform="translate(34.99283991453387,380.0)rotate(-90.0)"><line x1="29.311316790591633" y1="0" x2="300.5393895755004" y2="0" style=""></line><g><line x1="29.311316790591633" y1="0" x2="29.311316790591633" y2="5.0" style=""></line><line x1="119.72067438556122" y1="0" x2="119.72067438556122" y2="5.0" style=""></line><line x1="210.13003198053082" y1="0" x2="210.13003198053082" y2="5.0" style=""></line><line x1="300.5393895755004" y1="0" x2="300.5393895755004" y2="5.0" style=""></line></g><g><g transform="translate(29.311316790591633,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(119.72067438556122,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(210.13003198053082,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(300.5393895755004,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="ta43ae6b3e01b44869133672068ea5208"><clipPath id="t8c88f300394f49cfbc18071d9d60f461"><rect x="35.0" y="35.0" width="750.0" height="360.0"></rect></clipPath><g clip-path="url(#t8c88f300394f49cfbc18071d9d60f461)"><g class="toytree-mark-Toytree" id="t6a12feee791d49a79d772ac39506f597"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 64.2 324.8 L 56.0 324.8 L 56.0 350.7" id="40,0" style=""></path><path d="M 64.2 324.8 L 72.4 324.8 L 72.4 350.7" id="40,1" style=""></path><path d="M 103.2 329.2 L 88.8 329.2 L 88.8 350.7" id="43,2" style=""></path><path d="M 117.6 333.5 L 105.3 333.5 L 105.3 350.7" id="42,3" style=""></path><path d="M 129.9 339.9 L 121.7 339.9 L 121.7 350.7" id="41,4" style=""></path><path d="M 129.9 339.9 L 138.1 339.9 L 138.1 350.7" id="41,5" style=""></path><path d="M 162.8 345.4 L 154.6 345.4 L 154.6 350.7" id="45,6" style=""></path><path d="M 162.8 345.4 L 171.0 345.4 L 171.0 350.7" id="45,7" style=""></path><path d="M 175.1 301.9 L 187.4 301.9 L 187.4 350.7" id="46,8" style=""></path><path d="M 189.5 255.9 L 203.8 255.9 L 203.8 350.7" id="47,9" style=""></path><path d="M 178.4 161.0 L 220.3 161.0 L 220.3 350.7" id="49,10" style=""></path><path d="M 249.0 242.1 L 236.7 242.1 L 236.7 350.7" id="51,11" style=""></path><path d="M 261.3 326.0 L 253.1 326.0 L 253.1 350.7" id="50,12" style=""></path><path d="M 261.3 326.0 L 269.6 326.0 L 269.6 350.7" id="50,13" style=""></path><path d="M 294.2 272.4 L 286.0 272.4 L 286.0 350.7" id="52,14" style=""></path><path d="M 294.2 272.4 L 302.4 272.4 L 302.4 350.7" id="52,15" style=""></path><path d="M 336.3 192.0 L 318.8 192.0 L 318.8 350.7" id="58,16" style=""></path><path d="M 353.8 258.9 L 335.3 258.9 L 335.3 350.7" id="57,17" style=""></path><path d="M 359.9 324.6 L 351.7 324.6 L 351.7 350.7" id="55,18" style=""></path><path d="M 359.9 324.6 L 368.1 324.6 L 368.1 350.7" id="55,19" style=""></path><path d="M 372.2 318.1 L 384.6 318.1 L 384.6 350.7" id="56,20" style=""></path><path d="M 409.2 318.0 L 401.0 318.0 L 401.0 350.7" id="59,21" style=""></path><path d="M 409.2 318.0 L 417.4 318.0 L 417.4 350.7" id="59,22" style=""></path><path d="M 421.5 261.5 L 433.8 261.5 L 433.8 350.7" id="60,23" style=""></path><path d="M 464.6 272.1 L 450.3 272.1 L 450.3 350.7" id="63,24" style=""></path><path d="M 479.0 310.2 L 466.7 310.2 L 466.7 350.7" id="62,25" style=""></path><path d="M 491.3 336.4 L 483.1 336.4 L 483.1 350.7" id="61,26" style=""></path><path d="M 491.3 336.4 L 499.6 336.4 L 499.6 350.7" id="61,27" style=""></path><path d="M 528.3 301.6 L 516.0 301.6 L 516.0 350.7" id="65,28" style=""></path><path d="M 540.6 303.9 L 532.4 303.9 L 532.4 350.7" id="64,29" style=""></path><path d="M 540.6 303.9 L 548.8 303.9 L 548.8 350.7" id="64,30" style=""></path><path d="M 573.5 242.1 L 565.3 242.1 L 565.3 350.7" id="70,31" style=""></path><path d="M 573.5 242.1 L 581.7 242.1 L 581.7 350.7" id="70,32" style=""></path><path d="M 618.7 327.1 L 598.1 327.1 L 598.1 350.7" id="74,33" style=""></path><path d="M 622.8 350.4 L 614.5 350.4 L 614.5 350.7" id="71,34" style=""></path><path d="M 622.8 350.4 L 631.0 350.4 L 631.0 350.7" id="71,35" style=""></path><path d="M 655.6 345.4 L 647.4 345.4 L 647.4 350.7" id="72,36" style=""></path><path d="M 655.6 345.4 L 663.8 345.4 L 663.8 350.7" id="72,37" style=""></path><path d="M 688.5 286.9 L 680.3 286.9 L 680.3 350.7" id="75,38" style=""></path><path d="M 688.5 286.9 L 696.7 286.9 L 696.7 350.7" id="75,39" style=""></path><path d="M 83.7 258.0 L 64.2 258.0 L 64.2 324.8" id="44,40" style=""></path><path d="M 117.6 333.5 L 129.9 333.5 L 129.9 339.9" id="42,41" style=""></path><path d="M 103.2 329.2 L 117.6 329.2 L 117.6 333.5" id="43,42" style=""></path><path d="M 83.7 258.0 L 103.2 258.0 L 103.2 329.2" id="44,43" style=""></path><path d="M 136.6 195.3 L 83.7 195.3 L 83.7 258.0" id="48,44" style=""></path><path d="M 175.1 301.9 L 162.8 301.9 L 162.8 345.4" id="46,45" style=""></path><path d="M 189.5 255.9 L 175.1 255.9 L 175.1 301.9" id="47,46" style=""></path><path d="M 136.6 195.3 L 189.5 195.3 L 189.5 255.9" id="48,47" style=""></path><path d="M 178.4 161.0 L 136.6 161.0 L 136.6 195.3" id="49,48" style=""></path><path d="M 225.0 111.4 L 178.4 111.4 L 178.4 161.0" id="54,49" style=""></path><path d="M 249.0 242.1 L 261.3 242.1 L 261.3 326.0" id="51,50" style=""></path><path d="M 271.6 148.4 L 249.0 148.4 L 249.0 242.1" id="53,51" style=""></path><path d="M 271.6 148.4 L 294.2 148.4 L 294.2 272.4" id="53,52" style=""></path><path d="M 225.0 111.4 L 271.6 111.4 L 271.6 148.4" id="54,53" style=""></path><path d="M 311.3 91.9 L 225.0 91.9 L 225.0 111.4" id="69,54" style=""></path><path d="M 372.2 318.1 L 359.9 318.1 L 359.9 324.6" id="56,55" style=""></path><path d="M 353.8 258.9 L 372.2 258.9 L 372.2 318.1" id="57,56" style=""></path><path d="M 336.3 192.0 L 353.8 192.0 L 353.8 258.9" id="58,57" style=""></path><path d="M 397.6 112.7 L 336.3 112.7 L 336.3 192.0" id="68,58" style=""></path><path d="M 421.5 261.5 L 409.2 261.5 L 409.2 318.0" id="60,59" style=""></path><path d="M 459.0 161.9 L 421.5 161.9 L 421.5 261.5" id="67,60" style=""></path><path d="M 479.0 310.2 L 491.3 310.2 L 491.3 336.4" id="62,61" style=""></path><path d="M 464.6 272.1 L 479.0 272.1 L 479.0 310.2" id="63,62" style=""></path><path d="M 496.5 197.8 L 464.6 197.8 L 464.6 272.1" id="66,63" style=""></path><path d="M 528.3 301.6 L 540.6 301.6 L 540.6 303.9" id="65,64" style=""></path><path d="M 496.5 197.8 L 528.3 197.8 L 528.3 301.6" id="66,65" style=""></path><path d="M 459.0 161.9 L 496.5 161.9 L 496.5 197.8" id="67,66" style=""></path><path d="M 397.6 112.7 L 459.0 112.7 L 459.0 161.9" id="68,67" style=""></path><path d="M 311.3 91.9 L 397.6 91.9 L 397.6 112.7" id="69,68" style=""></path><path d="M 462.4 79.5 L 311.3 79.5 L 311.3 91.9" id="78,69" style=""></path><path d="M 613.5 126.7 L 573.5 126.7 L 573.5 242.1" id="77,70" style=""></path><path d="M 639.2 334.5 L 622.8 334.5 L 622.8 350.4" id="73,71" style=""></path><path d="M 639.2 334.5 L 655.6 334.5 L 655.6 345.4" id="73,72" style=""></path><path d="M 618.7 327.1 L 639.2 327.1 L 639.2 334.5" id="74,73" style=""></path><path d="M 653.6 195.3 L 618.7 195.3 L 618.7 327.1" id="76,74" style=""></path><path d="M 653.6 195.3 L 688.5 195.3 L 688.5 286.9" id="76,75" style=""></path><path d="M 613.5 126.7 L 653.6 126.7 L 653.6 195.3" id="77,76" style=""></path><path d="M 462.4 79.5 L 613.5 79.5 L 613.5 126.7" id="78,77" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(55.9928,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r31</text></g><g class="toytree-TipLabel" transform="translate(72.4209,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(88.849,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(105.277,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(121.705,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(138.133,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(154.561,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(170.99,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r36</text></g><g class="toytree-TipLabel" transform="translate(187.418,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(203.846,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(220.274,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r39</text></g><g class="toytree-TipLabel" transform="translate(236.702,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(253.13,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r29</text></g><g class="toytree-TipLabel" transform="translate(269.558,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(285.986,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(302.414,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(318.842,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(335.27,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r38</text></g><g class="toytree-TipLabel" transform="translate(351.699,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(368.127,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r35</text></g><g class="toytree-TipLabel" transform="translate(384.555,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(400.983,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(417.411,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r33</text></g><g class="toytree-TipLabel" transform="translate(433.839,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(450.267,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(466.695,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r30</text></g><g class="toytree-TipLabel" transform="translate(483.123,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(499.551,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(515.98,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(532.408,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r34</text></g><g class="toytree-TipLabel" transform="translate(548.836,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(565.264,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(581.692,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(598.12,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(614.548,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(630.976,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r28</text></g><g class="toytree-TipLabel" transform="translate(647.404,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(663.832,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r37</text></g><g class="toytree-TipLabel" transform="translate(680.26,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r32</text></g><g class="toytree-TipLabel" transform="translate(696.689,350.689)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g></g></g><g class="toytree-Annotation-Markers" id="td215d86b479c4576b31d3fc42cdd7d7e" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Mark-0" style="fill:rgb(59.9%,78.6%,87.8%);fill-opacity:1.0" transform="translate(55.9928,350.689)"><circle r="4.5"></circle></g><g id="Mark-1" style="fill:rgb(86.0%,91.7%,94.9%);fill-opacity:1.0" transform="translate(72.4209,350.689)"><circle r="4.5"></circle></g><g id="Mark-2" style="fill:rgb(74.6%,86.1%,92.0%);fill-opacity:1.0" transform="translate(88.849,350.689)"><circle r="4.5"></circle></g><g id="Mark-3" style="fill:rgb(60.6%,79.0%,88.0%);fill-opacity:1.0" transform="translate(105.277,350.689)"><circle r="4.5"></circle></g><g id="Mark-4" style="fill:rgb(61.8%,79.5%,88.3%);fill-opacity:1.0" transform="translate(121.705,350.689)"><circle r="4.5"></circle></g><g id="Mark-5" style="fill:rgb(68.5%,83.0%,90.3%);fill-opacity:1.0" transform="translate(138.133,350.689)"><circle r="4.5"></circle></g><g id="Mark-6" style="fill:rgb(86.4%,91.9%,94.9%);fill-opacity:1.0" transform="translate(154.561,350.689)"><circle r="4.5"></circle></g><g id="Mark-7" style="fill:rgb(97.4%,94.5%,92.7%);fill-opacity:1.0" transform="translate(170.99,350.689)"><circle r="4.5"></circle></g><g id="Mark-8" style="fill:rgb(98.2%,90.8%,86.4%);fill-opacity:1.0" transform="translate(187.418,350.689)"><circle r="4.5"></circle></g><g id="Mark-9" style="fill:rgb(96.7%,96.8%,96.8%);fill-opacity:1.0" transform="translate(203.846,350.689)"><circle r="4.5"></circle></g><g id="Mark-10" style="fill:rgb(47.2%,70.9%,83.6%);fill-opacity:1.0" transform="translate(220.274,350.689)"><circle r="4.5"></circle></g><g id="Mark-11" style="fill:rgb(97.6%,93.3%,90.7%);fill-opacity:1.0" transform="translate(236.702,350.689)"><circle r="4.5"></circle></g><g id="Mark-12" style="fill:rgb(64.0%,80.7%,89.0%);fill-opacity:1.0" transform="translate(253.13,350.689)"><circle r="4.5"></circle></g><g id="Mark-13" style="fill:rgb(41.6%,67.4%,81.7%);fill-opacity:1.0" transform="translate(269.558,350.689)"><circle r="4.5"></circle></g><g id="Mark-14" style="fill:rgb(88.8%,93.1%,95.4%);fill-opacity:1.0" transform="translate(285.986,350.689)"><circle r="4.5"></circle></g><g id="Mark-15" style="fill:rgb(76.8%,87.2%,92.6%);fill-opacity:1.0" transform="translate(302.414,350.689)"><circle r="4.5"></circle></g><g id="Mark-16" style="fill:rgb(60.3%,78.8%,87.9%);fill-opacity:1.0" transform="translate(318.842,350.689)"><circle r="4.5"></circle></g><g id="Mark-17" style="fill:rgb(97.4%,94.4%,92.7%);fill-opacity:1.0" transform="translate(335.27,350.689)"><circle r="4.5"></circle></g><g id="Mark-18" style="fill:rgb(96.0%,66.5%,53.3%);fill-opacity:1.0" transform="translate(351.699,350.689)"><circle r="4.5"></circle></g><g id="Mark-19" style="fill:rgb(98.6%,88.7%,82.9%);fill-opacity:1.0" transform="translate(368.127,350.689)"><circle r="4.5"></circle></g><g id="Mark-20" style="fill:rgb(97.5%,75.6%,64.9%);fill-opacity:1.0" transform="translate(384.555,350.689)"><circle r="4.5"></circle></g><g id="Mark-21" style="fill:rgb(95.8%,65.2%,51.6%);fill-opacity:1.0" transform="translate(400.983,350.689)"><circle r="4.5"></circle></g><g id="Mark-22" style="fill:rgb(98.8%,83.4%,74.9%);fill-opacity:1.0" transform="translate(417.411,350.689)"><circle r="4.5"></circle></g><g id="Mark-23" style="fill:rgb(98.3%,90.0%,85.1%);fill-opacity:1.0" transform="translate(433.839,350.689)"><circle r="4.5"></circle></g><g id="Mark-24" style="fill:rgb(97.8%,77.2%,66.9%);fill-opacity:1.0" transform="translate(450.267,350.689)"><circle r="4.5"></circle></g><g id="Mark-25" style="fill:rgb(73.8%,17.4%,20.6%);fill-opacity:1.0" transform="translate(466.695,350.689)"><circle r="4.5"></circle></g><g id="Mark-26" style="fill:rgb(47.4%,2.2%,13.3%);fill-opacity:1.0" transform="translate(483.123,350.689)"><circle r="4.5"></circle></g><g id="Mark-27" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0" transform="translate(499.551,350.689)"><circle r="4.5"></circle></g><g id="Mark-28" style="fill:rgb(97.8%,92.3%,89.0%);fill-opacity:1.0" transform="translate(515.98,350.689)"><circle r="4.5"></circle></g><g id="Mark-29" style="fill:rgb(97.8%,92.6%,89.6%);fill-opacity:1.0" transform="translate(532.408,350.689)"><circle r="4.5"></circle></g><g id="Mark-30" style="fill:rgb(98.8%,87.9%,81.6%);fill-opacity:1.0" transform="translate(548.836,350.689)"><circle r="4.5"></circle></g><g id="Mark-31" style="fill:rgb(83.4%,90.5%,94.4%);fill-opacity:1.0" transform="translate(565.264,350.689)"><circle r="4.5"></circle></g><g id="Mark-32" style="fill:rgb(82.1%,89.9%,94.1%);fill-opacity:1.0" transform="translate(581.692,350.689)"><circle r="4.5"></circle></g><g id="Mark-33" style="fill:rgb(24.4%,55.2%,75.2%);fill-opacity:1.0" transform="translate(598.12,350.689)"><circle r="4.5"></circle></g><g id="Mark-34" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0" transform="translate(614.548,350.689)"><circle r="4.5"></circle></g><g id="Mark-35" style="fill:rgb(2.8%,20.5%,40.4%);fill-opacity:1.0" transform="translate(630.976,350.689)"><circle r="4.5"></circle></g><g id="Mark-36" style="fill:rgb(7.5%,29.5%,52.9%);fill-opacity:1.0" transform="translate(647.404,350.689)"><circle r="4.5"></circle></g><g id="Mark-37" style="fill:rgb(7.0%,28.5%,51.5%);fill-opacity:1.0" transform="translate(663.832,350.689)"><circle r="4.5"></circle></g><g id="Mark-38" style="fill:rgb(34.5%,62.8%,79.3%);fill-opacity:1.0" transform="translate(680.26,350.689)"><circle r="4.5"></circle></g><g id="Mark-39" style="fill:rgb(72.9%,85.2%,91.5%);fill-opacity:1.0" transform="translate(696.689,350.689)"><circle r="4.5"></circle></g></g><g id="tbc1c15a89ba24662b63af769d6cf2156" class="toytree-Annotation-ColorScale" transform="translate(718.0635905188548,79.46061042449958)"><rect style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.75;fill:url(#tbc1c15a89ba24662b63af769d6cf2156-gradient-0)" x="0" y="0.0" width="12.0" height="271.22807278490876"></rect><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="271.22807278490876" x2="17.0" y2="271.22807278490876"></line><g transform="translate(17.0,271.22807278490876)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3.036</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="203.4210545886816" x2="17.0" y2="203.4210545886816"></line><g transform="translate(17.0,203.4210545886816)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4.543</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="135.6140363924544" x2="17.0" y2="135.6140363924544"></line><g transform="translate(17.0,135.6140363924544)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">6.049</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="67.80701819622713" x2="17.0" y2="67.80701819622713"></line><g transform="translate(17.0,67.80701819622713)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">7.556</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="0.0" x2="17.0" y2="0.0"></line><g transform="translate(17.0,0.0)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">9.062</text></g><g transform="translate(6.0,-22.4)"><text x="-4.002" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">X</text></g></g></g><g transform="translate(410.0,42.0)"><text x="-166.488" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Observed trait X on a birth–death tree; time in Myr</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t8583f1e3e06547729cceab6e45c0d45c";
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
        })(modules["toyplot.coordinates.Axis"],"t8624f046b28f429bb8be84ffdad29154",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.3258579776275146, "min": -0.3242066703084563}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 330.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


### Fit BM, OU, and EB to the data

A string such as `"X"` reads a stored tree feature. A Series is also accepted,
with exact node names or indices identifying each observation. Reordering
labeled rows is safe; duplicate identities and missing tip values are errors.
The fitter currently handles one trait at a time without measurement error.
Use an error-aware method such as [PGLS](pgls.md) when known response standard
errors need to enter the covariance.

With `model=None`, the default, the return value contains `model_fits` and
`model_table`. We keep both: the table compares candidates, while each fit
object provides parameters and diagnostics. Fitting does not automatically
choose a reconstruction or modify the tree.


```python
result = tree.pcm.fit_continuous_ml(
    data="X",
    model=None,
    bounds_alpha=(0.0, 10.0),
    bounds_r=(-5.0, 5.0),
)
result["model_table"]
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
      <td>BM</td>
      <td>-40.21174</td>
      <td>2</td>
      <td>84.423481</td>
      <td>True</td>
      <td>40</td>
      <td>True</td>
      <td>84.747805</td>
      <td>0.000000</td>
      <td>0.547071</td>
      <td>1.000000</td>
      <td>0.000000</td>
      <td>0.589044</td>
      <td>1.000000</td>
      <td>0.589044</td>
      <td>1.000000</td>
      <td>AICc</td>
    </tr>
    <tr>
      <th>1</th>
      <td>EB</td>
      <td>-40.09373</td>
      <td>3</td>
      <td>86.187460</td>
      <td>True</td>
      <td>40</td>
      <td>True</td>
      <td>86.854127</td>
      <td>1.763979</td>
      <td>0.226465</td>
      <td>2.415702</td>
      <td>2.106322</td>
      <td>0.205478</td>
      <td>2.866698</td>
      <td>0.205478</td>
      <td>2.866698</td>
      <td>AICc</td>
    </tr>
    <tr>
      <th>2</th>
      <td>OU</td>
      <td>-40.09373</td>
      <td>3</td>
      <td>86.187460</td>
      <td>True</td>
      <td>40</td>
      <td>True</td>
      <td>86.854127</td>
      <td>1.763979</td>
      <td>0.226465</td>
      <td>2.415702</td>
      <td>2.106322</td>
      <td>0.205478</td>
      <td>2.866698</td>
      <td>0.205478</td>
      <td>2.866698</td>
      <td>AICc</td>
    </tr>
  </tbody>
</table>
</div>



### Read the comparison before selecting a model

AICc is often preferred when the number of tips is not large relative to the
parameter count. BM has two fitted parameters; OU and EB each have three.
AICc penalizes that additional flexibility more strongly than AIC in small
samples. Lower values are favored, and differences matter more than the
absolute size of the criterion.

The weights are normalized over successfully fitted candidates with defined
criteria. They are relative support within this set, not a general probability
that a process is true. If several models have similar support, carry that
ambiguity into biological interpretation. In particular, we should not insist
that the generating BM model win every stochastic realization.


```python
best_model_name = result["model_table"].iloc[0]["model"]
best_fit = result["model_fits"][best_model_name]
print(f"The first-ranked model for these observations is {best_model_name}.")

parameter_table = pd.DataFrame(
    {
        name: {
            "mean / root state": fit.mu,
            "diffusion sigma2": fit.sigma2,
            "OU alpha": fit.alpha,
            "EB r": fit.r,
            "converged": fit.converged,
            "boundary": fit.boundary,
        }
        for name, fit in result["model_fits"].items()
    }
).T
parameter_table
```

    The first-ranked model for these observations is BM.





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
      <th>mean / root state</th>
      <th>diffusion sigma2</th>
      <th>OU alpha</th>
      <th>EB r</th>
      <th>converged</th>
      <th>boundary</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>BM</th>
      <td>5.607678</td>
      <td>0.472733</td>
      <td>None</td>
      <td>None</td>
      <td>True</td>
      <td>False</td>
    </tr>
    <tr>
      <th>OU</th>
      <td>5.624683</td>
      <td>0.524177</td>
      <td>0.085333</td>
      <td>None</td>
      <td>True</td>
      <td>False</td>
    </tr>
    <tr>
      <th>EB</th>
      <td>5.624683</td>
      <td>0.314136</td>
      <td>None</td>
      <td>0.170668</td>
      <td>True</td>
      <td>False</td>
    </tr>
  </tbody>
</table>
</div>



In this saved realization, BM has the lowest AICc, but neither alternative is overwhelmingly excluded. Notice also that OU and EB have the same optimized likelihood. On this ultrametric tree, the conditioned-root OU covariance can be represented by an accelerating EB covariance after rescaling diffusion: `r = 2 * alpha` and `sigma2_EB = sigma2_OU * exp(-2 * alpha * tree_height)`. We allowed positive r in this demonstration. This equivalence is a reason to interpret the permitted parameter ranges carefully; equal fit does not establish equal biological mechanisms.

## Interpret the fitted parameters

The fitted $\mu$ is a trait value, whereas $\sigma^2$ is a variance per unit time.
For BM, $\sqrt{\sigma^2t}$ is the standard deviation of an evolutionary increment
across a branch of duration t. It is not the standard error of the fitted rate.
Because related tips share history, the estimated mean is a phylogenetically
weighted mean and need not equal the arithmetic mean of the tips.

For OU, the half-life $\log(2)/\alpha$ gives the time for a displacement from
the optimum to halve in expectation. Compare this with the depth of the tree:
a half-life much longer than the tree makes OU difficult to distinguish from
BM. For EB, $e^{rT}$ is the ratio of the instantaneous rate at time T to the
initial rate, so r is best interpreted together with tree age.


```python
bm_fit = result["model_fits"]["BM"]
ou_fit = result["model_fits"]["OU"]
eb_fit = result["model_fits"]["EB"]

pd.Series({
    "arithmetic tip mean": trait.mean(),
    "BM fitted root mean": bm_fit.mu,
    "BM increment SD over 1 Myr": np.sqrt(bm_fit.sigma2),
    "OU half-life (Myr)": np.log(2) / ou_fit.alpha if ou_fit.alpha > 0 else np.inf,
    "EB rate at present / rate at root": np.exp(eb_fit.r * tree.treenode.height),
})
```




    arithmetic tip mean                  5.711051
    BM fitted root mean                  5.607678
    BM increment SD over 1 Myr           0.687556
    OU half-life (Myr)                   8.122850
    EB rate at present / rate at root    1.668632
    dtype: float64




```python
# The fitted EB rate curve makes the meaning of r explicit.
times = np.linspace(0, tree.treenode.height, 100)
canvas = toyplot.Canvas(width=720, height=320)
axes = canvas.cartesian(
    xlabel="Time from root (Myr)",
    ylabel="Instantaneous variance rate (trait²/Myr)",
    label="BM (blue) and EB (orange) fitted rate histories",
)
axes.plot(times, np.full(times.size, bm_fit.sigma2), color="#377eb8")
axes.plot(times, eb_fit.sigma2 * np.exp(eb_fit.r * times), color="#e68632");
```


<div class="toyplot" id="t18e0674129354c43b95485cf107130e4" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="720.0px" height="320.0px" viewBox="0 0 720.0 320.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="ta541e6e92f3b458496376a8a0c59e7fc"><g class="toyplot-coordinates-Cartesian" id="t4f9b6f491cbb47eabfe4b1dab0f89154"><clipPath id="t5cc045d9a09049b7a550733041e9c7be"><rect x="40.0" y="40.0" width="640.0" height="240.0"></rect></clipPath><g clip-path="url(#t5cc045d9a09049b7a550733041e9c7be)"><g class="toyplot-mark-Plot" style="fill:none" id="ta4bfa4f9df194263928f4a24e31a229e"><g class="toyplot-Series"><path d="M 50.0 100.48633036016494 L 56.26262626262626 100.48633036016494 L 62.525252525252526 100.48633036016494 L 68.78787878787878 100.48633036016494 L 75.05050505050505 100.48633036016494 L 81.31313131313132 100.48633036016494 L 87.57575757575758 100.48633036016494 L 93.83838383838383 100.48633036016494 L 100.1010101010101 100.48633036016494 L 106.36363636363635 100.48633036016494 L 112.62626262626263 100.48633036016494 L 118.88888888888889 100.48633036016494 L 125.15151515151516 100.48633036016494 L 131.4141414141414 100.48633036016494 L 137.67676767676767 100.48633036016494 L 143.93939393939394 100.48633036016494 L 150.2020202020202 100.48633036016494 L 156.46464646464648 100.48633036016494 L 162.72727272727272 100.48633036016494 L 168.98989898989902 100.48633036016494 L 175.25252525252526 100.48633036016494 L 181.5151515151515 100.48633036016494 L 187.77777777777777 100.48633036016494 L 194.04040404040404 100.48633036016494 L 200.3030303030303 100.48633036016494 L 206.56565656565658 100.48633036016494 L 212.8282828282828 100.48633036016494 L 219.09090909090912 100.48633036016494 L 225.35353535353534 100.48633036016494 L 231.61616161616163 100.48633036016494 L 237.87878787878788 100.48633036016494 L 244.14141414141415 100.48633036016494 L 250.40404040404042 100.48633036016494 L 256.66666666666663 100.48633036016494 L 262.92929292929296 100.48633036016494 L 269.19191919191917 100.48633036016494 L 275.45454545454544 100.48633036016494 L 281.7171717171717 100.48633036016494 L 287.97979797979804 100.48633036016494 L 294.24242424242425 100.48633036016494 L 300.5050505050505 100.48633036016494 L 306.76767676767673 100.48633036016494 L 313.03030303030306 100.48633036016494 L 319.2929292929293 100.48633036016494 L 325.55555555555554 100.48633036016494 L 331.8181818181818 100.48633036016494 L 338.0808080808081 100.48633036016494 L 344.34343434343435 100.48633036016494 L 350.6060606060606 100.48633036016494 L 356.86868686868684 100.48633036016494 L 363.13131313131316 100.48633036016494 L 369.3939393939394 100.48633036016494 L 375.6565656565656 100.48633036016494 L 381.9191919191919 100.48633036016494 L 388.18181818181824 100.48633036016494 L 394.44444444444446 100.48633036016494 L 400.70707070707067 100.48633036016494 L 406.969696969697 100.48633036016494 L 413.23232323232327 100.48633036016494 L 419.4949494949495 100.48633036016494 L 425.75757575757575 100.48633036016494 L 432.0202020202021 100.48633036016494 L 438.28282828282835 100.48633036016494 L 444.54545454545456 100.48633036016494 L 450.80808080808083 100.48633036016494 L 457.07070707070704 100.48633036016494 L 463.3333333333333 100.48633036016494 L 469.59595959595964 100.48633036016494 L 475.85858585858585 100.48633036016494 L 482.12121212121207 100.48633036016494 L 488.3838383838384 100.48633036016494 L 494.6464646464646 100.48633036016494 L 500.9090909090908 100.48633036016494 L 507.1717171717172 100.48633036016494 L 513.4343434343434 100.48633036016494 L 519.6969696969697 100.48633036016494 L 525.9595959595961 100.48633036016494 L 532.2222222222222 100.48633036016494 L 538.4848484848485 100.48633036016494 L 544.7474747474747 100.48633036016494 L 551.010101010101 100.48633036016494 L 557.2727272727274 100.48633036016494 L 563.5353535353535 100.48633036016494 L 569.7979797979798 100.48633036016494 L 576.0606060606061 100.48633036016494 L 582.3232323232323 100.48633036016494 L 588.5858585858585 100.48633036016494 L 594.8484848484848 100.48633036016494 L 601.1111111111111 100.48633036016494 L 607.3737373737375 100.48633036016494 L 613.6363636363636 100.48633036016494 L 619.89898989899 100.48633036016494 L 626.1616161616163 100.48633036016494 L 632.4242424242424 100.48633036016494 L 638.6868686868687 100.48633036016494 L 644.9494949494949 100.48633036016494 L 651.2121212121212 100.48633036016494 L 657.4747474747475 100.48633036016494 L 663.7373737373737 100.48633036016494 L 670.0 100.48633036016494" style="stroke:rgb(21.6%,49.4%,72.2%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t516fdb9747544c4da02f6e6827301e8b"><g class="toyplot-Series"><path d="M 50.0 256.1271043669518 L 56.26262626262626 254.52861516321946 L 62.525252525252526 252.9218375427613 L 68.78787878787878 251.30672852883941 L 75.05050505050505 249.6832449218745 L 81.31313131313132 248.05134329829082 L 87.57575757575758 246.41098000935455 L 93.83838383838383 244.7621111800064 L 100.1010101010101 243.10469270768806 L 106.36363636363635 241.4386802611623 L 112.62626262626263 239.7640292793279 L 118.88888888888889 238.08069497002697 L 125.15151515151516 236.3886323088476 L 131.4141414141414 234.6877960379189 L 137.67676767676767 232.97814066470116 L 143.93939393939394 231.2596204607685 L 150.2020202020202 229.53218946058612 L 156.46464646464648 227.79580146028076 L 162.72727272727272 226.05041001640475 L 168.98989898989902 224.29596844469395 L 175.25252525252526 222.53242981881883 L 181.5151515151515 220.7597469691298 L 187.77777777777777 218.9778724813949 L 194.04040404040404 217.1867586955322 L 200.3030303030303 215.38635770433487 L 206.56565656565658 213.5766213521893 L 212.8282828282828 211.75750123378802 L 219.09090909090912 209.92894869283398 L 225.35353535353534 208.09091482073995 L 231.61616161616163 206.24335045531984 L 237.87878787878788 204.386206179474 L 244.14141414141415 202.5194323198674 L 250.40404040404042 200.642978945601 L 256.66666666666663 198.75679586687613 L 262.92929292929296 196.8608326336521 L 269.19191919191917 194.95503853429736 L 275.45454545454544 193.03936259423182 L 281.7171717171717 191.11375357456492 L 287.97979797979804 189.17815997072407 L 294.24242424242425 187.23253001107742 L 300.5050505050505 185.27681165554912 L 306.76767676767673 183.31095259422767 L 313.03030303030306 181.33490024596614 L 319.2929292929293 179.3486017569761 L 325.55555555555554 177.35200399941422 L 331.8181818181818 175.34505356996084 L 338.0808080808081 173.32769678839173 L 344.34343434343435 171.29987969614234 L 350.6060606060606 169.26154805486453 L 356.86868686868684 167.2126473449757 L 363.13131313131316 165.15312276420073 L 369.3939393939394 163.08291922610636 L 375.6565656565656 161.00198135862706 L 381.9191919191919 158.91025350258508 L 388.18181818181824 156.80767971020063 L 394.44444444444446 154.69420374359623 L 400.70707070707067 152.5697690732919 L 406.969696969697 150.4343188766938 L 413.23232323232327 148.28779603657387 L 419.4949494949495 146.13014313954233 L 425.75757575757575 143.9613024745118 L 432.0202020202021 141.78121603115417 L 438.28282828282835 139.58982549834843 L 444.54545454545456 137.3870722626216 L 450.80808080808083 135.17289740658032 L 457.07070707070704 132.94724170733556 L 463.3333333333333 130.71004563491823 L 469.59595959595964 128.46124935068713 L 475.85858585858585 126.20079270572823 L 482.12121212121207 123.92861523924604 L 488.3838383838384 121.64465617694628 L 494.6464646464646 119.3488544294106 L 500.9090909090908 117.04114859046233 L 507.1717171717172 114.72147693552415 L 513.4343434343434 112.38977741996729 L 519.6969696969697 110.04598767745165 L 525.9595959595961 107.69004501825825 L 532.2222222222222 105.32188642761163 L 538.4848484848485 102.94144856399524 L 544.7474747474747 100.54866775745671 L 551.010101010101 98.14348000790487 L 557.2727272727274 95.72582098339834 L 563.5353535353535 93.29562601842434 L 569.7979797979798 90.85283011216936 L 576.0606060606061 88.39736792678056 L 582.3232323232323 85.92917378561788 L 588.5858585858585 83.44818167149788 L 594.8484848484848 80.9543252249276 L 601.1111111111111 78.44753774232947 L 607.3737373737375 75.9277521742579 L 613.6363636363636 73.394901123605 L 619.89898989899 70.84891684379872 L 626.1616161616163 68.28973123698998 L 632.4242424242424 65.71727585223204 L 638.6868686868687 63.131481883649165 L 644.9494949494949 60.53228016859635 L 651.2121212121212 57.91960118580943 L 657.4747474747475 55.29337505354596 L 663.7373737373737 52.653531527715145 L 670.0 50.0" style="stroke:rgb(90.2%,52.5%,19.6%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g></g><g class="toyplot-coordinates-Axis" id="t077b6f6993594e7eb23f72940d58c76e" transform="translate(50.0,270.0)translate(0,10.0)"><line x1="0" y1="0" x2="620.0" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(206.66666666666666,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(413.3333333333333,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(620.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g><g transform="translate(310.0,22)"><text x="-58.668000000000006" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Time from root (Myr)</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t0b48bd124d2d4d84923da138c704b1fd" transform="translate(50.0,270.0)rotate(-90.0)translate(0,-10.0)"><line x1="13.872895633048213" y1="0" x2="220.0" y2="0" style=""></line><g><g transform="translate(0.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.3</text></g><g transform="translate(98.13628967563727,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.4</text></g><g transform="translate(196.27257935127454,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g></g><g transform="translate(110.0,-22)"><text x="-110.69400000000002" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Instantaneous variance rate (trait²/Myr)</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(360.0,42.0)"><text x="-152.852" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">BM (blue) and EB (orange) fitted rate histories</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t18e0674129354c43b95485cf107130e4";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "ta541e6e92f3b458496376a8a0c59e7fc";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"ta4bfa4f9df194263928f4a24e31a229e","data","plot data",["x", "y0"],[[0.0, 0.030303030303030304, 0.06060606060606061, 0.09090909090909091, 0.12121212121212122, 0.15151515151515152, 0.18181818181818182, 0.21212121212121213, 0.24242424242424243, 0.2727272727272727, 0.30303030303030304, 0.33333333333333337, 0.36363636363636365, 0.3939393939393939, 0.42424242424242425, 0.4545454545454546, 0.48484848484848486, 0.5151515151515151, 0.5454545454545454, 0.5757575757575758, 0.6060606060606061, 0.6363636363636364, 0.6666666666666667, 0.696969696969697, 0.7272727272727273, 0.7575757575757576, 0.7878787878787878, 0.8181818181818182, 0.8484848484848485, 0.8787878787878788, 0.9090909090909092, 0.9393939393939394, 0.9696969696969697, 1.0, 1.0303030303030303, 1.0606060606060606, 1.0909090909090908, 1.1212121212121213, 1.1515151515151516, 1.1818181818181819, 1.2121212121212122, 1.2424242424242424, 1.2727272727272727, 1.303030303030303, 1.3333333333333335, 1.3636363636363638, 1.393939393939394, 1.4242424242424243, 1.4545454545454546, 1.4848484848484849, 1.5151515151515151, 1.5454545454545454, 1.5757575757575757, 1.6060606060606062, 1.6363636363636365, 1.6666666666666667, 1.696969696969697, 1.7272727272727273, 1.7575757575757576, 1.7878787878787878, 1.8181818181818183, 1.8484848484848486, 1.878787878787879, 1.9090909090909092, 1.9393939393939394, 1.9696969696969697, 2.0, 2.0303030303030303, 2.0606060606060606, 2.090909090909091, 2.121212121212121, 2.1515151515151514, 2.1818181818181817, 2.2121212121212124, 2.2424242424242427, 2.272727272727273, 2.303030303030303, 2.3333333333333335, 2.3636363636363638, 2.393939393939394, 2.4242424242424243, 2.4545454545454546, 2.484848484848485, 2.515151515151515, 2.5454545454545454, 2.5757575757575757, 2.606060606060606, 2.6363636363636362, 2.666666666666667, 2.6969696969696972, 2.7272727272727275, 2.757575757575758, 2.787878787878788, 2.8181818181818183, 2.8484848484848486, 2.878787878787879, 2.909090909090909, 2.9393939393939394, 2.9696969696969697, 3.0], [0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t516fdb9747544c4da02f6e6827301e8b","data","plot data",["x", "y0"],[[0.0, 0.030303030303030304, 0.06060606060606061, 0.09090909090909091, 0.12121212121212122, 0.15151515151515152, 0.18181818181818182, 0.21212121212121213, 0.24242424242424243, 0.2727272727272727, 0.30303030303030304, 0.33333333333333337, 0.36363636363636365, 0.3939393939393939, 0.42424242424242425, 0.4545454545454546, 0.48484848484848486, 0.5151515151515151, 0.5454545454545454, 0.5757575757575758, 0.6060606060606061, 0.6363636363636364, 0.6666666666666667, 0.696969696969697, 0.7272727272727273, 0.7575757575757576, 0.7878787878787878, 0.8181818181818182, 0.8484848484848485, 0.8787878787878788, 0.9090909090909092, 0.9393939393939394, 0.9696969696969697, 1.0, 1.0303030303030303, 1.0606060606060606, 1.0909090909090908, 1.1212121212121213, 1.1515151515151516, 1.1818181818181819, 1.2121212121212122, 1.2424242424242424, 1.2727272727272727, 1.303030303030303, 1.3333333333333335, 1.3636363636363638, 1.393939393939394, 1.4242424242424243, 1.4545454545454546, 1.4848484848484849, 1.5151515151515151, 1.5454545454545454, 1.5757575757575757, 1.6060606060606062, 1.6363636363636365, 1.6666666666666667, 1.696969696969697, 1.7272727272727273, 1.7575757575757576, 1.7878787878787878, 1.8181818181818183, 1.8484848484848486, 1.878787878787879, 1.9090909090909092, 1.9393939393939394, 1.9696969696969697, 2.0, 2.0303030303030303, 2.0606060606060606, 2.090909090909091, 2.121212121212121, 2.1515151515151514, 2.1818181818181817, 2.2121212121212124, 2.2424242424242427, 2.272727272727273, 2.303030303030303, 2.3333333333333335, 2.3636363636363638, 2.393939393939394, 2.4242424242424243, 2.4545454545454546, 2.484848484848485, 2.515151515151515, 2.5454545454545454, 2.5757575757575757, 2.606060606060606, 2.6363636363636362, 2.666666666666667, 2.6969696969696972, 2.7272727272727275, 2.757575757575758, 2.787878787878788, 2.8181818181818183, 2.8484848484848486, 2.878787878787879, 2.909090909090909, 2.9393939393939394, 2.9696969696969697, 3.0], [0.3141363563661326, 0.31576520254425455, 0.3174024945447662, 0.31904827616057846, 0.32070259141167556, 0.3223654845462922, 0.3240370000420971, 0.32571718260738264, 0.3274060771822606, 0.32910372893986456, 0.3308101832875574, 0.33252548586814684, 0.3342496825611052, 0.3359828194837975, 0.33772494299271405, 0.3394760996847112, 0.3412363363982572, 0.34300570021468485, 0.3447842384594513, 0.3465719987034035, 0.3483690287640508, 0.35017537670684357, 0.3519910908464594, 0.3538162197480948, 0.3556508122287644, 0.3574949173586069, 0.35934858446219714, 0.36121186311986575, 0.3630848031690251, 0.36496745470550235, 0.36685986808487925, 0.36876209392383924, 0.3706741831015211, 0.3725961867608801, 0.3745281563100556, 0.376470143423746, 0.37842220004459165, 0.380384378384563, 0.38235673092635813, 0.38433931042480607, 0.38633216990827784, 0.3883353626801047, 0.39034894232000433, 0.3923729626855135, 0.39440747791342884, 0.39645254242125444, 0.39850821090865796, 0.40057453835893325, 0.40265158004047125, 0.40473939150823807, 0.40683802860526114, 0.40894754746412254, 0.4110680045084608, 0.4131994564544796, 0.4153419603124652, 0.41749557338831095, 0.4196603532850505, 0.421836357904398, 0.42402364544829707, 0.4262222744204776, 0.42843230362802054, 0.43065379218293054, 0.43288679950371756, 0.4351313853169855, 0.43738760965903023, 0.4396555328774452, 0.4419352156327356, 0.4442267188999407, 0.44653010397026505, 0.44884543245271763, 0.4511727662757598, 0.45351216768896163, 0.45586369926466697, 0.45822742389966714, 0.46060340481688306, 0.4629917055670565, 0.4653923900304495, 0.4678055224185538, 0.47023116727580716, 0.47266938948132076, 0.4751202542506141, 0.4775838271373591, 0.48006017403513396, 0.48254936117918534, 0.4850514551481999, 0.48756652286608554, 0.4900946316037607, 0.49263584898095425, 0.4951902429680141, 0.4977578818877247, 0.5003388344171351, 0.5029331695893954, 0.5055409567956036, 0.5081622657866613, 0.5107971666751395, 0.5134457299371538, 0.5161080264142495, 0.5187841273152961, 0.5214741042183929, 0.5241780290727823]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t077b6f6993594e7eb23f72940d58c76e",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 620.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t0b48bd124d2d4d84923da138c704b1fd",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.5241780290727823, "min": 0.30000000000000004}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 220.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Reconstruct ancestors under the selected model

The reconstruction method fits the requested model internally. Match the fitting bounds when reconstructing the selected candidate. It returns `model_fit` and a table of conditional means and variances. The [continuous reconstruction tutorial](pcm-asr-continuous.md) explains the intervals and compares ancestral estimates under BM, OU, and EB.


```python
ancestral = tree.pcm.infer_ancestral_states_continuous_ml(
    data="X", model=best_model_name,
    bounds_alpha=(0.0, 10.0), bounds_r=(-5.0, 5.0),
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
      <th>X_anc</th>
      <th>X_anc_var</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>74</th>
      <td>3.647407</td>
      <td>0.045327</td>
    </tr>
    <tr>
      <th>75</th>
      <td>4.797192</td>
      <td>0.137814</td>
    </tr>
    <tr>
      <th>76</th>
      <td>4.750306</td>
      <td>0.211973</td>
    </tr>
    <tr>
      <th>77</th>
      <td>5.289279</td>
      <td>0.151492</td>
    </tr>
    <tr>
      <th>78</th>
      <td>5.607678</td>
      <td>0.000000</td>
    </tr>
  </tbody>
</table>
</div>



## Smaller demonstrations: choose candidates and comparison criteria

If the scientific question concerns only BM versus OU, fit those two models
and build a comparison table from that subset. This is also how to compare
by AIC instead of AICc. It avoids assuming a returned key such as `best_fit`:
the result type depends on whether a single model or all models were requested.


```python
bm_only = tree.pcm.fit_continuous_ml("X", model="BM")
ou_only = tree.pcm.fit_continuous_ml("X", model="OU", bounds_alpha=(0, 10))

toytree.pcm.aic_table(
    [bm_only, ou_only],
    nobs=tree.ntips,
    rank_by="AIC",
)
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
      <td>BM</td>
      <td>-40.21174</td>
      <td>2</td>
      <td>84.423481</td>
      <td>True</td>
      <td>40</td>
      <td>True</td>
      <td>84.747805</td>
      <td>0.000000</td>
      <td>0.707234</td>
      <td>1.000000</td>
      <td>0.000000</td>
      <td>0.741381</td>
      <td>1.000000</td>
      <td>0.707234</td>
      <td>1.000000</td>
      <td>AIC</td>
    </tr>
    <tr>
      <th>1</th>
      <td>OU</td>
      <td>-40.09373</td>
      <td>3</td>
      <td>86.187460</td>
      <td>True</td>
      <td>40</td>
      <td>True</td>
      <td>86.854127</td>
      <td>1.763979</td>
      <td>0.292766</td>
      <td>2.415702</td>
      <td>2.106322</td>
      <td>0.258619</td>
      <td>2.866698</td>
      <td>0.292766</td>
      <td>2.415702</td>
      <td>AIC</td>
    </tr>
  </tbody>
</table>
</div>



### Optimization bounds express a range of candidate behavior

An alpha bound is in inverse time units; an r bound is too. A boundary fit
means the optimum lies at an allowed endpoint, not that the exact endpoint
has a precise biological meaning. Examine whether the bounds permit the
behaviors of interest. If a fit remains at the upper limit after increasing
it, the likelihood may have little information about still faster dynamics.
The following sensitivity check changes the permitted OU attraction range.


```python
bounds_comparison = []
for alpha_bounds in [(0.0, 1.0), (0.0, 10.0)]:
    fit = tree.pcm.fit_continuous_ml("X", model="OU", bounds_alpha=alpha_bounds)
    bounds_comparison.append({
        "bounds": alpha_bounds,
        "alpha": fit.alpha,
        "log likelihood": fit.log_likelihood,
        "boundary": fit.boundary,
        "message": fit.optimizer_message,
    })
pd.DataFrame(bounds_comparison)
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
      <th>bounds</th>
      <th>alpha</th>
      <th>log likelihood</th>
      <th>boundary</th>
      <th>message</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>(0.0, 1.0)</td>
      <td>0.085332</td>
      <td>-40.09373</td>
      <td>False</td>
      <td>Solution found.</td>
    </tr>
    <tr>
      <th>1</th>
      <td>(0.0, 10.0)</td>
      <td>0.085333</td>
      <td>-40.09373</td>
      <td>False</td>
      <td>Solution found.</td>
    </tr>
  </tbody>
</table>
</div>



### Changing the time unit should change rate units

Suppose the same tree is expressed in units ten times smaller, multiplying
every branch duration by ten. Under BM the fitted diffusion rate must be
one-tenth as large to produce the same trait covariance. The likelihood and
fitted mean should remain the same. OU alpha and EB r would also need their
bounds and estimates converted by the inverse factor.


```python
rescaled_tree = tree.mod.edges_scale_to_root_height(tree.treenode.height * 10)
rescaled_fit = rescaled_tree.pcm.fit_continuous_ml("X", model="BM")
pd.Series({
    "original sigma2": bm_only.sigma2,
    "rescaled sigma2 × 10": rescaled_fit.sigma2 * 10,
    "difference in log likelihood": rescaled_fit.log_likelihood - bm_only.log_likelihood,
})
```




    original sigma2                 4.727329e-01
    rescaled sigma2 × 10            4.727329e-01
    difference in log likelihood    7.105427e-15
    dtype: float64



## Practical notes

Tip values must be numeric and complete. Constant traits have no finite
ordinary Gaussian ML optimum, and some zero-branch configurations create a
singular covariance. These produce explicit diagnostics instead of silently
changing the model with diagonal jitter. A tree may be valid for deterministic
simulation yet not yield a full-dimensional density for arbitrary observations.

Finally, model ranking is relative, and OU/EB can be weakly identified on small
or noisy datasets. A fitted OU process need not establish stabilizing selection,
and a negative EB trend need not identify a particular ecological mechanism.
Use the fitted process to make the statistical statement supported by the data,
then connect that statement to independent biological evidence.

## Validation and comparison with R

**Analytic checks.** Independent dense Gaussian calculations check BM covariance, profiled likelihoods, the fitted root mean and diffusion rate, and conditional ancestral moments. Additional tests cover OU/EB limits near BM, permissible optimization boundaries, branch rescaling, and singular-model diagnostics.

**R comparison.** Stored outputs from geiger 2.0.11 match BM, OU, and EB likelihood evaluations on two four-tip trees: one balanced ultrametric and one asymmetric non-ultrametric. The comparison fixes the root at 0.3 and diffusion at 0.7, with OU alpha 0.4 or EB `a=-0.2` (ToyTree `r`). It matches root conditioning and branch units. This establishes agreement for those likelihood evaluations, not parity between default optimizers or between their search bounds.

**Recovery and limits.** The confirmation study includes 64 replicates per model path at 64 tips, cycling tree shapes and branch units. All Gaussian fits converged in that study, but OU alpha and EB r had large upper tails under weak designs. Convergence therefore does not establish identifiability. No matched benchmark has established more accurate estimates, better interval coverage, or faster fitting than R.

The [validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference) documents the exact gates, study design, known limitations, and reproduction commands. [Confirmation results](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference/results-confirmation.json) retain convergence and failed tasks, and the [R fixture directory](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference/fixtures) records package versions and reference values. These notebook examples use fixed seeds for reproducibility; they are teaching demonstrations rather than independent recovery studies.

## References

- Felsenstein, J. (1985). [Phylogenies and the comparative method](https://doi.org/10.1086/284325). *The American Naturalist*, 125, 1–15. Origin of phylogenetic independent contrasts and the Brownian comparative framework.

- Hansen, T. F. (1997). [Stabilizing selection and the comparative analysis of adaptation](https://doi.org/10.1111/j.1558-5646.1997.tb01457.x). *Evolution*, 51, 1341–1351. The OU framework for comparative adaptation models; ToyTree here fits the documented single-optimum, conditioned-root model.

- Harmon, L. J., et al. (2010). [Early bursts of body size and shape evolution are rare in comparative data](https://doi.org/10.1111/j.1558-5646.2010.01025.x). *Evolution*, 64, 2385–2396. Comparative use and empirical evaluation of early-burst models.

- [geiger: `fitContinuous` documentation](https://rdrr.io/cran/geiger/man/fitContinuous.html). The R implementation used for the stored BM, OU, and EB likelihood evaluations.
