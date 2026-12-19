<div class="nb-md-page-hook" aria-hidden="true"></div>

# Phylogenetic generalized least squares

Do larger species tend to have higher metabolic rates? To answer this across species, we need to account for their shared ancestry. Related species may resemble one another in ways that body size alone does not explain. **Phylogenetic generalized least squares (PGLS)** fits a regression while allowing its residuals to be correlated according to a tree.

The **regression coefficients are the main results** in this example. The slope tells us how expected log metabolic rate changes with log body mass, and its uncertainty helps us assess the evidence for that association. We also estimate Pagel's lambda, which describes phylogenetic dependence remaining after body mass is accounted for. Lambda helps specify the regression's residual covariance.

Here we analyze simulated data for 64 species. The fitted slope is about **0.77**, supporting a positive association between body size and metabolic rate after accounting for phylogeny. We will interpret that estimate, examine how covariance assumptions affect it, and explain the limits of its uncertainty interval. Because these data are simulated, this is a demonstration rather than evidence for an empirical metabolic scaling law.

PGLS assumes Gaussian residuals and treats the predictors and supplied tree as fixed ([Felsenstein and Grafen](#references)). The regression answers a question about associations among observed species. If your question instead concerns ancestral trait values, see [ancestral prediction with PGLS](pcm-asr-pgls.md), which fits a regression for that separate purpose.

## Example data

We generate a relationship with a known slope so we can compare the fitted result with the process that produced the data. First we simulate log body mass, then use it to simulate log metabolic rate. We center log mass and divide it by its standard deviation, so a one-unit increase represents a one-standard-deviation difference in log mass.

The generating intercept is 0.3 and the slope is 0.8. Residual lambda is 0.9 and residual variance is 0.5 on a tree normalized to root height one. PGLS uses this normalization internally, so its process variance is expressed on the normalized tree rather than in the original branch-length units.


```python
import numpy as np
import pandas as pd
import toyplot
import toytree
```


```python
# Create a species tree and simulate log body mass under Brownian motion.
tree = toytree.rtree.birth_death_conditioned_tree(64, crown_age=10, seed=7107)
log_mass = tree.pcm.simulate_continuous_trait(
    model="BM", params=1.0, name="log_mass", tips_only=True, seed=123,
)
```


```python
# Match the simulated tip values to species names.
data = pd.DataFrame({"log_mass": log_mass.to_numpy()}, index=tree.get_tip_labels())

# Standardize the predictor before generating the response.
data["log_mass"] = (data.log_mass - data.log_mass.mean()) / data.log_mass.std()

# Simulate log rate conditional on standardized log mass.
data["log_rate"] = tree.pcm.simulate_pgls_trait(
    "log_rate ~ log_mass",
    data=data,
    betas={"Intercept": 0.3, "log_mass": 0.8},
    sigma2=0.5,
    lambda_=0.9,
    seed=7109,
)
```

The tree and scatter plot help us see two aspects of the data: resemblance among relatives and the association between the traits. In the tree, the first tile column shows standardized log mass and the second shows log rate. Each column has its own Spectral color scale, so matching colors across columns do not mean equal values.


```python
# Store the traits for annotation by feature name.
view = tree.set_node_data("log_mass", data.log_mass)
view = view.set_node_data("log_rate", data.log_rate)
canvas, axes, mark = view.draw(width=500, height=1000)

# Add predictor and response tiles, each with a dark outline.
for feature, offset in [("log_mass", 40), ("log_rate", 62)]:
    view.annotate.add_tip_tiles(
        axes, color=(feature, "Spectral"), offset=offset, depth=18,
        label=feature.replace("_", " "), label_angle=90,
        style={"stroke": "#262626", "stroke-width": 0.5},
    )
```


<div class="toyplot" id="tfcd86ed8a8cb4b698b17bef5ce4e43ba" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="500.0px" height="1000.0px" viewBox="0 0 500.0 1000.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tc03665fb0d7443dfbf45959f1e246245"><g class="toyplot-coordinates-Cartesian" id="t91bbd491859a4b0db430b9560ed9838a"><clipPath id="t92f3d2aac66e4fb899ae22b1d3747c58"><rect x="35.0" y="35.0" width="430.0" height="930.0"></rect></clipPath><g clip-path="url(#t92f3d2aac66e4fb899ae22b1d3747c58)"><g class="toytree-Annotation-TipTiles" id="tded88866601c463980775370bf2b6dca" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"><path id="TipTile-0" d="M 409.61051 936.21518 L 427.61051 936.21518 L 427.61051 949.38509 L 409.61051 949.38509 Z" style="fill:rgb(91.7%,36.7%,27.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-1" d="M 409.61051 923.04528 L 427.61051 923.04528 L 427.61051 936.21518 L 409.61051 936.21518 Z" style="fill:rgb(94.3%,40.6%,26.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-2" d="M 409.61051 909.87537 L 427.61051 909.87537 L 427.61051 923.04528 L 409.61051 923.04528 Z" style="fill:rgb(86.9%,29.4%,29.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-3" d="M 409.61051 896.70546 L 427.61051 896.70546 L 427.61051 909.87537 L 409.61051 909.87537 Z" style="fill:rgb(69.8%,9.1%,27.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-4" d="M 409.61051 883.53555 L 427.61051 883.53555 L 427.61051 896.70546 L 409.61051 896.70546 Z" style="fill:rgb(99.5%,80.1%,48.0%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-5" d="M 409.61051 870.36564 L 427.61051 870.36564 L 427.61051 883.53555 L 409.61051 883.53555 Z" style="fill:rgb(43.3%,77.4%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-6" d="M 409.61051 857.19573 L 427.61051 857.19573 L 427.61051 870.36564 L 409.61051 870.36564 Z" style="fill:rgb(84.0%,93.6%,60.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-7" d="M 409.61051 844.02582 L 427.61051 844.02582 L 427.61051 857.19573 L 409.61051 857.19573 Z" style="fill:rgb(58.3%,83.2%,64.4%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-8" d="M 409.61051 830.85591 L 427.61051 830.85591 L 427.61051 844.02582 L 409.61051 844.02582 Z" style="fill:rgb(23.7%,57.9%,72.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-9" d="M 409.61051 817.686 L 427.61051 817.686 L 427.61051 830.85591 L 409.61051 830.85591 Z" style="fill:rgb(23.3%,57.5%,72.4%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-10" d="M 409.61051 804.51609 L 427.61051 804.51609 L 427.61051 817.686 L 409.61051 817.686 Z" style="fill:rgb(46.5%,78.6%,64.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-11" d="M 409.61051 791.34618 L 427.61051 791.34618 L 427.61051 804.51609 L 409.61051 804.51609 Z" style="fill:rgb(30.9%,65.9%,68.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-12" d="M 409.61051 778.17627 L 427.61051 778.17627 L 427.61051 791.34618 L 409.61051 791.34618 Z" style="fill:rgb(36.9%,31.0%,63.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-13" d="M 409.61051 765.00637 L 427.61051 765.00637 L 427.61051 778.17627 L 409.61051 778.17627 Z" style="fill:rgb(37.8%,73.6%,65.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-14" d="M 409.61051 751.83646 L 427.61051 751.83646 L 427.61051 765.00637 L 409.61051 765.00637 Z" style="fill:rgb(32.1%,37.1%,66.4%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-15" d="M 409.61051 738.66655 L 427.61051 738.66655 L 427.61051 751.83646 L 409.61051 751.83646 Z" style="fill:rgb(80.7%,92.2%,61.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-16" d="M 409.61051 725.49664 L 427.61051 725.49664 L 427.61051 738.66655 L 409.61051 738.66655 Z" style="fill:rgb(79.6%,91.8%,61.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-17" d="M 409.61051 712.32673 L 427.61051 712.32673 L 427.61051 725.49664 L 409.61051 725.49664 Z" style="fill:rgb(71.7%,88.6%,63.4%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-18" d="M 409.61051 699.15682 L 427.61051 699.15682 L 427.61051 712.32673 L 409.61051 712.32673 Z" style="fill:rgb(99.7%,91.8%,61.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-19" d="M 409.61051 685.98691 L 427.61051 685.98691 L 427.61051 699.15682 L 409.61051 699.15682 Z" style="fill:rgb(80.8%,92.3%,61.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-20" d="M 409.61051 672.817 L 427.61051 672.817 L 427.61051 685.98691 L 409.61051 685.98691 Z" style="fill:rgb(87.8%,95.1%,60.1%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-21" d="M 409.61051 659.64709 L 427.61051 659.64709 L 427.61051 672.817 L 409.61051 672.817 Z" style="fill:rgb(75.3%,90.0%,62.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-22" d="M 409.61051 646.47718 L 427.61051 646.47718 L 427.61051 659.64709 L 409.61051 659.64709 Z" style="fill:rgb(50.9%,80.4%,64.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-23" d="M 409.61051 633.30727 L 427.61051 633.30727 L 427.61051 646.47718 L 409.61051 646.47718 Z" style="fill:rgb(96.9%,51.2%,30.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-24" d="M 409.61051 620.13736 L 427.61051 620.13736 L 427.61051 633.30727 L 409.61051 633.30727 Z" style="fill:rgb(72.5%,12.0%,28.4%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-25" d="M 409.61051 606.96746 L 427.61051 606.96746 L 427.61051 620.13736 L 409.61051 620.13736 Z" style="fill:rgb(99.1%,67.7%,37.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-26" d="M 409.61051 593.79755 L 427.61051 593.79755 L 427.61051 606.96746 L 409.61051 606.96746 Z" style="fill:rgb(84.1%,25.2%,30.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-27" d="M 409.61051 580.62764 L 427.61051 580.62764 L 427.61051 593.79755 L 409.61051 593.79755 Z" style="fill:rgb(62.0%,0.4%,25.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-28" d="M 409.61051 567.45773 L 427.61051 567.45773 L 427.61051 580.62764 L 409.61051 580.62764 Z" style="fill:rgb(93.5%,39.4%,27.1%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-29" d="M 409.61051 554.28782 L 427.61051 554.28782 L 427.61051 567.45773 L 409.61051 567.45773 Z" style="fill:rgb(85.7%,94.3%,60.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-30" d="M 409.61051 541.11791 L 427.61051 541.11791 L 427.61051 554.28782 L 409.61051 554.28782 Z" style="fill:rgb(79.8%,91.9%,61.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-31" d="M 409.61051 527.948 L 427.61051 527.948 L 427.61051 541.11791 L 409.61051 541.11791 Z" style="fill:rgb(88.2%,95.3%,60.0%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-32" d="M 409.61051 514.77809 L 427.61051 514.77809 L 427.61051 527.948 L 409.61051 527.948 Z" style="fill:rgb(69.8%,87.8%,63.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-33" d="M 409.61051 501.60818 L 427.61051 501.60818 L 427.61051 514.77809 L 409.61051 514.77809 Z" style="fill:rgb(68.2%,87.1%,64.1%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-34" d="M 409.61051 488.43827 L 427.61051 488.43827 L 427.61051 501.60818 L 409.61051 501.60818 Z" style="fill:rgb(58.1%,83.1%,64.4%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-35" d="M 409.61051 475.26836 L 427.61051 475.26836 L 427.61051 488.43827 L 409.61051 488.43827 Z" style="fill:rgb(94.7%,97.9%,66.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-36" d="M 409.61051 462.09846 L 427.61051 462.09846 L 427.61051 475.26836 L 409.61051 475.26836 Z" style="fill:rgb(99.6%,85.4%,52.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-37" d="M 409.61051 448.92855 L 427.61051 448.92855 L 427.61051 462.09846 L 409.61051 462.09846 Z" style="fill:rgb(99.5%,83.0%,50.4%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-38" d="M 409.61051 435.75864 L 427.61051 435.75864 L 427.61051 448.92855 L 409.61051 448.92855 Z" style="fill:rgb(99.7%,90.9%,59.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-39" d="M 409.61051 422.58873 L 427.61051 422.58873 L 427.61051 435.75864 L 409.61051 435.75864 Z" style="fill:rgb(99.9%,96.0%,68.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-40" d="M 409.61051 409.41882 L 427.61051 409.41882 L 427.61051 422.58873 L 409.61051 422.58873 Z" style="fill:rgb(92.5%,97.0%,63.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-41" d="M 409.61051 396.24891 L 427.61051 396.24891 L 427.61051 409.41882 L 409.61051 409.41882 Z" style="fill:rgb(99.7%,90.0%,58.1%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-42" d="M 409.61051 383.079 L 427.61051 383.079 L 427.61051 396.24891 L 409.61051 396.24891 Z" style="fill:rgb(99.6%,88.3%,55.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-43" d="M 409.61051 369.90909 L 427.61051 369.90909 L 427.61051 383.079 L 409.61051 383.079 Z" style="fill:rgb(98.1%,59.8%,34.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-44" d="M 409.61051 356.73918 L 427.61051 356.73918 L 427.61051 369.90909 L 409.61051 369.90909 Z" style="fill:rgb(99.3%,70.3%,39.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-45" d="M 409.61051 343.56927 L 427.61051 343.56927 L 427.61051 356.73918 L 409.61051 356.73918 Z" style="fill:rgb(24.3%,47.2%,71.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-46" d="M 409.61051 330.39936 L 427.61051 330.39936 L 427.61051 343.56927 L 409.61051 343.56927 Z" style="fill:rgb(26.3%,44.6%,70.0%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-47" d="M 409.61051 317.22945 L 427.61051 317.22945 L 427.61051 330.39936 L 409.61051 330.39936 Z" style="fill:rgb(78.1%,91.2%,62.1%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-48" d="M 409.61051 304.05955 L 427.61051 304.05955 L 427.61051 317.22945 L 409.61051 317.22945 Z" style="fill:rgb(77.1%,90.8%,62.3%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-49" d="M 409.61051 290.88964 L 427.61051 290.88964 L 427.61051 304.05955 L 409.61051 304.05955 Z" style="fill:rgb(80.9%,92.3%,61.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-50" d="M 409.61051 277.71973 L 427.61051 277.71973 L 427.61051 290.88964 L 409.61051 290.88964 Z" style="fill:rgb(90.1%,96.0%,59.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-51" d="M 409.61051 264.54982 L 427.61051 264.54982 L 427.61051 277.71973 L 409.61051 277.71973 Z" style="fill:rgb(99.3%,73.9%,42.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-52" d="M 409.61051 251.37991 L 427.61051 251.37991 L 427.61051 264.54982 L 409.61051 264.54982 Z" style="fill:rgb(99.7%,89.7%,57.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-53" d="M 409.61051 238.21 L 427.61051 238.21 L 427.61051 251.37991 L 409.61051 251.37991 Z" style="fill:rgb(99.9%,97.1%,70.0%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-54" d="M 409.61051 225.04009 L 427.61051 225.04009 L 427.61051 238.21 L 409.61051 238.21 Z" style="fill:rgb(97.1%,98.8%,70.3%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-55" d="M 409.61051 211.87018 L 427.61051 211.87018 L 427.61051 225.04009 L 409.61051 225.04009 Z" style="fill:rgb(81.0%,92.3%,61.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-56" d="M 409.61051 198.70027 L 427.61051 198.70027 L 427.61051 211.87018 L 409.61051 211.87018 Z" style="fill:rgb(77.0%,90.7%,62.3%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-57" d="M 409.61051 185.53036 L 427.61051 185.53036 L 427.61051 198.70027 L 409.61051 198.70027 Z" style="fill:rgb(99.4%,78.1%,46.3%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-58" d="M 409.61051 172.36045 L 427.61051 172.36045 L 427.61051 185.53036 L 409.61051 185.53036 Z" style="fill:rgb(99.7%,89.9%,58.0%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-59" d="M 409.61051 159.19054 L 427.61051 159.19054 L 427.61051 172.36045 L 409.61051 172.36045 Z" style="fill:rgb(99.4%,75.2%,43.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-60" d="M 409.61051 146.02064 L 427.61051 146.02064 L 427.61051 159.19054 L 409.61051 159.19054 Z" style="fill:rgb(98.7%,64.4%,36.3%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-61" d="M 409.61051 132.85073 L 427.61051 132.85073 L 427.61051 146.02064 L 409.61051 146.02064 Z" style="fill:rgb(99.4%,77.6%,45.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-62" d="M 409.61051 119.68082 L 427.61051 119.68082 L 427.61051 132.85073 L 409.61051 132.85073 Z" style="fill:rgb(99.3%,70.7%,40.1%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-63" d="M 409.61051 106.51091 L 427.61051 106.51091 L 427.61051 119.68082 L 409.61051 119.68082 Z" style="fill:rgb(85.2%,94.0%,60.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><g class="toytree-Annotation-TileLabel" transform="translate(418.611,74.0049)rotate(-90)"><text x="-24.006" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:helvetica;font-size:12.0px;font-weight:normal;vertical-align:baseline;white-space:pre">log mass</text></g></g><g class="toytree-Annotation-TipTiles" id="t04359ada66c34c81bf5eb466ea929863" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"><path id="TipTile-0" d="M 431.61051 936.21518 L 449.61051 936.21518 L 449.61051 949.38509 L 431.61051 949.38509 Z" style="fill:rgb(99.4%,76.3%,44.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-1" d="M 431.61051 923.04528 L 449.61051 923.04528 L 449.61051 936.21518 L 431.61051 936.21518 Z" style="fill:rgb(99.5%,84.1%,51.4%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-2" d="M 431.61051 909.87537 L 449.61051 909.87537 L 449.61051 923.04528 L 431.61051 923.04528 Z" style="fill:rgb(99.3%,74.5%,43.3%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-3" d="M 431.61051 896.70546 L 449.61051 896.70546 L 449.61051 909.87537 L 431.61051 909.87537 Z" style="fill:rgb(98.6%,64.1%,36.1%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-4" d="M 431.61051 883.53555 L 449.61051 883.53555 L 449.61051 896.70546 L 431.61051 896.70546 Z" style="fill:rgb(99.9%,98.4%,72.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-5" d="M 431.61051 870.36564 L 449.61051 870.36564 L 449.61051 883.53555 L 431.61051 883.53555 Z" style="fill:rgb(83.4%,93.3%,61.0%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-6" d="M 431.61051 857.19573 L 449.61051 857.19573 L 449.61051 870.36564 L 431.61051 870.36564 Z" style="fill:rgb(71.6%,88.5%,63.4%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-7" d="M 431.61051 844.02582 L 449.61051 844.02582 L 449.61051 857.19573 L 431.61051 857.19573 Z" style="fill:rgb(54.5%,81.8%,64.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-8" d="M 431.61051 830.85591 L 449.61051 830.85591 L 449.61051 844.02582 L 431.61051 844.02582 Z" style="fill:rgb(32.6%,67.8%,68.1%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-9" d="M 431.61051 817.686 L 449.61051 817.686 L 449.61051 830.85591 L 431.61051 830.85591 Z" style="fill:rgb(57.1%,82.8%,64.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-10" d="M 431.61051 804.51609 L 449.61051 804.51609 L 449.61051 817.686 L 431.61051 817.686 Z" style="fill:rgb(42.9%,77.2%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-11" d="M 431.61051 791.34618 L 449.61051 791.34618 L 449.61051 804.51609 L 431.61051 804.51609 Z" style="fill:rgb(46.9%,78.8%,64.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-12" d="M 431.61051 778.17627 L 449.61051 778.17627 L 449.61051 791.34618 L 431.61051 791.34618 Z" style="fill:rgb(23.2%,57.3%,72.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-13" d="M 431.61051 765.00637 L 449.61051 765.00637 L 449.61051 778.17627 L 431.61051 778.17627 Z" style="fill:rgb(58.4%,83.3%,64.4%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-14" d="M 431.61051 751.83646 L 449.61051 751.83646 L 449.61051 765.00637 L 431.61051 765.00637 Z" style="fill:rgb(36.9%,31.0%,63.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-15" d="M 431.61051 738.66655 L 449.61051 738.66655 L 449.61051 751.83646 L 431.61051 751.83646 Z" style="fill:rgb(93.6%,97.5%,65.0%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-16" d="M 431.61051 725.49664 L 449.61051 725.49664 L 449.61051 738.66655 L 431.61051 738.66655 Z" style="fill:rgb(71.6%,88.5%,63.4%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-17" d="M 431.61051 712.32673 L 449.61051 712.32673 L 449.61051 725.49664 L 431.61051 725.49664 Z" style="fill:rgb(58.4%,83.3%,64.4%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-18" d="M 431.61051 699.15682 L 449.61051 699.15682 L 449.61051 712.32673 L 431.61051 712.32673 Z" style="fill:rgb(99.9%,97.3%,70.3%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-19" d="M 431.61051 685.98691 L 449.61051 685.98691 L 449.61051 699.15682 L 431.61051 699.15682 Z" style="fill:rgb(71.0%,88.3%,63.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-20" d="M 431.61051 672.817 L 449.61051 672.817 L 449.61051 685.98691 L 431.61051 685.98691 Z" style="fill:rgb(75.9%,90.3%,62.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-21" d="M 431.61051 659.64709 L 449.61051 659.64709 L 449.61051 672.817 L 431.61051 672.817 Z" style="fill:rgb(85.0%,94.0%,60.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-22" d="M 431.61051 646.47718 L 449.61051 646.47718 L 449.61051 659.64709 L 431.61051 659.64709 Z" style="fill:rgb(76.1%,90.4%,62.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-23" d="M 431.61051 633.30727 L 449.61051 633.30727 L 449.61051 646.47718 L 431.61051 646.47718 Z" style="fill:rgb(97.6%,56.2%,32.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-24" d="M 431.61051 620.13736 L 449.61051 620.13736 L 449.61051 633.30727 L 431.61051 633.30727 Z" style="fill:rgb(62.0%,0.4%,25.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-25" d="M 431.61051 606.96746 L 449.61051 606.96746 L 449.61051 620.13736 L 431.61051 620.13736 Z" style="fill:rgb(99.6%,88.5%,55.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-26" d="M 431.61051 593.79755 L 449.61051 593.79755 L 449.61051 606.96746 L 431.61051 606.96746 Z" style="fill:rgb(94.9%,41.6%,26.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-27" d="M 431.61051 580.62764 L 449.61051 580.62764 L 449.61051 593.79755 L 431.61051 593.79755 Z" style="fill:rgb(86.9%,29.5%,29.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-28" d="M 431.61051 567.45773 L 449.61051 567.45773 L 449.61051 580.62764 L 431.61051 580.62764 Z" style="fill:rgb(99.3%,70.7%,40.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-29" d="M 431.61051 554.28782 L 449.61051 554.28782 L 449.61051 567.45773 L 431.61051 567.45773 Z" style="fill:rgb(91.8%,96.7%,62.1%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-30" d="M 431.61051 541.11791 L 449.61051 541.11791 L 449.61051 554.28782 L 431.61051 554.28782 Z" style="fill:rgb(69.4%,87.6%,63.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-31" d="M 431.61051 527.948 L 449.61051 527.948 L 449.61051 541.11791 L 431.61051 541.11791 Z" style="fill:rgb(99.7%,89.8%,57.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-32" d="M 431.61051 514.77809 L 449.61051 514.77809 L 449.61051 527.948 L 431.61051 527.948 Z" style="fill:rgb(89.2%,95.7%,59.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-33" d="M 431.61051 501.60818 L 449.61051 501.60818 L 449.61051 514.77809 L 431.61051 514.77809 Z" style="fill:rgb(87.3%,94.9%,60.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-34" d="M 431.61051 488.43827 L 449.61051 488.43827 L 449.61051 501.60818 L 431.61051 501.60818 Z" style="fill:rgb(42.0%,76.9%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-35" d="M 431.61051 475.26836 L 449.61051 475.26836 L 449.61051 488.43827 L 431.61051 488.43827 Z" style="fill:rgb(96.4%,98.6%,69.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-36" d="M 431.61051 462.09846 L 449.61051 462.09846 L 449.61051 475.26836 L 431.61051 475.26836 Z" style="fill:rgb(99.8%,94.1%,65.1%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-37" d="M 431.61051 448.92855 L 449.61051 448.92855 L 449.61051 462.09846 L 431.61051 462.09846 Z" style="fill:rgb(96.3%,98.5%,69.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-38" d="M 431.61051 435.75864 L 449.61051 435.75864 L 449.61051 448.92855 L 431.61051 448.92855 Z" style="fill:rgb(99.8%,94.8%,66.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-39" d="M 431.61051 422.58873 L 449.61051 422.58873 L 449.61051 435.75864 L 431.61051 435.75864 Z" style="fill:rgb(96.6%,98.6%,69.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-40" d="M 431.61051 409.41882 L 449.61051 409.41882 L 449.61051 422.58873 L 431.61051 422.58873 Z" style="fill:rgb(62.6%,84.9%,64.4%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-41" d="M 431.61051 396.24891 L 449.61051 396.24891 L 449.61051 409.41882 L 431.61051 409.41882 Z" style="fill:rgb(99.6%,88.0%,54.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-42" d="M 431.61051 383.079 L 449.61051 383.079 L 449.61051 396.24891 L 431.61051 396.24891 Z" style="fill:rgb(99.9%,95.4%,67.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-43" d="M 431.61051 369.90909 L 449.61051 369.90909 L 449.61051 383.079 L 431.61051 383.079 Z" style="fill:rgb(94.3%,40.6%,26.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-44" d="M 431.61051 356.73918 L 449.61051 356.73918 L 449.61051 369.90909 L 431.61051 369.90909 Z" style="fill:rgb(87.9%,30.9%,29.3%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-45" d="M 431.61051 343.56927 L 449.61051 343.56927 L 449.61051 356.73918 L 431.61051 356.73918 Z" style="fill:rgb(24.5%,58.8%,71.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-46" d="M 431.61051 330.39936 L 449.61051 330.39936 L 449.61051 343.56927 L 431.61051 343.56927 Z" style="fill:rgb(29.1%,64.0%,69.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-47" d="M 431.61051 317.22945 L 449.61051 317.22945 L 449.61051 330.39936 L 431.61051 330.39936 Z" style="fill:rgb(99.8%,94.2%,65.1%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-48" d="M 431.61051 304.05955 L 449.61051 304.05955 L 449.61051 317.22945 L 431.61051 317.22945 Z" style="fill:rgb(70.6%,88.1%,63.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-49" d="M 431.61051 290.88964 L 449.61051 290.88964 L 449.61051 304.05955 L 431.61051 304.05955 Z" style="fill:rgb(65.7%,86.2%,64.3%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-50" d="M 431.61051 277.71973 L 449.61051 277.71973 L 449.61051 290.88964 L 431.61051 290.88964 Z" style="fill:rgb(85.7%,94.3%,60.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-51" d="M 431.61051 264.54982 L 449.61051 264.54982 L 449.61051 277.71973 L 431.61051 277.71973 Z" style="fill:rgb(99.3%,74.0%,42.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-52" d="M 431.61051 251.37991 L 449.61051 251.37991 L 449.61051 264.54982 L 431.61051 264.54982 Z" style="fill:rgb(98.6%,99.4%,72.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-53" d="M 431.61051 238.21 L 449.61051 238.21 L 449.61051 251.37991 L 431.61051 251.37991 Z" style="fill:rgb(99.7%,99.9%,74.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-54" d="M 431.61051 225.04009 L 449.61051 225.04009 L 449.61051 238.21 L 431.61051 238.21 Z" style="fill:rgb(99.6%,87.5%,54.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-55" d="M 431.61051 211.87018 L 449.61051 211.87018 L 449.61051 225.04009 L 431.61051 225.04009 Z" style="fill:rgb(93.8%,97.5%,65.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-56" d="M 431.61051 198.70027 L 449.61051 198.70027 L 449.61051 211.87018 L 431.61051 211.87018 Z" style="fill:rgb(81.9%,92.7%,61.3%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-57" d="M 431.61051 185.53036 L 449.61051 185.53036 L 449.61051 198.70027 L 431.61051 198.70027 Z" style="fill:rgb(98.1%,60.0%,34.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-58" d="M 431.61051 172.36045 L 449.61051 172.36045 L 449.61051 185.53036 L 431.61051 185.53036 Z" style="fill:rgb(99.4%,77.9%,46.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-59" d="M 431.61051 159.19054 L 449.61051 159.19054 L 449.61051 172.36045 L 431.61051 172.36045 Z" style="fill:rgb(97.0%,52.2%,30.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-60" d="M 431.61051 146.02064 L 449.61051 146.02064 L 449.61051 159.19054 L 431.61051 159.19054 Z" style="fill:rgb(97.8%,58.1%,33.4%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-61" d="M 431.61051 132.85073 L 449.61051 132.85073 L 449.61051 146.02064 L 431.61051 146.02064 Z" style="fill:rgb(97.3%,54.4%,31.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-62" d="M 431.61051 119.68082 L 449.61051 119.68082 L 449.61051 132.85073 L 431.61051 132.85073 Z" style="fill:rgb(97.0%,52.4%,30.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><path id="TipTile-63" d="M 431.61051 106.51091 L 449.61051 106.51091 L 449.61051 119.68082 L 431.61051 119.68082 Z" style="fill:rgb(92.5%,97.0%,63.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.5"></path><g class="toytree-Annotation-TileLabel" transform="translate(440.611,78.0009)rotate(-90)"><text x="-20.01" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:helvetica;font-size:12.0px;font-weight:normal;vertical-align:baseline;white-space:pre">log rate</text></g></g><g class="toytree-mark-Toytree" id="tda499d59063748edbdd8356fcbc19144"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 368.0 936.2 L 368.0 942.8 L 369.6 942.8" id="64,0" style=""></path><path d="M 368.0 936.2 L 368.0 929.6 L 369.6 929.6" id="64,1" style=""></path><path d="M 363.5 926.3 L 363.5 916.5 L 369.6 916.5" id="65,2" style=""></path><path d="M 358.6 914.8 L 358.6 903.3 L 369.6 903.3" id="66,3" style=""></path><path d="M 309.2 902.5 L 309.2 890.1 L 369.6 890.1" id="67,4" style=""></path><path d="M 344.1 870.4 L 344.1 877.0 L 369.6 877.0" id="68,5" style=""></path><path d="M 344.1 870.4 L 344.1 863.8 L 369.6 863.8" id="68,6" style=""></path><path d="M 344.2 835.8 L 344.2 850.6 L 369.6 850.6" id="72,7" style=""></path><path d="M 369.5 830.9 L 369.5 837.4 L 369.6 837.4" id="70,8" style=""></path><path d="M 369.5 830.9 L 369.5 824.3 L 369.6 824.3" id="70,9" style=""></path><path d="M 365.4 821.0 L 365.4 811.1 L 369.6 811.1" id="71,10" style=""></path><path d="M 357.6 788.1 L 357.6 797.9 L 369.6 797.9" id="74,11" style=""></path><path d="M 361.3 778.2 L 361.3 784.8 L 369.6 784.8" id="73,12" style=""></path><path d="M 361.3 778.2 L 361.3 771.6 L 369.6 771.6" id="73,13" style=""></path><path d="M 353.5 773.2 L 353.5 758.4 L 369.6 758.4" id="75,14" style=""></path><path d="M 352.1 730.4 L 352.1 745.3 L 369.6 745.3" id="78,15" style=""></path><path d="M 367.7 725.5 L 367.7 732.1 L 369.6 732.1" id="76,16" style=""></path><path d="M 367.7 725.5 L 367.7 718.9 L 369.6 718.9" id="76,17" style=""></path><path d="M 357.8 715.6 L 357.8 705.7 L 369.6 705.7" id="77,18" style=""></path><path d="M 359.3 682.7 L 359.3 692.6 L 369.6 692.6" id="82,19" style=""></path><path d="M 360.5 672.8 L 360.5 679.4 L 369.6 679.4" id="81,20" style=""></path><path d="M 360.5 672.8 L 360.5 666.2 L 369.6 666.2" id="81,21" style=""></path><path d="M 354.7 667.9 L 354.7 653.1 L 369.6 653.1" id="83,22" style=""></path><path d="M 358.2 633.3 L 358.2 639.9 L 369.6 639.9" id="85,23" style=""></path><path d="M 358.2 633.3 L 358.2 626.7 L 369.6 626.7" id="85,24" style=""></path><path d="M 354.8 623.4 L 354.8 613.6 L 369.6 613.6" id="86,25" style=""></path><path d="M 346.5 611.9 L 346.5 600.4 L 369.6 600.4" id="87,26" style=""></path><path d="M 359.0 580.6 L 359.0 587.2 L 369.6 587.2" id="88,27" style=""></path><path d="M 359.0 580.6 L 359.0 574.0 L 369.6 574.0" id="88,28" style=""></path><path d="M 368.6 554.3 L 368.6 560.9 L 369.6 560.9" id="90,29" style=""></path><path d="M 368.6 554.3 L 368.6 547.7 L 369.6 547.7" id="90,30" style=""></path><path d="M 365.8 527.9 L 365.8 534.5 L 369.6 534.5" id="91,31" style=""></path><path d="M 365.8 527.9 L 365.8 521.4 L 369.6 521.4" id="91,32" style=""></path><path d="M 352.6 501.6 L 352.6 508.2 L 369.6 508.2" id="96,33" style=""></path><path d="M 352.6 501.6 L 352.6 495.0 L 369.6 495.0" id="96,34" style=""></path><path d="M 337.0 491.7 L 337.0 481.9 L 369.6 481.9" id="97,35" style=""></path><path d="M 368.8 462.1 L 368.8 468.7 L 369.6 468.7" id="98,36" style=""></path><path d="M 368.8 462.1 L 368.8 455.5 L 369.6 455.5" id="98,37" style=""></path><path d="M 365.2 435.8 L 365.2 442.3 L 369.6 442.3" id="99,38" style=""></path><path d="M 365.2 435.8 L 365.2 429.2 L 369.6 429.2" id="99,39" style=""></path><path d="M 351.3 425.9 L 351.3 416.0 L 369.6 416.0" id="100,40" style=""></path><path d="M 368.2 396.2 L 368.2 402.8 L 369.6 402.8" id="102,41" style=""></path><path d="M 368.2 396.2 L 368.2 389.7 L 369.6 389.7" id="102,42" style=""></path><path d="M 366.1 369.9 L 366.1 376.5 L 369.6 376.5" id="103,43" style=""></path><path d="M 366.1 369.9 L 366.1 363.3 L 369.6 363.3" id="103,44" style=""></path><path d="M 356.6 343.6 L 356.6 350.2 L 369.6 350.2" id="105,45" style=""></path><path d="M 356.6 343.6 L 356.6 337.0 L 369.6 337.0" id="105,46" style=""></path><path d="M 341.4 317.2 L 341.4 323.8 L 369.6 323.8" id="108,47" style=""></path><path d="M 341.4 317.2 L 341.4 310.6 L 369.6 310.6" id="108,48" style=""></path><path d="M 337.6 290.9 L 337.6 297.5 L 369.6 297.5" id="109,49" style=""></path><path d="M 337.6 290.9 L 337.6 284.3 L 369.6 284.3" id="109,50" style=""></path><path d="M 328.1 287.6 L 328.1 271.1 L 369.6 271.1" id="111,51" style=""></path><path d="M 320.7 272.8 L 320.7 258.0 L 369.6 258.0" id="112,52" style=""></path><path d="M 358.8 238.2 L 358.8 244.8 L 369.6 244.8" id="115,53" style=""></path><path d="M 358.8 238.2 L 358.8 231.6 L 369.6 231.6" id="115,54" style=""></path><path d="M 362.0 211.9 L 362.0 218.5 L 369.6 218.5" id="116,55" style=""></path><path d="M 362.0 211.9 L 362.0 205.3 L 369.6 205.3" id="116,56" style=""></path><path d="M 363.9 185.5 L 363.9 192.1 L 369.6 192.1" id="118,57" style=""></path><path d="M 363.9 185.5 L 363.9 178.9 L 369.6 178.9" id="118,58" style=""></path><path d="M 365.8 159.2 L 365.8 165.8 L 369.6 165.8" id="119,59" style=""></path><path d="M 365.8 159.2 L 365.8 152.6 L 369.6 152.6" id="119,60" style=""></path><path d="M 367.9 132.9 L 367.9 139.4 L 369.6 139.4" id="120,61" style=""></path><path d="M 367.9 132.9 L 367.9 126.3 L 369.6 126.3" id="120,62" style=""></path><path d="M 219.1 209.1 L 219.1 113.1 L 369.6 113.1" id="125,63" style=""></path><path d="M 363.5 926.3 L 363.5 936.2 L 368.0 936.2" id="65,64" style=""></path><path d="M 358.6 914.8 L 358.6 926.3 L 363.5 926.3" id="66,65" style=""></path><path d="M 309.2 902.5 L 309.2 914.8 L 358.6 914.8" id="67,66" style=""></path><path d="M 256.6 886.4 L 256.6 902.5 L 309.2 902.5" id="69,67" style=""></path><path d="M 256.6 886.4 L 256.6 870.4 L 344.1 870.4" id="69,68" style=""></path><path d="M 252.2 768.1 L 252.2 886.4 L 256.6 886.4" id="95,69" style=""></path><path d="M 365.4 821.0 L 365.4 830.9 L 369.5 830.9" id="71,70" style=""></path><path d="M 344.2 835.8 L 344.2 821.0 L 365.4 821.0" id="72,71" style=""></path><path d="M 342.1 793.8 L 342.1 835.8 L 344.2 835.8" id="80,72" style=""></path><path d="M 357.6 788.1 L 357.6 778.2 L 361.3 778.2" id="74,73" style=""></path><path d="M 353.5 773.2 L 353.5 788.1 L 357.6 788.1" id="75,74" style=""></path><path d="M 349.6 751.8 L 349.6 773.2 L 353.5 773.2" id="79,75" style=""></path><path d="M 357.8 715.6 L 357.8 725.5 L 367.7 725.5" id="77,76" style=""></path><path d="M 352.1 730.4 L 352.1 715.6 L 357.8 715.6" id="78,77" style=""></path><path d="M 349.6 751.8 L 349.6 730.4 L 352.1 730.4" id="79,78" style=""></path><path d="M 342.1 793.8 L 342.1 751.8 L 349.6 751.8" id="80,79" style=""></path><path d="M 340.7 730.8 L 340.7 793.8 L 342.1 793.8" id="84,80" style=""></path><path d="M 359.3 682.7 L 359.3 672.8 L 360.5 672.8" id="82,81" style=""></path><path d="M 354.7 667.9 L 354.7 682.7 L 359.3 682.7" id="83,82" style=""></path><path d="M 340.7 730.8 L 340.7 667.9 L 354.7 667.9" id="84,83" style=""></path><path d="M 302.7 649.8 L 302.7 730.8 L 340.7 730.8" id="94,84" style=""></path><path d="M 354.8 623.4 L 354.8 633.3 L 358.2 633.3" id="86,85" style=""></path><path d="M 346.5 611.9 L 346.5 623.4 L 354.8 623.4" id="87,86" style=""></path><path d="M 341.1 596.3 L 341.1 611.9 L 346.5 611.9" id="89,87" style=""></path><path d="M 341.1 596.3 L 341.1 580.6 L 359.0 580.6" id="89,88" style=""></path><path d="M 326.8 568.7 L 326.8 596.3 L 341.1 596.3" id="93,89" style=""></path><path d="M 345.0 541.1 L 345.0 554.3 L 368.6 554.3" id="92,90" style=""></path><path d="M 345.0 541.1 L 345.0 527.9 L 365.8 527.9" id="92,91" style=""></path><path d="M 326.8 568.7 L 326.8 541.1 L 345.0 541.1" id="93,92" style=""></path><path d="M 302.7 649.8 L 302.7 568.7 L 326.8 568.7" id="94,93" style=""></path><path d="M 252.2 768.1 L 252.2 649.8 L 302.7 649.8" id="95,94" style=""></path><path d="M 51.0 488.6 L 51.0 768.1 L 252.2 768.1" id="126,95" style=""></path><path d="M 337.0 491.7 L 337.0 501.6 L 352.6 501.6" id="97,96" style=""></path><path d="M 276.1 415.0 L 276.1 491.7 L 337.0 491.7" id="114,97" style=""></path><path d="M 344.9 444.0 L 344.9 462.1 L 368.8 462.1" id="101,98" style=""></path><path d="M 351.3 425.9 L 351.3 435.8 L 365.2 435.8" id="100,99" style=""></path><path d="M 344.9 444.0 L 344.9 425.9 L 351.3 425.9" id="101,100" style=""></path><path d="M 310.0 403.7 L 310.0 444.0 L 344.9 444.0" id="107,101" style=""></path><path d="M 347.3 383.1 L 347.3 396.2 L 368.2 396.2" id="104,102" style=""></path><path d="M 347.3 383.1 L 347.3 369.9 L 366.1 369.9" id="104,103" style=""></path><path d="M 339.0 363.3 L 339.0 383.1 L 347.3 383.1" id="106,104" style=""></path><path d="M 339.0 363.3 L 339.0 343.6 L 356.6 343.6" id="106,105" style=""></path><path d="M 310.0 403.7 L 310.0 363.3 L 339.0 363.3" id="107,106" style=""></path><path d="M 308.6 338.2 L 308.6 403.7 L 310.0 403.7" id="113,107" style=""></path><path d="M 335.3 304.1 L 335.3 317.2 L 341.4 317.2" id="110,108" style=""></path><path d="M 335.3 304.1 L 335.3 290.9 L 337.6 290.9" id="110,109" style=""></path><path d="M 328.1 287.6 L 328.1 304.1 L 335.3 304.1" id="111,110" style=""></path><path d="M 320.7 272.8 L 320.7 287.6 L 328.1 287.6" id="112,111" style=""></path><path d="M 308.6 338.2 L 308.6 272.8 L 320.7 272.8" id="113,112" style=""></path><path d="M 276.1 415.0 L 276.1 338.2 L 308.6 338.2" id="114,113" style=""></path><path d="M 229.9 305.2 L 229.9 415.0 L 276.1 415.0" id="124,114" style=""></path><path d="M 335.2 225.0 L 335.2 238.2 L 358.8 238.2" id="117,115" style=""></path><path d="M 335.2 225.0 L 335.2 211.9 L 362.0 211.9" id="117,116" style=""></path><path d="M 232.7 195.4 L 232.7 225.0 L 335.2 225.0" id="123,117" style=""></path><path d="M 348.8 165.8 L 348.8 185.5 L 363.9 185.5" id="122,118" style=""></path><path d="M 363.2 146.0 L 363.2 159.2 L 365.8 159.2" id="121,119" style=""></path><path d="M 363.2 146.0 L 363.2 132.9 L 367.9 132.9" id="121,120" style=""></path><path d="M 348.8 165.8 L 348.8 146.0 L 363.2 146.0" id="122,121" style=""></path><path d="M 232.7 195.4 L 232.7 165.8 L 348.8 165.8" id="123,122" style=""></path><path d="M 229.9 305.2 L 229.9 195.4 L 232.7 195.4" id="124,123" style=""></path><path d="M 219.1 209.1 L 219.1 305.2 L 229.9 305.2" id="125,124" style=""></path><path d="M 51.0 488.6 L 51.0 209.1 L 219.1 209.1" id="126,125" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(369.611,942.8)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(369.611,929.63)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(369.611,916.46)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(369.611,903.29)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(369.611,890.121)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(369.611,876.951)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r43</text></g><g class="toytree-TipLabel" transform="translate(369.611,863.781)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(369.611,850.611)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r44</text></g><g class="toytree-TipLabel" transform="translate(369.611,837.441)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(369.611,824.271)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r30</text></g><g class="toytree-TipLabel" transform="translate(369.611,811.101)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r38</text></g><g class="toytree-TipLabel" transform="translate(369.611,797.931)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r53</text></g><g class="toytree-TipLabel" transform="translate(369.611,784.761)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r50</text></g><g class="toytree-TipLabel" transform="translate(369.611,771.591)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r49</text></g><g class="toytree-TipLabel" transform="translate(369.611,758.421)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r51</text></g><g class="toytree-TipLabel" transform="translate(369.611,745.252)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(369.611,732.082)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(369.611,718.912)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(369.611,705.742)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(369.611,692.572)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r52</text></g><g class="toytree-TipLabel" transform="translate(369.611,679.402)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r61</text></g><g class="toytree-TipLabel" transform="translate(369.611,666.232)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(369.611,653.062)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(369.611,639.892)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(369.611,626.722)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r31</text></g><g class="toytree-TipLabel" transform="translate(369.611,613.552)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r40</text></g><g class="toytree-TipLabel" transform="translate(369.611,600.383)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(369.611,587.213)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(369.611,574.043)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(369.611,560.873)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(369.611,547.703)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r63</text></g><g class="toytree-TipLabel" transform="translate(369.611,534.533)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(369.611,521.363)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(369.611,508.193)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r48</text></g><g class="toytree-TipLabel" transform="translate(369.611,495.023)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(369.611,481.853)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(369.611,468.683)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r32</text></g><g class="toytree-TipLabel" transform="translate(369.611,455.514)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r34</text></g><g class="toytree-TipLabel" transform="translate(369.611,442.344)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r46</text></g><g class="toytree-TipLabel" transform="translate(369.611,429.174)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r33</text></g><g class="toytree-TipLabel" transform="translate(369.611,416.004)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r45</text></g><g class="toytree-TipLabel" transform="translate(369.611,402.834)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(369.611,389.664)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r35</text></g><g class="toytree-TipLabel" transform="translate(369.611,376.494)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(369.611,363.324)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r36</text></g><g class="toytree-TipLabel" transform="translate(369.611,350.154)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r37</text></g><g class="toytree-TipLabel" transform="translate(369.611,336.984)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r42</text></g><g class="toytree-TipLabel" transform="translate(369.611,323.814)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r58</text></g><g class="toytree-TipLabel" transform="translate(369.611,310.645)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(369.611,297.475)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r54</text></g><g class="toytree-TipLabel" transform="translate(369.611,284.305)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r47</text></g><g class="toytree-TipLabel" transform="translate(369.611,271.135)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r39</text></g><g class="toytree-TipLabel" transform="translate(369.611,257.965)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(369.611,244.795)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r57</text></g><g class="toytree-TipLabel" transform="translate(369.611,231.625)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r29</text></g><g class="toytree-TipLabel" transform="translate(369.611,218.455)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r62</text></g><g class="toytree-TipLabel" transform="translate(369.611,205.285)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(369.611,192.115)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r59</text></g><g class="toytree-TipLabel" transform="translate(369.611,178.945)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r60</text></g><g class="toytree-TipLabel" transform="translate(369.611,165.775)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(369.611,152.606)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r28</text></g><g class="toytree-TipLabel" transform="translate(369.611,139.436)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r41</text></g><g class="toytree-TipLabel" transform="translate(369.611,126.266)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r56</text></g><g class="toytree-TipLabel" transform="translate(369.611,113.096)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r55</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>



```python
# Inspect the association on the response scale.
canvas = toyplot.Canvas(width=550, height=350)
axes = canvas.cartesian(xlabel="Standardized log mass", ylabel="Log rate")
axes.scatterplot(data.log_mass, data.log_rate, size=5, color="darkcyan");
```


<div class="toyplot" id="ta75d246f631b44229a7469f4840ec213" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="550.0px" height="350.0px" viewBox="0 0 550.0 350.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t472cac27dd0743949b08551df2eb5c58"><g class="toyplot-coordinates-Cartesian" id="td33ba561f93a49f9a9a317e0f3283634"><clipPath id="te040029696cb4cdcb2e107cf84eac1e6"><rect x="40.0" y="40.0" width="470.0" height="270.0"></rect></clipPath><g clip-path="url(#te040029696cb4cdcb2e107cf84eac1e6)"><g class="toyplot-mark-Point" id="t389bb5fb17a642b5a1d01e849c806480"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(423.81814369695326, 136.093227856746)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(414.52528436384205, 145.7937617362336)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(441.3971104298077, 133.77524606762452)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(481.42359820443994, 121.99309620691997)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(338.5910664751566, 171.7105060725382)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(150.0952646783714, 206.73238917400195)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(221.22974475245272, 219.2406554308583)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(174.56201283173652, 235.38015034024585)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(109.6260205877926, 257.4652581835841)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(108.70317288225455, 233.06322069544288)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(155.31658826673012, 245.85820067783868)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(125.10395721705564, 242.25588588052184)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(56.60873866934258, 268.7279996610796)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(140.0026888593803, 231.85252322888215)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(68.69327043119878, 297.54901960784315)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(214.9711800990616, 190.9374845566586)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(212.75298461225066, 219.2423677894029)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(197.72799757513496, 231.83484920942388)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(306.75748556265796, 169.51189220220166)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(215.08426067247052, 219.88585592337384)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(228.33774008016724, 214.68389845783548)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(204.55509116648713, 205.0213998925226)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(162.60615204712812, 214.40197693302576)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(394.702545776342, 114.43901340630129)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(476.09509497705017, 52.45098039215686)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(366.16955490255697, 151.7213135685844)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(451.3497845347639, 99.93322569787375)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(497.5503245230351, 83.82175637173445)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(417.2880847527044, 129.12202602702155)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(224.51172369083426, 195.48092989753775)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(213.20574199281185, 221.51356233333132)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(229.19622347473646, 154.40219507291275)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(194.0232115366153, 200.56694438413493)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(191.01395579452657, 202.61488270824114)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(174.23377992695384, 246.70326898486348)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(253.20987950009211, 184.06023677371428)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(326.56891328096407, 163.1842556025353)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(332.14058628311193, 184.15337484412532)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(310.15566681092866, 164.59485064147708)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(291.49893608631567, 183.45035355539116)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(243.22022953430562, 228.05405777857268)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(313.4350175931121, 150.87169015343804)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(319.6534607374397, 165.70570528462162)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(379.7948005691345, 98.60929277763094)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(360.67776497448256, 85.78332196925882)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(88.59019397053326, 267.16092620812776)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(83.5395594217357, 261.5763160509423)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(209.93314827686334, 163.2775315985584)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(208.05299070605705, 220.2512219420503)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(215.25408479285736, 225.20704048063675)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(232.75605565731465, 204.26492781756713)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(352.44659470544354, 133.21518176036355)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(314.55480803820063, 178.54601858889828)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(287.67711206960746, 175.64076284761552)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(263.813874722217, 150.0701551160113)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(215.4880064637929, 190.60650936431128)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(207.76043764307505, 208.2755362061434)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(343.18255868380913, 118.01540395060493)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(313.5399933570709, 138.10601539414282)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(349.52586102930616, 110.58839737801617)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(371.9236511829874, 116.27970794948985)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(344.17261523879864, 112.6697145522221)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(359.66670223293215, 110.73282890075669)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(223.4285769762505, 193.76683753535295)"><circle r="2.5"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="t001962eeaaa2496d98396721318b2ad9" transform="translate(50.0,300.0)translate(0,10.0)"><line x1="6.608738669342578" y1="0" x2="447.5503245230351" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-2</text></g><g transform="translate(108.57415359830892,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1</text></g><g transform="translate(217.14830719661785,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(325.7224607949268,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(434.2966143932357,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g><g transform="translate(225.0,22)"><text x="-65.35199999999999" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Standardized log mass</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="tc3ba6be3dddf4bb293f7811861a0ab10" transform="translate(50.0,300.0)rotate(-90.0)translate(0,-10.0)"><line x1="2.450980392156853" y1="0" x2="247.54901960784315" y2="0" style=""></line><g><g transform="translate(33.33769046532351,-6)"><text x="-4.445" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1</text></g><g transform="translate(97.12262831004207,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(160.90756615476064,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(224.69250399947921,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g><g transform="translate(125.0,-22)"><text x="-23.67" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Log rate</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "ta75d246f631b44229a7469f4840ec213";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t472cac27dd0743949b08551df2eb5c58";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t389bb5fb17a642b5a1d01e849c806480","data","point",["x", "y0"],[[1.4429754348347559, 1.357385457615205, 1.6048829068275028, 1.9735386729384508, 0.6580088990871162, -1.0780930694731163, -0.42292351284680296, -0.8527470976879289, -1.450826751932227, -1.459326451676167, -1.0300031381651917, -1.3082703873067503, -1.9391315663045103, -1.1710486715617177, -1.8278294620618627, -0.48056674050249226, -0.5009969756302518, -0.6393815408252386, 0.36481222329010204, -0.4795252350459794, -0.35745677797349285, -0.5765019938511926, -0.9628641042532429, 1.1748121845981478, 1.9244615855212772, 0.912014917217659, 1.6965499728382407, 2.1220705820911485, 1.3828316646294814, -0.39269551815734977, -0.4968269465252011, -0.3495498925305232, -0.6735037136973039, -0.7012198472554072, -0.8557702196180067, -0.12837703297318515, 0.5472813198635119, 0.5985980726770899, 0.3961104755504234, 0.22427647909453322, -0.22038465757549264, 0.426314264145598, 0.4835879608610609, 1.0375074512602156, 0.8614339110935649, -1.6445729237429274, -1.691090758618098, -0.5269685005460237, -0.5442853066964294, -0.47796110477409964, -0.3167627874544066, 0.785622403508695, 0.43662786464790015, 0.18907635189991787, -0.030711107237706228, -0.4758066171434522, -0.5469798067527167, 0.7002978974949665, 0.42728112191496365, 0.7587215843050451, 0.965011842265943, 0.7094166105788597, 0.8521217248315285, -0.4026716190864077], [1.0470205990604673, 0.894938709397063, 1.0833611814525757, 1.2680779854320297, 0.48862422180756815, -0.06043773991641843, -0.25653836616939335, -0.5095682421046552, -0.8558115495309859, -0.4732441548970545, -0.6738397878902936, -0.6173638404481806, -1.0323852338216897, -0.45426322448511014, -1.484232032150896, 0.18718975884818434, -0.25656521198287896, -0.4539861368206016, 0.5230933918754131, -0.2666536146013387, -0.18509897738898812, -0.03361339330273011, -0.18067910124995323, 1.3865084967074148, 2.3583371933983384, 0.8020084341213989, 1.613925629945691, 1.8665161296865846, 1.1563128875737139, 0.11595906560928967, -0.29217227880259655, 0.7599784252366242, 0.03622214560195408, 0.004115218899417905, -0.6870885004481411, 0.29500906565203655, 0.6222960690822283, 0.2935488765610349, 0.6001812080099198, 0.30457062107453836, -0.394712089394933, 0.8153285602178567, 0.5827655816774324, 1.6346818298414387, 1.8357633271628961, -1.0078171538657783, -0.9202634092688807, 0.6208337176372808, -0.27238170701660347, -0.3500774562960206, -0.021753664336667144, 1.0921416918079265, 0.38145922725978293, 0.42700690417930154, 0.82789477199936, 0.19237868280940357, -0.08463070904493264, 1.3304389814715418, 1.0154647552294855, 1.4468772319981702, 1.3576506721898207, 1.4142470022835505, 1.4446128804502845, 0.14283206133686452]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t001962eeaaa2496d98396721318b2ad9",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.144632816248902, "min": -2.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 450.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tc3ba6be3dddf4bb293f7811861a0ab10",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.396762885653831, "min": -1.5226577244063881}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


Species with greater log mass generally have greater log rate in the scatter plot. The tree places those observations in their phylogenetic context, but resemblance among relatives can arise through the predictor as well as through the residuals. We need to fit the regression before estimating the phylogenetic dependence that remains.

See [PGLS simulation](pcm-simulate-pgls.md) for more on generating these data and [tip tiles](anno-add-tip-tiles.md) for the tree annotations.

## Fit PGLS

Fit log rate as a function of standardized log mass. The formula includes an intercept by default. Leaving `lambda_` unspecified estimates lambda by maximum likelihood along with the regression parameters. Data rows are matched to the tree by species labels, so their order need not match the tip order.


```python
# Fit the relationship and estimate residual dependence.
fit = tree.pcm.pgls("log_rate ~ log_mass", data=data)
fit
```




<div style='font-family:sans-serif;line-height:1.3;'><div style='font-weight:600;margin-bottom:4px;'>PCMPGLSResult</div><table style='border-collapse:collapse;margin-bottom:6px;'><tr><th style='text-align:left;padding:2px 8px 2px 0;'>response</th><td style='text-align:left;padding:2px 0;'>log_rate</td></tr><tr><th style='text-align:left;padding:2px 8px 2px 0;'>nobs</th><td style='text-align:left;padding:2px 0;'>64</td></tr><tr><th style='text-align:left;padding:2px 8px 2px 0;'>k_params</th><td style='text-align:left;padding:2px 0;'>2</td></tr><tr><th style='text-align:left;padding:2px 8px 2px 0;'>lambda</th><td style='text-align:left;padding:2px 0;'>0.679084</td></tr><tr><th style='text-align:left;padding:2px 8px 2px 0;'>lambda_optimized</th><td style='text-align:left;padding:2px 0;'>True</td></tr><tr><th style='text-align:left;padding:2px 8px 2px 0;'>lambda_bounds</th><td style='text-align:left;padding:2px 0;'>(0, 1.00041)</td></tr><tr><th style='text-align:left;padding:2px 8px 2px 0;'>log_likelihood</th><td style='text-align:left;padding:2px 0;'>-16.3208</td></tr><tr><th style='text-align:left;padding:2px 8px 2px 0;'>sigma2</th><td style='text-align:left;padding:2px 0;'>0.205148</td></tr><tr><th style='text-align:left;padding:2px 8px 2px 0;'>sigma2_ml</th><td style='text-align:left;padding:2px 0;'>0.198737</td></tr><tr><th style='text-align:left;padding:2px 8px 2px 0;'>uncertainty</th><td style='text-align:left;padding:2px 0;'>conditional normal approximation</td></tr><tr><th style='text-align:left;padding:2px 8px 2px 0;'>df_resid</th><td style='text-align:left;padding:2px 0;'>62</td></tr><tr><th style='text-align:left;padding:2px 8px 2px 0;'>R_squared</th><td style='text-align:left;padding:2px 0;'>0.836045</td></tr><tr><th style='text-align:left;padding:2px 8px 2px 0;'>converged</th><td style='text-align:left;padding:2px 0;'>True</td></tr></table><table class="dataframe toytree-pgls-coef">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>coef</th>
      <th>std err</th>
      <th>z</th>
      <th>p</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>Intercept</th>
      <td>0.356683</td>
      <td>0.221726</td>
      <td>1.608664</td>
      <td>0.10769</td>
    </tr>
    <tr>
      <th>log_mass</th>
      <td>0.772480</td>
      <td>0.049549</td>
      <td>15.590262</td>
      <td>0.00000</td>
    </tr>
  </tbody>
</table><div style='margin-top:6px;'><strong>optimizer_message:</strong> Profile grid and bounded local searches completed.</div></div>



The fit estimates a slope of 0.772 and an intercept of 0.357. It also estimates residual lambda at 0.679. Start with the coefficients to answer the biological question, then examine lambda to understand the residual dependence assumed by this fit.

## Interpret coefficients

The slope estimates the expected difference in log rate for a one-standard-deviation increase in log mass. The intercept estimates expected log rate at mean log mass, because we centered the predictor. Neither coefficient establishes a causal effect.

The table below puts the estimates and their 95% intervals beside the generating values. In an empirical analysis the generating values would be unknown.


```python
# These intervals condition on the estimated covariance parameters.
coefficients = pd.DataFrame({"estimate": fit.params, "SE": fit.bse})
coefficients = coefficients.join(fit.conf_int())
coefficients["generating value"] = [0.3, 0.8]
coefficients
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
      <th>estimate</th>
      <th>SE</th>
      <th>lower</th>
      <th>upper</th>
      <th>generating value</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>Intercept</th>
      <td>0.356683</td>
      <td>0.221726</td>
      <td>-0.077893</td>
      <td>0.791259</td>
      <td>0.3</td>
    </tr>
    <tr>
      <th>log_mass</th>
      <td>0.772480</td>
      <td>0.049549</td>
      <td>0.675366</td>
      <td>0.869594</td>
      <td>0.8</td>
    </tr>
  </tbody>
</table>
</div>



**The main conclusion is a positive association:** a one-standard-deviation increase in log mass corresponds to an estimated increase of about 0.77 in log rate. The slope interval, approximately 0.68–0.87, is above zero and contains the generating slope of 0.8. The intercept estimate of 0.36 is also close to its generating value of 0.3, though much less precise.

These intervals treat the estimated covariance parameters as known. That makes them approximate, and they can be too narrow when lambda is estimated. The positive slope is clear in this example, but the interval should not be taken as an exact statement of uncertainty. The [validation section](#validation) explains what repeated simulations tell us about this limitation.

When lambda is fixed and there is no observation error, coefficient tests and intervals use a Student's t distribution with residual degrees of freedom. Under the Gaussian model this gives exact coverage. Fits with estimated lambda or nonzero observation error instead report a conditional normal approximation.

## Residual dependence

Does the body-size conclusion depend on how we model resemblance among relatives? To explore that, fit the same regression with three fixed values of lambda: independent residuals (`0`), the generating value (`0.9`), and Brownian residual covariance (`1`). Lambda describes the residuals after accounting for body mass, rather than phylogenetic signal in the raw response ([Pagel](#references)).

On this ultrametric tree without observation error, lambda zero gives ordinary least squares. On a non-ultrametric tree, lambda zero still removes residual correlations, but the species can have different residual variances.


```python
# Hold the covariance assumption fixed in each comparison.
fixed = {
    value: tree.pcm.pgls("log_rate ~ log_mass", data=data, lambda_=value)
    for value in [0, 0.9, 1]
}
pd.DataFrame({
    value: {"slope": result.params["log_mass"], "SE": result.bse["log_mass"],
            "log likelihood": result.log_likelihood}
    for value, result in fixed.items()
}).T.rename_axis("fixed lambda")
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
      <th>slope</th>
      <th>SE</th>
      <th>log likelihood</th>
    </tr>
    <tr>
      <th>fixed lambda</th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0.0</th>
      <td>0.762668</td>
      <td>0.042863</td>
      <td>-20.792988</td>
    </tr>
    <tr>
      <th>0.9</th>
      <td>0.791217</td>
      <td>0.057747</td>
      <td>-17.494572</td>
    </tr>
    <tr>
      <th>1.0</th>
      <td>0.795918</td>
      <td>0.145959</td>
      <td>-61.092551</td>
    </tr>
  </tbody>
</table>
</div>



All three fits give a positive slope, so the direction of the association is consistent across these assumptions. Its magnitude and uncertainty change: the slope is about 0.76 with independent residuals, 0.79 at lambda 0.9, and 0.80 at lambda 1. The Brownian assumption also gives a much lower likelihood for these data.

The freely estimated lambda of 0.68 gives a higher likelihood than any of these fixed choices. It describes some remaining dependence among relatives, but it is a point estimate, not a precise measure of how strongly ancestry matters. In particular, it does not mean that phylogeny explains 68% of the response variation. For uncertainty in lambda itself, see [Bayesian PGLS](pgls-bayesian.md).

This comparison shows why choosing a residual model matters even when every fitted slope is positive. It does not imply that ordinary least squares always gives a biased slope.

## Check the fit

Before relying on the estimates, check that optimization completed and that the intended species were included. A lambda estimate at a boundary, a nearly flat likelihood profile, or failed local searches may call for closer inspection. The information-condition value describes numerical difficulty in estimating coefficients, rather than a biological property of the data.


```python
# Record numerical diagnostics and the species actually analyzed.
print(fit.diagnostics)
print("Species retained:", len(fit.retained_tips))
print("Species dropped:", fit.dropped_tips)
print("Uncertainty:", fit.uncertainty)
```

    {'failed_local_searches': 0, 'lambda_at_boundary': False, 'lambda_profile_flat': False, 'information_condition': 20.033688051314666, 'process_variance_at_zero': False}
    Species retained: 64
    Species dropped: ()
    Uncertainty: conditional normal approximation


Here all 64 species were retained, no local searches failed, and lambda was neither at a boundary nor flagged as having a flat profile. These checks reveal no obvious fitting problem. They do not test whether the biological assumptions are appropriate or remove the uncertainty-interval limitation described above.

Two variance estimates appear in the fit summary. `sigma2_ml` is the process variance used in the maximum-likelihood calculation. Without observation error, `sigma2` uses residual degrees of freedom to estimate coefficient uncertainty. With observation error, both report the fitted maximum-likelihood process variance.

## Bootstrap uncertainty

As an optional check on coefficient uncertainty, a parametric bootstrap generates new responses from the fitted model and fits each one again, including re-estimating lambda. This lets us examine how the coefficients vary across simulated datasets resembling the observed one. The percentile intervals below contain the middle 95% of those bootstrap estimates.


```python
# Refit the covariance in every bootstrap replicate.
bootstrap = fit.bootstrap(nrep=199, seed=7111)
print("All replicates completed:", bootstrap["complete"])
bootstrap["intervals"]
```

    All replicates completed: True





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
      <th>lower</th>
      <th>upper</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>Intercept</th>
      <td>-0.10538</td>
      <td>0.733299</td>
    </tr>
    <tr>
      <th>log_mass</th>
      <td>0.66763</td>
      <td>0.881282</td>
    </tr>
  </tbody>
</table>
</div>



All 199 refits completed. The bootstrap slope interval is about 0.67–0.88, similar to the earlier interval and again entirely positive. Thus this check supports the same interpretation of the example, although agreement between two intervals does not establish that either has exact 95% coverage.

For an analysis using bootstrap intervals, use more replicates to stabilize their endpoints and inspect `bootstrap["replicates"]` for failed fits. Intervals are withheld if any refit fails. The [validation study](#validation) also found that these bootstrap intervals could miss the generating value too often, especially for the intercept.

## Measurement error

If each response is a species mean estimated from a sample of individuals, its standard error describes uncertainty that can be included in the regression. Pass known response standard errors as `y_stderr` to account for that uncertainty separately from evolutionary residual variation ([Ives et al.](#references)).

To demonstrate this, we add measurement noise to the simulated log rates and supply the standard errors used to generate it. These standard errors are in response units. This option does not model measurement error in the predictor.


```python
# Add measurement noise, then supply its known standard errors.
se = pd.Series(np.linspace(0.05, 0.2, tree.ntips), index=data.index)
observed = data.copy()
observed["log_rate"] += np.random.default_rng(7112).normal(size=tree.ntips) * se
fit_error = tree.pcm.pgls("log_rate ~ log_mass", data=observed, y_stderr=se)
fit_error.conf_int()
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
      <th>lower</th>
      <th>upper</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>Intercept</th>
      <td>-0.161166</td>
      <td>0.937180</td>
    </tr>
    <tr>
      <th>log_mass</th>
      <td>0.652861</td>
      <td>0.867433</td>
    </tr>
  </tbody>
</table>
</div>



The slope interval remains positive, at about 0.65–0.87, so adding this amount of response measurement error leaves the example's main conclusion unchanged. The intercept interval is wider than in the original fit. Both intervals remain conditional approximations.

With response error, the covariance is `sigma2 * V_lambda + diag(SE**2)`: known error variances are added to the phylogenetic covariance, not multiplied by the process variance. Missing standard-error entries are treated as zero error, so check that the supplied values are complete.

## Missing data

Check which species contribute to a fit when your data table contains missing values. A species is excluded if a variable used in the formula is missing; missing values in unrelated columns do not remove it. The example below removes one predictor value and then checks the resulting analysis sample.


```python
# Exclude one species through a missing formula predictor.
incomplete = data.copy()
incomplete.loc[incomplete.index[0], "log_mass"] = np.nan
filtered = tree.pcm.pgls("log_rate ~ log_mass", data=incomplete)
filtered.dropped_tips
```




    ('r22',)



The fit reports `r22` as the excluded species, as intended. In your own data, review this list before interpreting the regression. Systematic missingness can change which species are represented and bias the biological conclusion. The retained data must also provide enough information to estimate every coefficient, with more species than coefficients and no redundant predictors.

## Validation

We checked the PGLS calculations against independent Gaussian calculations and matched calculations in R. Those comparisons support the coefficient estimates, likelihoods, and variance calculations when the covariance is fixed. Separate tests check species matching, missing-data handling, and bootstrap refitting.

We also asked whether the uncertainty intervals work as advertised by repeatedly simulating data with known parameter values. A 95% interval should contain the generating value in about 95 out of 100 repeated datasets. In our simulations without observation error, fixing lambda at its generating value gave results close to that expectation: coverage was about 94–96% for the coefficients.

Estimating lambda made the reported intervals too narrow. Across the scenarios without observation error, the slope interval contained the generating value in only about 87–92% of datasets, and the intercept interval did so in about 80–85%. The measurement-error scenario also fell below 95%. These results come from 500 datasets per scenario, so the percentages themselves have sampling uncertainty.

The bootstrap did not fully solve this problem. In a smaller study of 50 datasets, its intervals contained the generating intercept in 80% and the slope in 92% of datasets. That study is too small to give precise coverage estimates, but it provides no basis for treating the bootstrap as a reliable correction.

For this tutorial, the positive slope appears consistently across the fitted covariance assumptions and the bootstrap analysis. The main caution concerns how precisely we can estimate it. In your own analysis, a coefficient only just distinguishable from zero deserves particular care when lambda is estimated. A successful optimizer alone does not make its interval reliable.

The [PGLS validation record](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/README-pgls.md) provides the study designs, full results, and code for reproducing these checks.

## Related analyses

The fitted coefficients answer this tutorial's regression question. The following methods address related questions or offer a different approach to inference, depending on your aims:

- [Phylogenetic ANOVA](pcm-anova.md) tests categorical effects and compares nested regression models, for example when asking whether groups differ after accounting for other predictors.
- [Bayesian PGLS](pgls-bayesian.md) estimates a joint posterior for coefficients and covariance parameters using explicit priors. It uses a similar simulated example and examines uncertainty in lambda as well as in the slope.
- [Ancestral prediction](pcm-asr-pgls.md) fits a regression to reconstruct ancestral response values with predictor information. It addresses a historical question beyond the association among observed species.

For several correlated responses, see the Cookbook on [multivariate PGLS: modeling correlated traits](cookbook-pgls-multivariate-pigments.md). It introduces multivariate PGLS, joint tests, and known response uncertainty using a simulated flower experiment. For independent assay replicates and uncertain population predictors, see [hierarchical PGLS](cookbook-pgls-replicate-uncertainty.md). For a cutoff in an observed continuous predictor, see [phylogenetic threshold regression](cookbook-pgls-threshold-switches.md), which compares a searched step with continuous PGLS. For uncertain expression means, shared or pathway-specific cutoffs, and sigmoid alternatives, see [nonlinear hierarchical PGLS](cookbook-pgls-nonlinear-uncertainty.md).

## References

- Felsenstein, J. (1985). [Phylogenies and the comparative method](https://doi.org/10.1086/284325). *The American Naturalist*, 125, 1–15. Origin of phylogenetic independent contrasts and the Brownian comparative framework.

- Grafen, A. (1989). [The phylogenetic regression](https://doi.org/10.1098/rstb.1989.0106). *Philosophical Transactions of the Royal Society B*, 326, 119–157. A foundational treatment of regression with phylogenetic dependence.

- Pagel, M. (1999). [Inferring the historical patterns of biological evolution](https://doi.org/10.1038/44766). *Nature*, 401, 877–884. Covariance transformations and likelihood-based comparative inference.

- Ives, A. R., Midford, P. E., & Garland, T., Jr. (2007). [Within-species variation and measurement error in phylogenetic comparative methods](https://doi.org/10.1080/10635150701313830). *Systematic Biology*, 56, 252–270. Why uncertainty in species means belongs in a comparative model.

- Ho, L. S. T., & Ané, C. (2014). [A linear-time algorithm for Gaussian and non-Gaussian trait evolution models](https://pubmed.ncbi.nlm.nih.gov/24500037/). *Systematic Biology*, 63, 397–408. Tree-based computation for comparative models.
