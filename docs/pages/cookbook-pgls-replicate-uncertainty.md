<div class="nb-md-page-hook" aria-hidden="true"></div>

# Hierarchical PGLS: uncertain population means

Hierarchical PGLS relates continuous traits across species when the predictor and response values are estimated from replicate specimens. A mean based on three plants is uncertain. Treating that mean as exact can alter the estimated association; replacing its sampling variance with a three-plant estimate also overlooks uncertainty in that variance.

`pgls_hierarchical()` combines a phylogenetic regression among latent population means with an observation model for each assay. Independent RNA, chemistry, and image specimens can inform the same population without being paired as individuals. The model integrates over uncertain predictor and response means and estimates biological variation from the replicates.

This example relates a flower TF's expression to two pigment abundances in 40 simulated species. It uses the same generator as the [multivariate PGLS Cookbook](cookbook-pgls-multivariate-pigments.md), but fits **specimen observations**, rather than known generating population values. The example is low dimensional: it does not infer gene modules or screen a transcriptome.

## Model and sampling assumptions

Let $Z_i$ be the population mean of TF expression and $Y_i$ the vector of mean log pigment abundances. The regression is

$$Y_i = \alpha + Z_i\beta + U_i.$$

The predictor means have a Gaussian phylogenetic distribution with unknown mean and variance. Its kernel is fixed to normalized Brownian motion by default. Regression residuals $U$ are independent of $Z$, with a shared response lambda and a full covariance between pigment responses. These two sources of population variation are distinct from variation among specimens.

Each RNA specimen measures $Z_i$ with noise; each LC-MS specimen measures both components of $Y_i$ with noise. RNA and LC-MS use independent observation errors. Pigments measured together in one bud may have correlated observation errors. Species-specific specimen SDs shrink toward an assay-wide scale: $s_{ij}=s_j\exp(h\eta_{ij})$, with $\eta_{ij}\sim N(0,1)$. The API defaults to a fixed $h=0.35$, allowing heterogeneity across populations; this width is not learned from three plants. **This example uses $h=0$**, giving a common biological covariance across species while estimating that covariance from all replicates. Correlations, when enabled, are shared across species.

One population per species identifies associations among these sampled populations; population and species effects cannot be separated. Specimen variation combines biological and measurement variation. The model currently assumes continuous Gaussian observations in the supplied units. Missing measurements can be marked `NaN`; censored pigment observations and raw RNA counts require different observation models.

## Input data (simulated)

`simulate_flower_pigments()` returns a tree, generating population states, independent RNA/chemistry/image specimen tables, gene annotations, and truth metadata. It generates TF → pathway → pigment → color relationships using multivariate Gaussian phylogenetic regressions, then adds specimen variation. We extract a measured TF and the two pigments. The image table remains available for a different response model.

The generator adds six branch shifts to TF expression. The fitted Gaussian predictor prior does **not** explicitly model those shifts, so this is a teaching example under predictor-prior misspecification, not a calibration dataset. The independent validation studies use separately generated data under explicitly stated models.


```python
import numpy as np
import pandas as pd
import toyplot
import toytree

from toytree.pcm.examples.flower_pigments import simulate_flower_pigments
```


```python
example = simulate_flower_pigments(seed=81031)
tree = example.tree
responses = ["log_anthocyanin", "log_carotenoid"]

# Each assay has its own specimen IDs. No cross-assay row pairing is used.
observations = {
    "RNA": example.rna.query("tissue == 'flower'").rename(
        columns={"plant": "sample", "tf_candidate": "tf_flower"},
    ),
    "LCMS": example.chemistry.rename(columns={"plant": "sample"}),
}
assay_spec = {
    "RNA": {"traits": ["tf_flower"], "pooling": 0.0},
    "LCMS": {"traits": responses, "covariance": "correlated", "pooling": 0.0},
}

# Fixed offsets/scales define the units in which we specify priors.
standardization = {
    "tf_flower": (5.0, 1.0),
    "log_anthocyanin": (1.5, 1.0),
    "log_carotenoid": (1.2, 1.0),
}
```

The assay tables require `species`, `sample`, and the declared trait columns. Each row is one multivariate specimen; sample IDs must be unique within an assay. Measurements share an individual error block only when they appear in the **same row of the same assay**. Reusing an ID in a different assay does not imply pairing.

The numerical values are synthetic log expression and log pigment abundance. The fixed offsets above remove arbitrary baselines without using the realized latent states. Public coefficient and population summaries are returned in the original input units.

In this simulation the specimen SDs are 0.2 for log TF expression and 0.12 for each log pigment, shared across species, with independent pigment errors. The example fits the corresponding common-variance model, while allowing pigment-error correlation to be estimated. Set `pooling=0.35` to assess the more flexible species-specific variance model.


```python
rna_means = observations["RNA"].groupby("species")["tf_flower"].mean()
pigment_means = observations["LCMS"].groupby("species")[responses].mean()
means = pigment_means.join(rna_means).loc[tree.get_tip_labels()]

# Show observed population averages before fitting; tiles omit sampling uncertainty.
plot_values = (means - means.mean()) / means.std()
plot_tree = tree.copy()
for trait in plot_values:
    plot_tree = plot_tree.set_node_data(trait, plot_values[trait].to_dict())

canvas, axes, mark = plot_tree.draw(width=560, height=700)
for idx, trait in enumerate(["tf_flower", *responses]):
    plot_tree.annotate.add_tip_tiles(
        axes, color=(trait, "BlueRed", -3, 3), offset=45 + idx * 30,
        depth=25, label=["TF expression", "Anthocyanin", "Carotenoid"][idx],
        label_style={"font-size": 11},
    )
plot_tree.annotate.add_color_scale(
    axes, -3, 3, colormap="BlueRed", side="height+", length=140,
    gap=20, ticks=[-3, 0, 3], label="Within-trait SD from mean",
);
canvas
```




<div class="toyplot" id="te8baf48104814ac6b3ebaa23975b1375" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="560.0px" height="700.0px" viewBox="0 0 560.0 700.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tda9febce5b4840f6b81d572a3ff0f433"><defs><linearGradient x1="0%" y1="0%" x2="100%" y2="0%" id="t6b9127724e67436c92bc5e77a3c5c3c5-gradient-0"><stop offset="0.0%" stop-color="rgb(2.0%,18.8%,38.0%)" stop-opacity="1.0"></stop><stop offset="0.39215686274509803%" stop-color="rgb(2.4%,19.7%,39.2%)" stop-opacity="1.0"></stop><stop offset="0.7843137254901961%" stop-color="rgb(2.8%,20.5%,40.3%)" stop-opacity="1.0"></stop><stop offset="1.1764705882352942%" stop-color="rgb(3.3%,21.3%,41.5%)" stop-opacity="1.0"></stop><stop offset="1.5686274509803921%" stop-color="rgb(3.7%,22.1%,42.7%)" stop-opacity="1.0"></stop><stop offset="1.9607843137254901%" stop-color="rgb(4.1%,23.0%,43.8%)" stop-opacity="1.0"></stop><stop offset="2.3529411764705883%" stop-color="rgb(4.5%,23.8%,45.0%)" stop-opacity="1.0"></stop><stop offset="2.7450980392156863%" stop-color="rgb(5.0%,24.6%,46.1%)" stop-opacity="1.0"></stop><stop offset="3.1372549019607843%" stop-color="rgb(5.4%,25.5%,47.3%)" stop-opacity="1.0"></stop><stop offset="3.5294117647058822%" stop-color="rgb(5.8%,26.3%,48.4%)" stop-opacity="1.0"></stop><stop offset="3.9215686274509802%" stop-color="rgb(6.3%,27.1%,49.6%)" stop-opacity="1.0"></stop><stop offset="4.313725490196078%" stop-color="rgb(6.7%,28.0%,50.7%)" stop-opacity="1.0"></stop><stop offset="4.705882352941177%" stop-color="rgb(7.1%,28.8%,51.9%)" stop-opacity="1.0"></stop><stop offset="5.098039215686274%" stop-color="rgb(7.6%,29.6%,53.0%)" stop-opacity="1.0"></stop><stop offset="5.490196078431373%" stop-color="rgb(8.0%,30.4%,54.2%)" stop-opacity="1.0"></stop><stop offset="5.88235294117647%" stop-color="rgb(8.4%,31.3%,55.3%)" stop-opacity="1.0"></stop><stop offset="6.2745098039215685%" stop-color="rgb(8.9%,32.1%,56.5%)" stop-opacity="1.0"></stop><stop offset="6.666666666666667%" stop-color="rgb(9.3%,32.9%,57.6%)" stop-opacity="1.0"></stop><stop offset="7.0588235294117645%" stop-color="rgb(9.7%,33.8%,58.8%)" stop-opacity="1.0"></stop><stop offset="7.450980392156863%" stop-color="rgb(10.1%,34.6%,60.0%)" stop-opacity="1.0"></stop><stop offset="7.8431372549019605%" stop-color="rgb(10.6%,35.4%,61.1%)" stop-opacity="1.0"></stop><stop offset="8.235294117647058%" stop-color="rgb(11.0%,36.3%,62.3%)" stop-opacity="1.0"></stop><stop offset="8.627450980392156%" stop-color="rgb(11.4%,37.1%,63.4%)" stop-opacity="1.0"></stop><stop offset="9.019607843137255%" stop-color="rgb(11.9%,37.9%,64.6%)" stop-opacity="1.0"></stop><stop offset="9.411764705882353%" stop-color="rgb(12.3%,38.8%,65.7%)" stop-opacity="1.0"></stop><stop offset="9.803921568627452%" stop-color="rgb(12.7%,39.6%,66.9%)" stop-opacity="1.0"></stop><stop offset="10.196078431372548%" stop-color="rgb(13.2%,40.3%,67.6%)" stop-opacity="1.0"></stop><stop offset="10.588235294117647%" stop-color="rgb(13.7%,41.0%,68.0%)" stop-opacity="1.0"></stop><stop offset="10.980392156862745%" stop-color="rgb(14.2%,41.7%,68.3%)" stop-opacity="1.0"></stop><stop offset="11.372549019607844%" stop-color="rgb(14.8%,42.4%,68.7%)" stop-opacity="1.0"></stop><stop offset="11.76470588235294%" stop-color="rgb(15.3%,43.1%,69.0%)" stop-opacity="1.0"></stop><stop offset="12.156862745098039%" stop-color="rgb(15.8%,43.8%,69.4%)" stop-opacity="1.0"></stop><stop offset="12.549019607843137%" stop-color="rgb(16.3%,44.5%,69.8%)" stop-opacity="1.0"></stop><stop offset="12.941176470588236%" stop-color="rgb(16.9%,45.2%,70.1%)" stop-opacity="1.0"></stop><stop offset="13.333333333333334%" stop-color="rgb(17.4%,45.9%,70.5%)" stop-opacity="1.0"></stop><stop offset="13.72549019607843%" stop-color="rgb(17.9%,46.6%,70.8%)" stop-opacity="1.0"></stop><stop offset="14.117647058823529%" stop-color="rgb(18.4%,47.3%,71.2%)" stop-opacity="1.0"></stop><stop offset="14.509803921568627%" stop-color="rgb(19.0%,48.0%,71.5%)" stop-opacity="1.0"></stop><stop offset="14.901960784313726%" stop-color="rgb(19.5%,48.7%,71.9%)" stop-opacity="1.0"></stop><stop offset="15.294117647058822%" stop-color="rgb(20.0%,49.3%,72.2%)" stop-opacity="1.0"></stop><stop offset="15.686274509803921%" stop-color="rgb(20.5%,50.0%,72.6%)" stop-opacity="1.0"></stop><stop offset="16.07843137254902%" stop-color="rgb(21.0%,50.7%,72.9%)" stop-opacity="1.0"></stop><stop offset="16.470588235294116%" stop-color="rgb(21.6%,51.4%,73.3%)" stop-opacity="1.0"></stop><stop offset="16.862745098039216%" stop-color="rgb(22.1%,52.1%,73.6%)" stop-opacity="1.0"></stop><stop offset="17.254901960784313%" stop-color="rgb(22.6%,52.8%,74.0%)" stop-opacity="1.0"></stop><stop offset="17.647058823529413%" stop-color="rgb(23.1%,53.5%,74.3%)" stop-opacity="1.0"></stop><stop offset="18.03921568627451%" stop-color="rgb(23.7%,54.2%,74.7%)" stop-opacity="1.0"></stop><stop offset="18.431372549019606%" stop-color="rgb(24.2%,54.9%,75.1%)" stop-opacity="1.0"></stop><stop offset="18.823529411764707%" stop-color="rgb(24.7%,55.6%,75.4%)" stop-opacity="1.0"></stop><stop offset="19.215686274509803%" stop-color="rgb(25.2%,56.3%,75.8%)" stop-opacity="1.0"></stop><stop offset="19.607843137254903%" stop-color="rgb(25.8%,57.0%,76.1%)" stop-opacity="1.0"></stop><stop offset="20.0%" stop-color="rgb(26.3%,57.6%,76.5%)" stop-opacity="1.0"></stop><stop offset="20.392156862745097%" stop-color="rgb(27.5%,58.4%,76.9%)" stop-opacity="1.0"></stop><stop offset="20.784313725490197%" stop-color="rgb(28.7%,59.2%,77.3%)" stop-opacity="1.0"></stop><stop offset="21.176470588235293%" stop-color="rgb(29.9%,60.0%,77.7%)" stop-opacity="1.0"></stop><stop offset="21.56862745098039%" stop-color="rgb(31.1%,60.7%,78.1%)" stop-opacity="1.0"></stop><stop offset="21.96078431372549%" stop-color="rgb(32.3%,61.5%,78.5%)" stop-opacity="1.0"></stop><stop offset="22.352941176470587%" stop-color="rgb(33.6%,62.3%,79.0%)" stop-opacity="1.0"></stop><stop offset="22.745098039215687%" stop-color="rgb(34.8%,63.0%,79.4%)" stop-opacity="1.0"></stop><stop offset="23.137254901960784%" stop-color="rgb(36.0%,63.8%,79.8%)" stop-opacity="1.0"></stop><stop offset="23.52941176470588%" stop-color="rgb(37.2%,64.6%,80.2%)" stop-opacity="1.0"></stop><stop offset="23.92156862745098%" stop-color="rgb(38.4%,65.3%,80.6%)" stop-opacity="1.0"></stop><stop offset="24.313725490196077%" stop-color="rgb(39.6%,66.1%,81.0%)" stop-opacity="1.0"></stop><stop offset="24.705882352941178%" stop-color="rgb(40.9%,66.9%,81.5%)" stop-opacity="1.0"></stop><stop offset="25.098039215686274%" stop-color="rgb(42.1%,67.6%,81.9%)" stop-opacity="1.0"></stop><stop offset="25.49019607843137%" stop-color="rgb(43.3%,68.4%,82.3%)" stop-opacity="1.0"></stop><stop offset="25.88235294117647%" stop-color="rgb(44.5%,69.2%,82.7%)" stop-opacity="1.0"></stop><stop offset="26.274509803921568%" stop-color="rgb(45.7%,70.0%,83.1%)" stop-opacity="1.0"></stop><stop offset="26.666666666666668%" stop-color="rgb(46.9%,70.7%,83.5%)" stop-opacity="1.0"></stop><stop offset="27.058823529411764%" stop-color="rgb(48.1%,71.5%,83.9%)" stop-opacity="1.0"></stop><stop offset="27.45098039215686%" stop-color="rgb(49.4%,72.3%,84.4%)" stop-opacity="1.0"></stop><stop offset="27.84313725490196%" stop-color="rgb(50.6%,73.0%,84.8%)" stop-opacity="1.0"></stop><stop offset="28.235294117647058%" stop-color="rgb(51.8%,73.8%,85.2%)" stop-opacity="1.0"></stop><stop offset="28.627450980392158%" stop-color="rgb(53.0%,74.6%,85.6%)" stop-opacity="1.0"></stop><stop offset="29.019607843137255%" stop-color="rgb(54.2%,75.3%,86.0%)" stop-opacity="1.0"></stop><stop offset="29.41176470588235%" stop-color="rgb(55.4%,76.1%,86.4%)" stop-opacity="1.0"></stop><stop offset="29.80392156862745%" stop-color="rgb(56.6%,76.9%,86.9%)" stop-opacity="1.0"></stop><stop offset="30.19607843137255%" stop-color="rgb(57.7%,77.5%,87.2%)" stop-opacity="1.0"></stop><stop offset="30.588235294117645%" stop-color="rgb(58.7%,78.0%,87.5%)" stop-opacity="1.0"></stop><stop offset="30.980392156862745%" stop-color="rgb(59.7%,78.5%,87.8%)" stop-opacity="1.0"></stop><stop offset="31.372549019607842%" stop-color="rgb(60.6%,79.0%,88.0%)" stop-opacity="1.0"></stop><stop offset="31.764705882352942%" stop-color="rgb(61.6%,79.5%,88.3%)" stop-opacity="1.0"></stop><stop offset="32.15686274509804%" stop-color="rgb(62.6%,80.0%,88.6%)" stop-opacity="1.0"></stop><stop offset="32.549019607843135%" stop-color="rgb(63.6%,80.5%,88.9%)" stop-opacity="1.0"></stop><stop offset="32.94117647058823%" stop-color="rgb(64.5%,80.9%,89.1%)" stop-opacity="1.0"></stop><stop offset="33.333333333333336%" stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0"></stop><stop offset="33.72549019607843%" stop-color="rgb(66.5%,81.9%,89.7%)" stop-opacity="1.0"></stop><stop offset="34.11764705882353%" stop-color="rgb(67.4%,82.4%,90.0%)" stop-opacity="1.0"></stop><stop offset="34.509803921568626%" stop-color="rgb(68.4%,82.9%,90.2%)" stop-opacity="1.0"></stop><stop offset="34.90196078431372%" stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0"></stop><stop offset="35.294117647058826%" stop-color="rgb(70.3%,83.9%,90.8%)" stop-opacity="1.0"></stop><stop offset="35.68627450980392%" stop-color="rgb(71.3%,84.4%,91.1%)" stop-opacity="1.0"></stop><stop offset="36.07843137254902%" stop-color="rgb(72.3%,84.9%,91.3%)" stop-opacity="1.0"></stop><stop offset="36.470588235294116%" stop-color="rgb(73.2%,85.4%,91.6%)" stop-opacity="1.0"></stop><stop offset="36.86274509803921%" stop-color="rgb(74.2%,85.9%,91.9%)" stop-opacity="1.0"></stop><stop offset="37.254901960784316%" stop-color="rgb(75.2%,86.4%,92.2%)" stop-opacity="1.0"></stop><stop offset="37.64705882352941%" stop-color="rgb(76.1%,86.9%,92.5%)" stop-opacity="1.0"></stop><stop offset="38.03921568627451%" stop-color="rgb(77.1%,87.3%,92.7%)" stop-opacity="1.0"></stop><stop offset="38.431372549019606%" stop-color="rgb(78.1%,87.8%,93.0%)" stop-opacity="1.0"></stop><stop offset="38.8235294117647%" stop-color="rgb(79.1%,88.3%,93.3%)" stop-opacity="1.0"></stop><stop offset="39.21568627450981%" stop-color="rgb(80.0%,88.8%,93.6%)" stop-opacity="1.0"></stop><stop offset="39.6078431372549%" stop-color="rgb(81.0%,89.3%,93.8%)" stop-opacity="1.0"></stop><stop offset="40.0%" stop-color="rgb(82.0%,89.8%,94.1%)" stop-opacity="1.0"></stop><stop offset="40.3921568627451%" stop-color="rgb(82.5%,90.1%,94.2%)" stop-opacity="1.0"></stop><stop offset="40.78431372549019%" stop-color="rgb(83.1%,90.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="41.1764705882353%" stop-color="rgb(83.7%,90.6%,94.4%)" stop-opacity="1.0"></stop><stop offset="41.568627450980394%" stop-color="rgb(84.3%,90.9%,94.5%)" stop-opacity="1.0"></stop><stop offset="41.96078431372549%" stop-color="rgb(84.9%,91.2%,94.7%)" stop-opacity="1.0"></stop><stop offset="42.35294117647059%" stop-color="rgb(85.5%,91.5%,94.8%)" stop-opacity="1.0"></stop><stop offset="42.745098039215684%" stop-color="rgb(86.1%,91.7%,94.9%)" stop-opacity="1.0"></stop><stop offset="43.13725490196078%" stop-color="rgb(86.6%,92.0%,95.0%)" stop-opacity="1.0"></stop><stop offset="43.529411764705884%" stop-color="rgb(87.2%,92.3%,95.1%)" stop-opacity="1.0"></stop><stop offset="43.92156862745098%" stop-color="rgb(87.8%,92.6%,95.2%)" stop-opacity="1.0"></stop><stop offset="44.31372549019608%" stop-color="rgb(88.4%,92.8%,95.3%)" stop-opacity="1.0"></stop><stop offset="44.705882352941174%" stop-color="rgb(89.0%,93.1%,95.4%)" stop-opacity="1.0"></stop><stop offset="45.09803921568627%" stop-color="rgb(89.6%,93.4%,95.5%)" stop-opacity="1.0"></stop><stop offset="45.490196078431374%" stop-color="rgb(90.1%,93.7%,95.6%)" stop-opacity="1.0"></stop><stop offset="45.88235294117647%" stop-color="rgb(90.7%,94.0%,95.7%)" stop-opacity="1.0"></stop><stop offset="46.27450980392157%" stop-color="rgb(91.3%,94.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="46.666666666666664%" stop-color="rgb(91.9%,94.5%,95.9%)" stop-opacity="1.0"></stop><stop offset="47.05882352941176%" stop-color="rgb(92.5%,94.8%,96.1%)" stop-opacity="1.0"></stop><stop offset="47.450980392156865%" stop-color="rgb(93.1%,95.1%,96.2%)" stop-opacity="1.0"></stop><stop offset="47.84313725490196%" stop-color="rgb(93.6%,95.3%,96.3%)" stop-opacity="1.0"></stop><stop offset="48.23529411764706%" stop-color="rgb(94.2%,95.6%,96.4%)" stop-opacity="1.0"></stop><stop offset="48.627450980392155%" stop-color="rgb(94.8%,95.9%,96.5%)" stop-opacity="1.0"></stop><stop offset="49.01960784313725%" stop-color="rgb(95.4%,96.2%,96.6%)" stop-opacity="1.0"></stop><stop offset="49.411764705882355%" stop-color="rgb(96.0%,96.4%,96.7%)" stop-opacity="1.0"></stop><stop offset="49.80392156862745%" stop-color="rgb(96.6%,96.7%,96.8%)" stop-opacity="1.0"></stop><stop offset="50.19607843137255%" stop-color="rgb(96.9%,96.6%,96.5%)" stop-opacity="1.0"></stop><stop offset="50.588235294117645%" stop-color="rgb(97.0%,96.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="50.98039215686274%" stop-color="rgb(97.1%,95.8%,95.0%)" stop-opacity="1.0"></stop><stop offset="51.372549019607845%" stop-color="rgb(97.2%,95.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="51.76470588235294%" stop-color="rgb(97.3%,94.9%,93.5%)" stop-opacity="1.0"></stop><stop offset="52.15686274509804%" stop-color="rgb(97.4%,94.5%,92.8%)" stop-opacity="1.0"></stop><stop offset="52.549019607843135%" stop-color="rgb(97.5%,94.1%,92.1%)" stop-opacity="1.0"></stop><stop offset="52.94117647058823%" stop-color="rgb(97.6%,93.6%,91.3%)" stop-opacity="1.0"></stop><stop offset="53.333333333333336%" stop-color="rgb(97.6%,93.2%,90.6%)" stop-opacity="1.0"></stop><stop offset="53.72549019607843%" stop-color="rgb(97.7%,92.8%,89.9%)" stop-opacity="1.0"></stop><stop offset="54.11764705882353%" stop-color="rgb(97.8%,92.3%,89.1%)" stop-opacity="1.0"></stop><stop offset="54.509803921568626%" stop-color="rgb(97.9%,91.9%,88.4%)" stop-opacity="1.0"></stop><stop offset="54.90196078431372%" stop-color="rgb(98.0%,91.5%,87.6%)" stop-opacity="1.0"></stop><stop offset="55.294117647058826%" stop-color="rgb(98.1%,91.0%,86.9%)" stop-opacity="1.0"></stop><stop offset="55.68627450980392%" stop-color="rgb(98.2%,90.6%,86.2%)" stop-opacity="1.0"></stop><stop offset="56.07843137254902%" stop-color="rgb(98.3%,90.2%,85.4%)" stop-opacity="1.0"></stop><stop offset="56.470588235294116%" stop-color="rgb(98.4%,89.8%,84.7%)" stop-opacity="1.0"></stop><stop offset="56.86274509803921%" stop-color="rgb(98.5%,89.3%,83.9%)" stop-opacity="1.0"></stop><stop offset="57.254901960784316%" stop-color="rgb(98.6%,88.9%,83.2%)" stop-opacity="1.0"></stop><stop offset="57.64705882352941%" stop-color="rgb(98.7%,88.5%,82.5%)" stop-opacity="1.0"></stop><stop offset="58.03921568627451%" stop-color="rgb(98.8%,88.0%,81.7%)" stop-opacity="1.0"></stop><stop offset="58.431372549019606%" stop-color="rgb(98.8%,87.6%,81.0%)" stop-opacity="1.0"></stop><stop offset="58.8235294117647%" stop-color="rgb(98.9%,87.2%,80.3%)" stop-opacity="1.0"></stop><stop offset="59.2156862745098%" stop-color="rgb(99.0%,86.7%,79.5%)" stop-opacity="1.0"></stop><stop offset="59.6078431372549%" stop-color="rgb(99.1%,86.3%,78.8%)" stop-opacity="1.0"></stop><stop offset="60.0%" stop-color="rgb(99.2%,85.9%,78.0%)" stop-opacity="1.0"></stop><stop offset="60.3921568627451%" stop-color="rgb(99.1%,85.1%,77.0%)" stop-opacity="1.0"></stop><stop offset="60.78431372549019%" stop-color="rgb(98.9%,84.2%,75.9%)" stop-opacity="1.0"></stop><stop offset="61.17647058823529%" stop-color="rgb(98.8%,83.4%,74.9%)" stop-opacity="1.0"></stop><stop offset="61.568627450980394%" stop-color="rgb(98.7%,82.6%,73.8%)" stop-opacity="1.0"></stop><stop offset="61.96078431372549%" stop-color="rgb(98.5%,81.7%,72.7%)" stop-opacity="1.0"></stop><stop offset="62.35294117647059%" stop-color="rgb(98.4%,80.9%,71.7%)" stop-opacity="1.0"></stop><stop offset="62.745098039215684%" stop-color="rgb(98.2%,80.1%,70.6%)" stop-opacity="1.0"></stop><stop offset="63.13725490196078%" stop-color="rgb(98.1%,79.2%,69.6%)" stop-opacity="1.0"></stop><stop offset="63.529411764705884%" stop-color="rgb(98.0%,78.4%,68.5%)" stop-opacity="1.0"></stop><stop offset="63.92156862745098%" stop-color="rgb(97.8%,77.6%,67.4%)" stop-opacity="1.0"></stop><stop offset="64.31372549019608%" stop-color="rgb(97.7%,76.7%,66.4%)" stop-opacity="1.0"></stop><stop offset="64.70588235294117%" stop-color="rgb(97.6%,75.9%,65.3%)" stop-opacity="1.0"></stop><stop offset="65.09803921568627%" stop-color="rgb(97.4%,75.1%,64.2%)" stop-opacity="1.0"></stop><stop offset="65.49019607843137%" stop-color="rgb(97.3%,74.3%,63.2%)" stop-opacity="1.0"></stop><stop offset="65.88235294117646%" stop-color="rgb(97.1%,73.4%,62.1%)" stop-opacity="1.0"></stop><stop offset="66.27450980392157%" stop-color="rgb(97.0%,72.6%,61.1%)" stop-opacity="1.0"></stop><stop offset="66.66666666666667%" stop-color="rgb(96.9%,71.8%,60.0%)" stop-opacity="1.0"></stop><stop offset="67.05882352941177%" stop-color="rgb(96.7%,70.9%,58.9%)" stop-opacity="1.0"></stop><stop offset="67.45098039215686%" stop-color="rgb(96.6%,70.1%,57.9%)" stop-opacity="1.0"></stop><stop offset="67.84313725490196%" stop-color="rgb(96.4%,69.3%,56.8%)" stop-opacity="1.0"></stop><stop offset="68.23529411764706%" stop-color="rgb(96.3%,68.4%,55.8%)" stop-opacity="1.0"></stop><stop offset="68.62745098039215%" stop-color="rgb(96.2%,67.6%,54.7%)" stop-opacity="1.0"></stop><stop offset="69.01960784313725%" stop-color="rgb(96.0%,66.8%,53.6%)" stop-opacity="1.0"></stop><stop offset="69.41176470588235%" stop-color="rgb(95.9%,66.0%,52.6%)" stop-opacity="1.0"></stop><stop offset="69.80392156862744%" stop-color="rgb(95.8%,65.1%,51.5%)" stop-opacity="1.0"></stop><stop offset="70.19607843137254%" stop-color="rgb(95.5%,64.2%,50.6%)" stop-opacity="1.0"></stop><stop offset="70.58823529411765%" stop-color="rgb(95.0%,63.1%,49.8%)" stop-opacity="1.0"></stop><stop offset="70.98039215686275%" stop-color="rgb(94.5%,62.1%,48.9%)" stop-opacity="1.0"></stop><stop offset="71.37254901960785%" stop-color="rgb(94.1%,61.0%,48.1%)" stop-opacity="1.0"></stop><stop offset="71.76470588235294%" stop-color="rgb(93.6%,59.9%,47.3%)" stop-opacity="1.0"></stop><stop offset="72.15686274509804%" stop-color="rgb(93.1%,58.9%,46.5%)" stop-opacity="1.0"></stop><stop offset="72.54901960784314%" stop-color="rgb(92.7%,57.8%,45.7%)" stop-opacity="1.0"></stop><stop offset="72.94117647058823%" stop-color="rgb(92.2%,56.7%,44.9%)" stop-opacity="1.0"></stop><stop offset="73.33333333333333%" stop-color="rgb(91.8%,55.7%,44.1%)" stop-opacity="1.0"></stop><stop offset="73.72549019607843%" stop-color="rgb(91.3%,54.6%,43.2%)" stop-opacity="1.0"></stop><stop offset="74.11764705882352%" stop-color="rgb(90.8%,53.6%,42.4%)" stop-opacity="1.0"></stop><stop offset="74.50980392156863%" stop-color="rgb(90.4%,52.5%,41.6%)" stop-opacity="1.0"></stop><stop offset="74.90196078431373%" stop-color="rgb(89.9%,51.4%,40.8%)" stop-opacity="1.0"></stop><stop offset="75.29411764705883%" stop-color="rgb(89.5%,50.4%,40.0%)" stop-opacity="1.0"></stop><stop offset="75.68627450980392%" stop-color="rgb(89.0%,49.3%,39.2%)" stop-opacity="1.0"></stop><stop offset="76.07843137254902%" stop-color="rgb(88.5%,48.3%,38.3%)" stop-opacity="1.0"></stop><stop offset="76.47058823529412%" stop-color="rgb(88.1%,47.2%,37.5%)" stop-opacity="1.0"></stop><stop offset="76.86274509803921%" stop-color="rgb(87.6%,46.1%,36.7%)" stop-opacity="1.0"></stop><stop offset="77.25490196078431%" stop-color="rgb(87.2%,45.1%,35.9%)" stop-opacity="1.0"></stop><stop offset="77.6470588235294%" stop-color="rgb(86.7%,44.0%,35.1%)" stop-opacity="1.0"></stop><stop offset="78.0392156862745%" stop-color="rgb(86.2%,43.0%,34.3%)" stop-opacity="1.0"></stop><stop offset="78.43137254901961%" stop-color="rgb(85.8%,41.9%,33.5%)" stop-opacity="1.0"></stop><stop offset="78.82352941176471%" stop-color="rgb(85.3%,40.8%,32.6%)" stop-opacity="1.0"></stop><stop offset="79.2156862745098%" stop-color="rgb(84.8%,39.8%,31.8%)" stop-opacity="1.0"></stop><stop offset="79.6078431372549%" stop-color="rgb(84.4%,38.7%,31.0%)" stop-opacity="1.0"></stop><stop offset="80.0%" stop-color="rgb(83.9%,37.6%,30.2%)" stop-opacity="1.0"></stop><stop offset="80.3921568627451%" stop-color="rgb(83.4%,36.5%,29.7%)" stop-opacity="1.0"></stop><stop offset="80.7843137254902%" stop-color="rgb(82.8%,35.4%,29.2%)" stop-opacity="1.0"></stop><stop offset="81.17647058823529%" stop-color="rgb(82.3%,34.3%,28.6%)" stop-opacity="1.0"></stop><stop offset="81.56862745098039%" stop-color="rgb(81.7%,33.2%,28.1%)" stop-opacity="1.0"></stop><stop offset="81.96078431372548%" stop-color="rgb(81.2%,32.1%,27.6%)" stop-opacity="1.0"></stop><stop offset="82.3529411764706%" stop-color="rgb(80.6%,31.0%,27.1%)" stop-opacity="1.0"></stop><stop offset="82.74509803921569%" stop-color="rgb(80.0%,29.9%,26.5%)" stop-opacity="1.0"></stop><stop offset="83.13725490196079%" stop-color="rgb(79.5%,28.8%,26.0%)" stop-opacity="1.0"></stop><stop offset="83.52941176470588%" stop-color="rgb(78.9%,27.7%,25.5%)" stop-opacity="1.0"></stop><stop offset="83.92156862745098%" stop-color="rgb(78.4%,26.6%,25.0%)" stop-opacity="1.0"></stop><stop offset="84.31372549019608%" stop-color="rgb(77.8%,25.5%,24.4%)" stop-opacity="1.0"></stop><stop offset="84.70588235294117%" stop-color="rgb(77.3%,24.4%,23.9%)" stop-opacity="1.0"></stop><stop offset="85.09803921568627%" stop-color="rgb(76.7%,23.3%,23.4%)" stop-opacity="1.0"></stop><stop offset="85.49019607843137%" stop-color="rgb(76.2%,22.1%,22.9%)" stop-opacity="1.0"></stop><stop offset="85.88235294117646%" stop-color="rgb(75.6%,21.0%,22.4%)" stop-opacity="1.0"></stop><stop offset="86.27450980392156%" stop-color="rgb(75.1%,19.9%,21.8%)" stop-opacity="1.0"></stop><stop offset="86.66666666666667%" stop-color="rgb(74.5%,18.8%,21.3%)" stop-opacity="1.0"></stop><stop offset="87.05882352941177%" stop-color="rgb(74.0%,17.7%,20.8%)" stop-opacity="1.0"></stop><stop offset="87.45098039215686%" stop-color="rgb(73.4%,16.6%,20.3%)" stop-opacity="1.0"></stop><stop offset="87.84313725490196%" stop-color="rgb(72.8%,15.5%,19.7%)" stop-opacity="1.0"></stop><stop offset="88.23529411764706%" stop-color="rgb(72.3%,14.4%,19.2%)" stop-opacity="1.0"></stop><stop offset="88.62745098039215%" stop-color="rgb(71.7%,13.3%,18.7%)" stop-opacity="1.0"></stop><stop offset="89.01960784313725%" stop-color="rgb(71.2%,12.2%,18.2%)" stop-opacity="1.0"></stop><stop offset="89.41176470588235%" stop-color="rgb(70.6%,11.1%,17.6%)" stop-opacity="1.0"></stop><stop offset="89.80392156862744%" stop-color="rgb(70.1%,10.0%,17.1%)" stop-opacity="1.0"></stop><stop offset="90.19607843137254%" stop-color="rgb(69.2%,9.2%,16.8%)" stop-opacity="1.0"></stop><stop offset="90.58823529411765%" stop-color="rgb(68.1%,8.9%,16.6%)" stop-opacity="1.0"></stop><stop offset="90.98039215686275%" stop-color="rgb(66.9%,8.5%,16.4%)" stop-opacity="1.0"></stop><stop offset="91.37254901960785%" stop-color="rgb(65.8%,8.1%,16.2%)" stop-opacity="1.0"></stop><stop offset="91.76470588235294%" stop-color="rgb(64.6%,7.8%,16.0%)" stop-opacity="1.0"></stop><stop offset="92.15686274509804%" stop-color="rgb(63.5%,7.4%,15.8%)" stop-opacity="1.0"></stop><stop offset="92.54901960784314%" stop-color="rgb(62.3%,7.0%,15.7%)" stop-opacity="1.0"></stop><stop offset="92.94117647058823%" stop-color="rgb(61.2%,6.6%,15.5%)" stop-opacity="1.0"></stop><stop offset="93.33333333333333%" stop-color="rgb(60.0%,6.3%,15.3%)" stop-opacity="1.0"></stop><stop offset="93.72549019607843%" stop-color="rgb(58.8%,5.9%,15.1%)" stop-opacity="1.0"></stop><stop offset="94.11764705882352%" stop-color="rgb(57.7%,5.5%,14.9%)" stop-opacity="1.0"></stop><stop offset="94.50980392156863%" stop-color="rgb(56.5%,5.2%,14.7%)" stop-opacity="1.0"></stop><stop offset="94.90196078431373%" stop-color="rgb(55.4%,4.8%,14.6%)" stop-opacity="1.0"></stop><stop offset="95.29411764705883%" stop-color="rgb(54.2%,4.4%,14.4%)" stop-opacity="1.0"></stop><stop offset="95.68627450980392%" stop-color="rgb(53.1%,4.1%,14.2%)" stop-opacity="1.0"></stop><stop offset="96.07843137254902%" stop-color="rgb(51.9%,3.7%,14.0%)" stop-opacity="1.0"></stop><stop offset="96.47058823529412%" stop-color="rgb(50.8%,3.3%,13.8%)" stop-opacity="1.0"></stop><stop offset="96.86274509803921%" stop-color="rgb(49.6%,3.0%,13.6%)" stop-opacity="1.0"></stop><stop offset="97.25490196078431%" stop-color="rgb(48.5%,2.6%,13.4%)" stop-opacity="1.0"></stop><stop offset="97.6470588235294%" stop-color="rgb(47.3%,2.2%,13.3%)" stop-opacity="1.0"></stop><stop offset="98.0392156862745%" stop-color="rgb(46.2%,1.8%,13.1%)" stop-opacity="1.0"></stop><stop offset="98.43137254901961%" stop-color="rgb(45.0%,1.5%,12.9%)" stop-opacity="1.0"></stop><stop offset="98.82352941176471%" stop-color="rgb(43.9%,1.1%,12.7%)" stop-opacity="1.0"></stop><stop offset="99.2156862745098%" stop-color="rgb(42.7%,0.7%,12.5%)" stop-opacity="1.0"></stop><stop offset="99.6078431372549%" stop-color="rgb(41.5%,0.4%,12.3%)" stop-opacity="1.0"></stop><stop offset="100.0%" stop-color="rgb(40.4%,0.0%,12.2%)" stop-opacity="1.0"></stop></linearGradient></defs><g class="toyplot-coordinates-Cartesian" id="t2a1f7dccd083432583bbe15363cfe725"><clipPath id="tfa68262e0433456095128634a850dd28"><rect x="35.0" y="35.0" width="490.0" height="630.0"></rect></clipPath><g clip-path="url(#tfa68262e0433456095128634a850dd28)"><g class="toytree-Annotation-TipTiles" id="t3f999aac4349465794cd20e794e25801" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 425.17425 637.02992 L 450.17425 637.02992 L 450.17425 648.57965 L 425.17425 648.57965 Z" style="fill:rgb(99.1%,86.6%,79.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 425.17425 625.48019 L 450.17425 625.48019 L 450.17425 637.02992 L 425.17425 637.02992 Z" style="fill:rgb(98.6%,88.6%,82.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 425.17425 613.93046 L 450.17425 613.93046 L 450.17425 625.48019 L 425.17425 625.48019 Z" style="fill:rgb(95.1%,63.4%,50.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 425.17425 602.38073 L 450.17425 602.38073 L 450.17425 613.93046 L 425.17425 613.93046 Z" style="fill:rgb(91.6%,55.3%,43.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 425.17425 590.831 L 450.17425 590.831 L 450.17425 602.38073 L 425.17425 602.38073 Z" style="fill:rgb(75.8%,86.7%,92.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 425.17425 579.28127 L 450.17425 579.28127 L 450.17425 590.831 L 425.17425 590.831 Z" style="fill:rgb(52.3%,74.1%,85.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 425.17425 567.73154 L 450.17425 567.73154 L 450.17425 579.28127 L 425.17425 579.28127 Z" style="fill:rgb(20.7%,50.3%,72.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 425.17425 556.18181 L 450.17425 556.18181 L 450.17425 567.73154 L 425.17425 567.73154 Z" style="fill:rgb(97.1%,95.8%,95.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 425.17425 544.63209 L 450.17425 544.63209 L 450.17425 556.18181 L 425.17425 556.18181 Z" style="fill:rgb(66.9%,8.5%,16.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 425.17425 533.08236 L 450.17425 533.08236 L 450.17425 544.63209 L 425.17425 544.63209 Z" style="fill:rgb(69.7%,9.4%,16.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 425.17425 521.53263 L 450.17425 521.53263 L 450.17425 533.08236 L 425.17425 533.08236 Z" style="fill:rgb(97.9%,78.3%,68.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 425.17425 509.9829 L 450.17425 509.9829 L 450.17425 521.53263 L 425.17425 521.53263 Z" style="fill:rgb(89.7%,93.5%,95.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 425.17425 498.43317 L 450.17425 498.43317 L 450.17425 509.9829 L 425.17425 509.9829 Z" style="fill:rgb(55.0%,75.8%,86.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 425.17425 486.88344 L 450.17425 486.88344 L 450.17425 498.43317 L 425.17425 498.43317 Z" style="fill:rgb(57.3%,77.3%,87.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 425.17425 475.33371 L 450.17425 475.33371 L 450.17425 486.88344 L 425.17425 486.88344 Z" style="fill:rgb(99.0%,86.8%,79.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 425.17425 463.78398 L 450.17425 463.78398 L 450.17425 475.33371 L 425.17425 475.33371 Z" style="fill:rgb(68.8%,83.1%,90.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 425.17425 452.23425 L 450.17425 452.23425 L 450.17425 463.78398 L 425.17425 463.78398 Z" style="fill:rgb(92.5%,57.3%,45.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 425.17425 440.68452 L 450.17425 440.68452 L 450.17425 452.23425 L 425.17425 452.23425 Z" style="fill:rgb(89.2%,49.8%,39.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 425.17425 429.13479 L 450.17425 429.13479 L 450.17425 440.68452 L 425.17425 440.68452 Z" style="fill:rgb(98.1%,79.4%,69.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 425.17425 417.58506 L 450.17425 417.58506 L 450.17425 429.13479 L 425.17425 429.13479 Z" style="fill:rgb(41.7%,67.4%,81.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 425.17425 406.03533 L 450.17425 406.03533 L 450.17425 417.58506 L 425.17425 417.58506 Z" style="fill:rgb(65.5%,81.5%,89.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 425.17425 394.4856 L 450.17425 394.4856 L 450.17425 406.03533 L 425.17425 406.03533 Z" style="fill:rgb(99.1%,85.3%,77.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 425.17425 382.93588 L 450.17425 382.93588 L 450.17425 394.4856 L 425.17425 394.4856 Z" style="fill:rgb(88.9%,93.1%,95.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 425.17425 371.38615 L 450.17425 371.38615 L 450.17425 382.93588 L 425.17425 382.93588 Z" style="fill:rgb(84.4%,90.9%,94.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 425.17425 359.83642 L 450.17425 359.83642 L 450.17425 371.38615 L 425.17425 371.38615 Z" style="fill:rgb(86.5%,92.0%,95.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 425.17425 348.28669 L 450.17425 348.28669 L 450.17425 359.83642 L 425.17425 359.83642 Z" style="fill:rgb(86.6%,92.0%,95.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 425.17425 336.73696 L 450.17425 336.73696 L 450.17425 348.28669 L 425.17425 348.28669 Z" style="fill:rgb(90.4%,93.8%,95.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 425.17425 325.18723 L 450.17425 325.18723 L 450.17425 336.73696 L 425.17425 336.73696 Z" style="fill:rgb(98.6%,88.6%,82.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 425.17425 313.6375 L 450.17425 313.6375 L 450.17425 325.18723 L 425.17425 325.18723 Z" style="fill:rgb(98.4%,89.9%,84.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 425.17425 302.08777 L 450.17425 302.08777 L 450.17425 313.6375 L 425.17425 313.6375 Z" style="fill:rgb(70.8%,84.1%,90.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 425.17425 290.53804 L 450.17425 290.53804 L 450.17425 302.08777 L 425.17425 302.08777 Z" style="fill:rgb(82.1%,89.9%,94.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 425.17425 278.98831 L 450.17425 278.98831 L 450.17425 290.53804 L 425.17425 290.53804 Z" style="fill:rgb(81.8%,89.7%,94.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-32" d="M 425.17425 267.43858 L 450.17425 267.43858 L 450.17425 278.98831 L 425.17425 278.98831 Z" style="fill:rgb(91.4%,94.3%,95.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-33" d="M 425.17425 255.88885 L 450.17425 255.88885 L 450.17425 267.43858 L 425.17425 267.43858 Z" style="fill:rgb(97.7%,93.0%,90.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-34" d="M 425.17425 244.33912 L 450.17425 244.33912 L 450.17425 255.88885 L 425.17425 255.88885 Z" style="fill:rgb(97.1%,95.7%,94.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-35" d="M 425.17425 232.78939 L 450.17425 232.78939 L 450.17425 244.33912 L 425.17425 244.33912 Z" style="fill:rgb(93.8%,95.4%,96.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-36" d="M 425.17425 221.23967 L 450.17425 221.23967 L 450.17425 232.78939 L 425.17425 232.78939 Z" style="fill:rgb(89.7%,93.5%,95.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-37" d="M 425.17425 209.68994 L 450.17425 209.68994 L 450.17425 221.23967 L 425.17425 221.23967 Z" style="fill:rgb(86.0%,91.7%,94.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-38" d="M 425.17425 198.14021 L 450.17425 198.14021 L 450.17425 209.68994 L 425.17425 209.68994 Z" style="fill:rgb(98.6%,88.9%,83.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-39" d="M 425.17425 186.59048 L 450.17425 186.59048 L 450.17425 198.14021 L 425.17425 198.14021 Z" style="fill:rgb(85.3%,91.4%,94.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><g class="toytree-Annotation-TileLabel" transform="translate(437.674,143.748)rotate(-90)"><text x="-34.8425" y="2.8104999999999993" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:helvetica;font-size:11.0px;font-weight:normal;vertical-align:baseline;white-space:pre">TF expression</text></g></g><g class="toytree-Annotation-TipTiles" id="t48d2d6fc3ee94a24a62eb4682b9c8552" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 455.17425 637.02992 L 480.17425 637.02992 L 480.17425 648.57965 L 455.17425 648.57965 Z" style="fill:rgb(99.1%,86.4%,79.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 455.17425 625.48019 L 480.17425 625.48019 L 480.17425 637.02992 L 455.17425 637.02992 Z" style="fill:rgb(90.5%,93.9%,95.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 455.17425 613.93046 L 480.17425 613.93046 L 480.17425 625.48019 L 455.17425 625.48019 Z" style="fill:rgb(99.2%,86.0%,78.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 455.17425 602.38073 L 480.17425 602.38073 L 480.17425 613.93046 L 455.17425 613.93046 Z" style="fill:rgb(94.0%,60.8%,48.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 455.17425 590.831 L 480.17425 590.831 L 480.17425 602.38073 L 455.17425 602.38073 Z" style="fill:rgb(74.0%,85.8%,91.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 455.17425 579.28127 L 480.17425 579.28127 L 480.17425 590.831 L 455.17425 590.831 Z" style="fill:rgb(77.2%,87.4%,92.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 455.17425 567.73154 L 480.17425 567.73154 L 480.17425 579.28127 L 455.17425 579.28127 Z" style="fill:rgb(21.2%,50.9%,73.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 455.17425 556.18181 L 480.17425 556.18181 L 480.17425 567.73154 L 455.17425 567.73154 Z" style="fill:rgb(99.1%,86.4%,78.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 455.17425 544.63209 L 480.17425 544.63209 L 480.17425 556.18181 L 455.17425 556.18181 Z" style="fill:rgb(72.1%,13.9%,19.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 455.17425 533.08236 L 480.17425 533.08236 L 480.17425 544.63209 L 455.17425 544.63209 Z" style="fill:rgb(85.2%,40.7%,32.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 455.17425 521.53263 L 480.17425 521.53263 L 480.17425 533.08236 L 455.17425 533.08236 Z" style="fill:rgb(97.5%,93.8%,91.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 455.17425 509.9829 L 480.17425 509.9829 L 480.17425 521.53263 L 455.17425 521.53263 Z" style="fill:rgb(78.7%,88.1%,93.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 455.17425 498.43317 L 480.17425 498.43317 L 480.17425 509.9829 L 455.17425 509.9829 Z" style="fill:rgb(19.6%,48.8%,72.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 455.17425 486.88344 L 480.17425 486.88344 L 480.17425 498.43317 L 455.17425 498.43317 Z" style="fill:rgb(28.6%,59.1%,77.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 455.17425 475.33371 L 480.17425 475.33371 L 480.17425 486.88344 L 455.17425 486.88344 Z" style="fill:rgb(97.8%,92.7%,89.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 455.17425 463.78398 L 480.17425 463.78398 L 480.17425 475.33371 L 455.17425 475.33371 Z" style="fill:rgb(45.9%,70.0%,83.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 455.17425 452.23425 L 480.17425 452.23425 L 480.17425 463.78398 L 455.17425 463.78398 Z" style="fill:rgb(96.8%,71.6%,59.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 455.17425 440.68452 L 480.17425 440.68452 L 480.17425 452.23425 L 455.17425 452.23425 Z" style="fill:rgb(96.4%,69.3%,56.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 455.17425 429.13479 L 480.17425 429.13479 L 480.17425 440.68452 L 455.17425 440.68452 Z" style="fill:rgb(89.3%,50.0%,39.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 455.17425 417.58506 L 480.17425 417.58506 L 480.17425 429.13479 L 455.17425 429.13479 Z" style="fill:rgb(59.6%,78.5%,87.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 455.17425 406.03533 L 480.17425 406.03533 L 480.17425 417.58506 L 455.17425 417.58506 Z" style="fill:rgb(83.9%,90.7%,94.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 455.17425 394.4856 L 480.17425 394.4856 L 480.17425 406.03533 L 455.17425 406.03533 Z" style="fill:rgb(98.5%,89.2%,83.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 455.17425 382.93588 L 480.17425 382.93588 L 480.17425 394.4856 L 455.17425 394.4856 Z" style="fill:rgb(89.7%,93.5%,95.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 455.17425 371.38615 L 480.17425 371.38615 L 480.17425 382.93588 L 455.17425 382.93588 Z" style="fill:rgb(96.9%,96.6%,96.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 455.17425 359.83642 L 480.17425 359.83642 L 480.17425 371.38615 L 455.17425 371.38615 Z" style="fill:rgb(54.7%,75.7%,86.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 455.17425 348.28669 L 480.17425 348.28669 L 480.17425 359.83642 L 455.17425 359.83642 Z" style="fill:rgb(75.1%,86.3%,92.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 455.17425 336.73696 L 480.17425 336.73696 L 480.17425 348.28669 L 455.17425 348.28669 Z" style="fill:rgb(74.9%,86.2%,92.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 455.17425 325.18723 L 480.17425 325.18723 L 480.17425 336.73696 L 455.17425 336.73696 Z" style="fill:rgb(95.2%,96.1%,96.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 455.17425 313.6375 L 480.17425 313.6375 L 480.17425 325.18723 L 455.17425 325.18723 Z" style="fill:rgb(97.3%,74.2%,63.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 455.17425 302.08777 L 480.17425 302.08777 L 480.17425 313.6375 L 455.17425 313.6375 Z" style="fill:rgb(91.5%,94.3%,95.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 455.17425 290.53804 L 480.17425 290.53804 L 480.17425 302.08777 L 455.17425 302.08777 Z" style="fill:rgb(86.3%,91.9%,94.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 455.17425 278.98831 L 480.17425 278.98831 L 480.17425 290.53804 L 455.17425 290.53804 Z" style="fill:rgb(95.7%,96.3%,96.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-32" d="M 455.17425 267.43858 L 480.17425 267.43858 L 480.17425 278.98831 L 455.17425 278.98831 Z" style="fill:rgb(97.5%,93.7%,91.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-33" d="M 455.17425 255.88885 L 480.17425 255.88885 L 480.17425 267.43858 L 455.17425 267.43858 Z" style="fill:rgb(98.5%,89.1%,83.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-34" d="M 455.17425 244.33912 L 480.17425 244.33912 L 480.17425 255.88885 L 455.17425 255.88885 Z" style="fill:rgb(99.2%,85.6%,77.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-35" d="M 455.17425 232.78939 L 480.17425 232.78939 L 480.17425 244.33912 L 455.17425 244.33912 Z" style="fill:rgb(97.6%,76.5%,66.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-36" d="M 455.17425 221.23967 L 480.17425 221.23967 L 480.17425 232.78939 L 455.17425 232.78939 Z" style="fill:rgb(96.7%,96.8%,96.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-37" d="M 455.17425 209.68994 L 480.17425 209.68994 L 480.17425 221.23967 L 455.17425 221.23967 Z" style="fill:rgb(98.5%,89.1%,83.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-38" d="M 455.17425 198.14021 L 480.17425 198.14021 L 480.17425 209.68994 L 455.17425 209.68994 Z" style="fill:rgb(97.8%,77.4%,67.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-39" d="M 455.17425 186.59048 L 480.17425 186.59048 L 480.17425 198.14021 L 455.17425 198.14021 Z" style="fill:rgb(83.9%,90.7%,94.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><g class="toytree-Annotation-TileLabel" transform="translate(467.674,148.324)rotate(-90)"><text x="-30.266499999999997" y="2.8104999999999993" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:helvetica;font-size:11.0px;font-weight:normal;vertical-align:baseline;white-space:pre">Anthocyanin</text></g></g><g class="toytree-Annotation-TipTiles" id="tf1500a339b304d3abf05c3fd77d00008" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 485.17425 637.02992 L 510.17425 637.02992 L 510.17425 648.57965 L 485.17425 648.57965 Z" style="fill:rgb(95.5%,96.2%,96.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 485.17425 625.48019 L 510.17425 625.48019 L 510.17425 637.02992 L 485.17425 637.02992 Z" style="fill:rgb(94.1%,95.6%,96.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 485.17425 613.93046 L 510.17425 613.93046 L 510.17425 625.48019 L 485.17425 625.48019 Z" style="fill:rgb(65.7%,81.6%,89.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 485.17425 602.38073 L 510.17425 602.38073 L 510.17425 613.93046 L 485.17425 613.93046 Z" style="fill:rgb(24.7%,55.5%,75.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 485.17425 590.831 L 510.17425 590.831 L 510.17425 602.38073 L 485.17425 602.38073 Z" style="fill:rgb(92.6%,57.6%,45.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 485.17425 579.28127 L 510.17425 579.28127 L 510.17425 590.831 L 485.17425 590.831 Z" style="fill:rgb(96.3%,68.3%,55.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 485.17425 567.73154 L 510.17425 567.73154 L 510.17425 579.28127 L 485.17425 579.28127 Z" style="fill:rgb(96.4%,68.8%,56.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 485.17425 556.18181 L 510.17425 556.18181 L 510.17425 567.73154 L 485.17425 567.73154 Z" style="fill:rgb(97.1%,95.6%,94.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 485.17425 544.63209 L 510.17425 544.63209 L 510.17425 556.18181 L 485.17425 556.18181 Z" style="fill:rgb(4.5%,23.7%,44.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 485.17425 533.08236 L 510.17425 533.08236 L 510.17425 544.63209 L 485.17425 544.63209 Z" style="fill:rgb(18.8%,47.7%,71.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 485.17425 521.53263 L 510.17425 521.53263 L 510.17425 533.08236 L 485.17425 533.08236 Z" style="fill:rgb(74.2%,85.9%,91.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 485.17425 509.9829 L 510.17425 509.9829 L 510.17425 521.53263 L 485.17425 521.53263 Z" style="fill:rgb(87.7%,92.5%,95.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 485.17425 498.43317 L 510.17425 498.43317 L 510.17425 509.9829 L 485.17425 509.9829 Z" style="fill:rgb(98.0%,91.5%,87.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 485.17425 486.88344 L 510.17425 486.88344 L 510.17425 498.43317 L 485.17425 498.43317 Z" style="fill:rgb(98.0%,78.4%,68.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 485.17425 475.33371 L 510.17425 475.33371 L 510.17425 486.88344 L 485.17425 486.88344 Z" style="fill:rgb(82.5%,90.1%,94.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 485.17425 463.78398 L 510.17425 463.78398 L 510.17425 475.33371 L 485.17425 475.33371 Z" style="fill:rgb(96.4%,96.7%,96.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 485.17425 452.23425 L 510.17425 452.23425 L 510.17425 463.78398 L 485.17425 463.78398 Z" style="fill:rgb(60.1%,78.7%,87.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 485.17425 440.68452 L 510.17425 440.68452 L 510.17425 452.23425 L 485.17425 452.23425 Z" style="fill:rgb(23.8%,54.4%,74.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 485.17425 429.13479 L 510.17425 429.13479 L 510.17425 440.68452 L 485.17425 440.68452 Z" style="fill:rgb(91.3%,94.2%,95.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 485.17425 417.58506 L 510.17425 417.58506 L 510.17425 429.13479 L 485.17425 429.13479 Z" style="fill:rgb(98.2%,90.7%,86.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 485.17425 406.03533 L 510.17425 406.03533 L 510.17425 417.58506 L 485.17425 417.58506 Z" style="fill:rgb(94.6%,95.8%,96.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 485.17425 394.4856 L 510.17425 394.4856 L 510.17425 406.03533 L 485.17425 406.03533 Z" style="fill:rgb(71.3%,84.4%,91.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 485.17425 382.93588 L 510.17425 382.93588 L 510.17425 394.4856 L 485.17425 394.4856 Z" style="fill:rgb(97.8%,77.3%,67.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 485.17425 371.38615 L 510.17425 371.38615 L 510.17425 382.93588 L 485.17425 382.93588 Z" style="fill:rgb(96.0%,66.4%,53.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 485.17425 359.83642 L 510.17425 359.83642 L 510.17425 371.38615 L 485.17425 371.38615 Z" style="fill:rgb(94.0%,95.5%,96.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 485.17425 348.28669 L 510.17425 348.28669 L 510.17425 359.83642 L 485.17425 359.83642 Z" style="fill:rgb(98.9%,87.2%,80.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 485.17425 336.73696 L 510.17425 336.73696 L 510.17425 348.28669 L 485.17425 348.28669 Z" style="fill:rgb(97.0%,96.3%,95.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 485.17425 325.18723 L 510.17425 325.18723 L 510.17425 336.73696 L 485.17425 336.73696 Z" style="fill:rgb(80.0%,88.8%,93.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 485.17425 313.6375 L 510.17425 313.6375 L 510.17425 325.18723 L 485.17425 325.18723 Z" style="fill:rgb(89.0%,93.1%,95.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 485.17425 302.08777 L 510.17425 302.08777 L 510.17425 313.6375 L 485.17425 313.6375 Z" style="fill:rgb(94.8%,62.6%,49.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 485.17425 290.53804 L 510.17425 290.53804 L 510.17425 302.08777 L 485.17425 302.08777 Z" style="fill:rgb(98.5%,89.4%,84.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 485.17425 278.98831 L 510.17425 278.98831 L 510.17425 290.53804 L 485.17425 290.53804 Z" style="fill:rgb(99.1%,85.1%,77.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-32" d="M 485.17425 267.43858 L 510.17425 267.43858 L 510.17425 278.98831 L 485.17425 278.98831 Z" style="fill:rgb(95.9%,65.9%,52.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-33" d="M 485.17425 255.88885 L 510.17425 255.88885 L 510.17425 267.43858 L 485.17425 267.43858 Z" style="fill:rgb(97.3%,94.8%,93.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-34" d="M 485.17425 244.33912 L 510.17425 244.33912 L 510.17425 255.88885 L 485.17425 255.88885 Z" style="fill:rgb(97.9%,91.9%,88.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-35" d="M 485.17425 232.78939 L 510.17425 232.78939 L 510.17425 244.33912 L 485.17425 244.33912 Z" style="fill:rgb(98.4%,89.6%,84.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-36" d="M 485.17425 221.23967 L 510.17425 221.23967 L 510.17425 232.78939 L 485.17425 232.78939 Z" style="fill:rgb(95.7%,64.8%,51.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-37" d="M 485.17425 209.68994 L 510.17425 209.68994 L 510.17425 221.23967 L 485.17425 221.23967 Z" style="fill:rgb(99.2%,85.8%,77.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-38" d="M 485.17425 198.14021 L 510.17425 198.14021 L 510.17425 209.68994 L 485.17425 209.68994 Z" style="fill:rgb(98.0%,91.7%,88.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-39" d="M 485.17425 186.59048 L 510.17425 186.59048 L 510.17425 198.14021 L 485.17425 198.14021 Z" style="fill:rgb(95.8%,65.4%,51.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><g class="toytree-Annotation-TileLabel" transform="translate(497.674,151.69)rotate(-90)"><text x="-26.900499999999997" y="2.8104999999999993" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:helvetica;font-size:11.0px;font-weight:normal;vertical-align:baseline;white-space:pre">Carotenoid</text></g></g><g class="toytree-mark-Toytree" id="tf74d9246daa44f719a38d5ce85130881"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 149.8 632.7 L 149.8 642.8 L 380.2 642.8" id="42,0" style=""></path><path d="M 182.7 622.6 L 182.7 631.3 L 380.2 631.3" id="41,1" style=""></path><path d="M 215.6 613.9 L 215.6 619.7 L 380.2 619.7" id="40,2" style=""></path><path d="M 215.6 613.9 L 215.6 608.2 L 380.2 608.2" id="40,3" style=""></path><path d="M 182.7 583.6 L 182.7 596.6 L 380.2 596.6" id="45,4" style=""></path><path d="M 248.5 579.3 L 248.5 585.1 L 380.2 585.1" id="43,5" style=""></path><path d="M 248.5 579.3 L 248.5 573.5 L 380.2 573.5" id="43,6" style=""></path><path d="M 215.6 570.6 L 215.6 562.0 L 380.2 562.0" id="44,7" style=""></path><path d="M 248.5 544.6 L 248.5 550.4 L 380.2 550.4" id="46,8" style=""></path><path d="M 248.5 544.6 L 248.5 538.9 L 380.2 538.9" id="46,9" style=""></path><path d="M 215.6 536.0 L 215.6 527.3 L 380.2 527.3" id="47,10" style=""></path><path d="M 281.4 507.1 L 281.4 515.8 L 380.2 515.8" id="49,11" style=""></path><path d="M 314.3 498.4 L 314.3 504.2 L 380.2 504.2" id="48,12" style=""></path><path d="M 314.3 498.4 L 314.3 492.7 L 380.2 492.7" id="48,13" style=""></path><path d="M 248.5 494.1 L 248.5 481.1 L 380.2 481.1" id="50,14" style=""></path><path d="M 248.5 460.9 L 248.5 469.6 L 380.2 469.6" id="52,15" style=""></path><path d="M 281.4 452.2 L 281.4 458.0 L 380.2 458.0" id="51,16" style=""></path><path d="M 281.4 452.2 L 281.4 446.5 L 380.2 446.5" id="51,17" style=""></path><path d="M 116.8 421.9 L 116.8 434.9 L 380.2 434.9" id="59,18" style=""></path><path d="M 182.7 417.6 L 182.7 423.4 L 380.2 423.4" id="57,19" style=""></path><path d="M 182.7 417.6 L 182.7 411.8 L 380.2 411.8" id="57,20" style=""></path><path d="M 149.8 408.9 L 149.8 400.3 L 380.2 400.3" id="58,21" style=""></path><path d="M 149.8 382.9 L 149.8 388.7 L 380.2 388.7" id="61,22" style=""></path><path d="M 149.8 382.9 L 149.8 377.2 L 380.2 377.2" id="61,23" style=""></path><path d="M 182.7 359.8 L 182.7 365.6 L 380.2 365.6" id="62,24" style=""></path><path d="M 182.7 359.8 L 182.7 354.1 L 380.2 354.1" id="62,25" style=""></path><path d="M 182.7 336.7 L 182.7 342.5 L 380.2 342.5" id="63,26" style=""></path><path d="M 182.7 336.7 L 182.7 331.0 L 380.2 331.0" id="63,27" style=""></path><path d="M 149.8 283.8 L 149.8 319.4 L 380.2 319.4" id="74,28" style=""></path><path d="M 215.6 280.8 L 215.6 307.9 L 380.2 307.9" id="72,29" style=""></path><path d="M 347.3 290.5 L 347.3 296.3 L 380.2 296.3" id="66,30" style=""></path><path d="M 347.3 290.5 L 347.3 284.8 L 380.2 284.8" id="66,31" style=""></path><path d="M 314.3 281.9 L 314.3 273.2 L 380.2 273.2" id="67,32" style=""></path><path d="M 281.4 271.8 L 281.4 261.7 L 380.2 261.7" id="68,33" style=""></path><path d="M 314.3 244.3 L 314.3 250.1 L 380.2 250.1" id="69,34" style=""></path><path d="M 314.3 244.3 L 314.3 238.6 L 380.2 238.6" id="69,35" style=""></path><path d="M 281.4 235.7 L 281.4 227.0 L 380.2 227.0" id="70,36" style=""></path><path d="M 182.7 248.1 L 182.7 215.5 L 380.2 215.5" id="73,37" style=""></path><path d="M 149.8 198.1 L 149.8 203.9 L 380.2 203.9" id="75,38" style=""></path><path d="M 149.8 198.1 L 149.8 192.4 L 380.2 192.4" id="75,39" style=""></path><path d="M 182.7 622.6 L 182.7 613.9 L 215.6 613.9" id="41,40" style=""></path><path d="M 149.8 632.7 L 149.8 622.6 L 182.7 622.6" id="42,41" style=""></path><path d="M 116.8 588.9 L 116.8 632.7 L 149.8 632.7" id="56,42" style=""></path><path d="M 215.6 570.6 L 215.6 579.3 L 248.5 579.3" id="44,43" style=""></path><path d="M 182.7 583.6 L 182.7 570.6 L 215.6 570.6" id="45,44" style=""></path><path d="M 149.8 545.2 L 149.8 583.6 L 182.7 583.6" id="55,45" style=""></path><path d="M 215.6 536.0 L 215.6 544.6 L 248.5 544.6" id="47,46" style=""></path><path d="M 182.7 506.7 L 182.7 536.0 L 215.6 536.0" id="54,47" style=""></path><path d="M 281.4 507.1 L 281.4 498.4 L 314.3 498.4" id="49,48" style=""></path><path d="M 248.5 494.1 L 248.5 507.1 L 281.4 507.1" id="50,49" style=""></path><path d="M 215.6 477.5 L 215.6 494.1 L 248.5 494.1" id="53,50" style=""></path><path d="M 248.5 460.9 L 248.5 452.2 L 281.4 452.2" id="52,51" style=""></path><path d="M 215.6 477.5 L 215.6 460.9 L 248.5 460.9" id="53,52" style=""></path><path d="M 182.7 506.7 L 182.7 477.5 L 215.6 477.5" id="54,53" style=""></path><path d="M 149.8 545.2 L 149.8 506.7 L 182.7 506.7" id="55,54" style=""></path><path d="M 116.8 588.9 L 116.8 545.2 L 149.8 545.2" id="56,55" style=""></path><path d="M 83.9 505.4 L 83.9 588.9 L 116.8 588.9" id="60,56" style=""></path><path d="M 149.8 408.9 L 149.8 417.6 L 182.7 417.6" id="58,57" style=""></path><path d="M 116.8 421.9 L 116.8 408.9 L 149.8 408.9" id="59,58" style=""></path><path d="M 83.9 505.4 L 83.9 421.9 L 116.8 421.9" id="60,59" style=""></path><path d="M 51.0 404.4 L 51.0 505.4 L 83.9 505.4" id="78,60" style=""></path><path d="M 116.8 365.6 L 116.8 382.9 L 149.8 382.9" id="65,61" style=""></path><path d="M 149.8 348.3 L 149.8 359.8 L 182.7 359.8" id="64,62" style=""></path><path d="M 149.8 348.3 L 149.8 336.7 L 182.7 336.7" id="64,63" style=""></path><path d="M 116.8 365.6 L 116.8 348.3 L 149.8 348.3" id="65,64" style=""></path><path d="M 83.9 303.3 L 83.9 365.6 L 116.8 365.6" id="77,65" style=""></path><path d="M 314.3 281.9 L 314.3 290.5 L 347.3 290.5" id="67,66" style=""></path><path d="M 281.4 271.8 L 281.4 281.9 L 314.3 281.9" id="68,67" style=""></path><path d="M 248.5 253.7 L 248.5 271.8 L 281.4 271.8" id="71,68" style=""></path><path d="M 281.4 235.7 L 281.4 244.3 L 314.3 244.3" id="70,69" style=""></path><path d="M 248.5 253.7 L 248.5 235.7 L 281.4 235.7" id="71,70" style=""></path><path d="M 215.6 280.8 L 215.6 253.7 L 248.5 253.7" id="72,71" style=""></path><path d="M 182.7 248.1 L 182.7 280.8 L 215.6 280.8" id="73,72" style=""></path><path d="M 149.8 283.8 L 149.8 248.1 L 182.7 248.1" id="74,73" style=""></path><path d="M 116.8 241.0 L 116.8 283.8 L 149.8 283.8" id="76,74" style=""></path><path d="M 116.8 241.0 L 116.8 198.1 L 149.8 198.1" id="76,75" style=""></path><path d="M 83.9 303.3 L 83.9 241.0 L 116.8 241.0" id="77,76" style=""></path><path d="M 51.0 404.4 L 51.0 303.3 L 83.9 303.3" id="78,77" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(380.174,642.805)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(380.174,631.255)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(380.174,619.705)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(380.174,608.156)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(380.174,596.606)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(380.174,585.056)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(380.174,573.506)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(380.174,561.957)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(380.174,550.407)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(380.174,538.857)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(380.174,527.307)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(380.174,515.758)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(380.174,504.208)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(380.174,492.658)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(380.174,481.109)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(380.174,469.559)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(380.174,458.009)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(380.174,446.459)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(380.174,434.91)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(380.174,423.36)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(380.174,411.81)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(380.174,400.26)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(380.174,388.711)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(380.174,377.161)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(380.174,365.611)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(380.174,354.062)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(380.174,342.512)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(380.174,330.962)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(380.174,319.412)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r28</text></g><g class="toytree-TipLabel" transform="translate(380.174,307.863)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r29</text></g><g class="toytree-TipLabel" transform="translate(380.174,296.313)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r30</text></g><g class="toytree-TipLabel" transform="translate(380.174,284.763)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r31</text></g><g class="toytree-TipLabel" transform="translate(380.174,273.213)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r32</text></g><g class="toytree-TipLabel" transform="translate(380.174,261.664)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r33</text></g><g class="toytree-TipLabel" transform="translate(380.174,250.114)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r34</text></g><g class="toytree-TipLabel" transform="translate(380.174,238.564)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r35</text></g><g class="toytree-TipLabel" transform="translate(380.174,227.015)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r36</text></g><g class="toytree-TipLabel" transform="translate(380.174,215.465)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r37</text></g><g class="toytree-TipLabel" transform="translate(380.174,203.915)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r38</text></g><g class="toytree-TipLabel" transform="translate(380.174,192.365)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r39</text></g></g></g><g id="t6b9127724e67436c92bc5e77a3c5c3c5" class="toytree-Annotation-ColorScale" transform="translate(145.58645633675485,72.68034193855294)"><rect style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.75;fill:url(#t6b9127724e67436c92bc5e77a3c5c3c5-gradient-0)" x="0" y="0" width="140.0" height="12.0"></rect><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="0.0" y1="12.0" x2="0.0" y2="17.0"></line><g transform="translate(0.0,17.0)"><text x="-5.334" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-3</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="70.0" y1="12.0" x2="70.0" y2="17.0"></line><g transform="translate(70.0,17.0)"><text x="-3.3360000000000003" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="140.0" y1="12.0" x2="140.0" y2="17.0"></line><g transform="translate(140.0,17.0)"><text x="-3.3360000000000003" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(70.0,-15.575)"><text x="-74.004" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Within-trait SD from mean</text></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>



## Fit the replicate model

The default priors are proper and use the standardized model units: coefficient and predictor-mean Normal SDs are 1.5; predictor and residual SDs have HalfNormal scale 1; biological SDs have HalfNormal scale 0.5; correlation matrices have LKJ concentration 2. Response lambda has a uniform prior on (0,1). The predictor kernel is fixed at lambda 1. These are starting assumptions to assess, not universal priors for all expression data.

The Gaussian population states are integrated out analytically. NUTS samples regression and variance parameters; conditional Gaussian draws recover population means afterward. This requires the optional `pyro-ppl` and CPU PyTorch packages. This example uses two chains for an initial demonstration; the API defaults to four. Inspect all diagnostics before interpreting the fit. Species-specific variances (`pooling=0.35`) add many parameters and can make a four-chain fit take an hour or longer on a CPU. Common variances (`pooling=0`) still estimate biological variation and integrate uncertain population means.


```python
fit = tree.pcm.pgls_hierarchical(
    responses=responses,
    predictors=["tf_flower"],
    observations=observations,
    assay_spec=assay_spec,
    standardization=standardization,
    num_chains=2,
    num_samples=1000,
    warmup_steps=500,
    target_accept_prob=0.9,
    seed=81041,
)
```

    /home/deren/miniconda3/envs/toytree-dev/lib/python3.12/site-packages/tqdm/auto.py:21: TqdmWarning: IProgress not found. Please update jupyter and ipywidgets. See https://ipywidgets.readthedocs.io/en/stable/user_install.html
      from .autonotebook import tqdm as notebook_tqdm



```python
fit
```




    PCMPGLSHierarchicalResult(ntips=40, mode='replicate', complete=True, converged=True)




```python
fit.sampler.chains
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
      <th>chain</th>
      <th>seed</th>
      <th>completed_steps</th>
      <th>retained</th>
      <th>evaluations</th>
      <th>divergences</th>
      <th>max_depth_observed</th>
      <th>transitions_reaching_max_depth</th>
      <th>acceptance_rate</th>
      <th>complete</th>
      <th>stopping_reason</th>
      <th>error</th>
      <th>failure</th>
      <th>seconds</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>0</td>
      <td>522105109895357519</td>
      <td>1500</td>
      <td>1000</td>
      <td>14927</td>
      <td>[]</td>
      <td>6</td>
      <td>0</td>
      <td>1.0</td>
      <td>True</td>
      <td>completed</td>
      <td>None</td>
      <td>None</td>
      <td>142.464228</td>
    </tr>
    <tr>
      <th>1</th>
      <td>1</td>
      <td>7033633059819633101</td>
      <td>1500</td>
      <td>1000</td>
      <td>16463</td>
      <td>[]</td>
      <td>6</td>
      <td>0</td>
      <td>1.0</td>
      <td>True</td>
      <td>completed</td>
      <td>None</td>
      <td>None</td>
      <td>168.613603</td>
    </tr>
  </tbody>
</table>
</div>




```python
diagnostic_ranges = fit.diagnostics[["rhat", "ess_bulk", "ess_tail"]].agg(["min", "max"])
diagnostic_ranges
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
      <th>rhat</th>
      <th>ess_bulk</th>
      <th>ess_tail</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>min</th>
      <td>0.999252</td>
      <td>1635.012669</td>
      <td>906.296578</td>
    </tr>
    <tr>
      <th>max</th>
      <td>1.003587</td>
      <td>2566.696471</td>
      <td>1788.024832</td>
    </tr>
  </tbody>
</table>
</div>



`complete` means every chain finished. `converged` additionally requires no divergences, R-hat ≤1.01 and bulk/tail ESS ≥400 for sampled coordinates and derived free coefficients/covariances. A short run may complete without meeting those thresholds. Inspect individual diagnostics and chain depth/acceptance; longer runs do not repair a misspecified model or an unidentified association.

The observations contain 120 RNA plants and 120 buds, but the evolutionary sample is still 40 species. The replicate layer estimates within-population variation rather than treating 120 plants as independent phylogenetic tips.

This run passes all parameter diagnostics (maximum derived R-hat 1.004; minimum bulk/tail ESS 1,635/906). The conditional population summaries below also pass. A separate four-chain fit with `pooling=0.35` passed the same gates and gave similar slopes; its longer runtime and diagnostics are recorded in the validation report.

## Compare slopes with a regression on sample means

The naive comparison fits the measured species averages as exact predictors and responses. It uses multivariate ML with estimated lambda and conditional intervals. The hierarchical fit uses proper priors and integrates mean/variance uncertainty. Their intervals answer different inferential questions, so a wider or narrower interval alone does not establish that one method is calibrated.


```python
naive = tree.pcm.pgls_multivariate(
    responses=responses,
    formula="~ tf_flower",
    data=means,
)
coefficient_summary = fit.coefficient_summary()
```


```python
coefficient_summary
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
      <th></th>
      <th>mean</th>
      <th>sd</th>
      <th>median</th>
      <th>lower</th>
      <th>upper</th>
    </tr>
    <tr>
      <th>predictor</th>
      <th>response</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th rowspan="2" valign="top">Intercept</th>
      <th>log_anthocyanin</th>
      <td>-1.986302</td>
      <td>0.307805</td>
      <td>-1.984593</td>
      <td>-2.601840</td>
      <td>-1.365206</td>
    </tr>
    <tr>
      <th>log_carotenoid</th>
      <td>4.771784</td>
      <td>0.449457</td>
      <td>4.773483</td>
      <td>3.862703</td>
      <td>5.635496</td>
    </tr>
    <tr>
      <th rowspan="2" valign="top">tf_flower</th>
      <th>log_anthocyanin</th>
      <td>0.742145</td>
      <td>0.056739</td>
      <td>0.742749</td>
      <td>0.634719</td>
      <td>0.858457</td>
    </tr>
    <tr>
      <th>log_carotenoid</th>
      <td>-0.699246</td>
      <td>0.083200</td>
      <td>-0.700452</td>
      <td>-0.863667</td>
      <td>-0.534007</td>
    </tr>
  </tbody>
</table>
</div>




```python
slope_canvas = toyplot.Canvas(width=720, height=260)
slope_axis = slope_canvas.cartesian(
    bounds=(160, 660, 40, 190), xlabel="Pigment change per unit TF expression",
    ymin=-0.5, ymax=1.5,
)
slope_axis.y.ticks.labels.angle = -90
slope_axis.y.ticks.locator = toyplot.locator.Explicit([0, 1], ["Anthocyanin", "Carotenoid"])
naive_intervals = naive.conf_int().loc["tf_flower"]
for idx, response in enumerate(responses):
    row = coefficient_summary.loc[("tf_flower", response)]
    slope_axis.plot([row.lower, row.upper], [idx + 0.1] * 2, color="darkcyan", stroke_width=3)
    slope_axis.scatterplot(row["mean"], idx + 0.1, color="darkcyan", size=7)
    bounds = naive_intervals.loc[response]
    slope_axis.plot(bounds.to_numpy(), [idx - 0.1] * 2, color="gray", stroke_width=2)
    slope_axis.scatterplot(naive.params.loc["tf_flower", response], idx - 0.1, color="gray", size=6)
    slope_axis.scatterplot([0.72, -0.72][idx], idx, color="black", marker="d", size=7)
slope_canvas
```




<div class="toyplot" id="t165ef3e56a7040a18cc82e61989adc4e" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="720.0px" height="260.0px" viewBox="0 0 720.0 260.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t38e9c759392742d3ac3fdeb6e8b4843a"><g class="toyplot-coordinates-Cartesian" id="t1c489f1a8feb4b87a0816c184d4b1bbc"><clipPath id="tb6ff1414e33f426191e1f8d77b8d6127"><rect x="150.0" y="30.0" width="520.0" height="170.0"></rect></clipPath><g clip-path="url(#tb6ff1414e33f426191e1f8d77b8d6127)"><g class="toyplot-mark-Plot" style="fill:none" id="t0c70ac99359a415297b0e4e9bc3cd44c"><g class="toyplot-Series"><path d="M 568.6797611580449 145.0 L 624.6141866424166 145.0" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:3.0"></path></g></g><g class="toyplot-mark-Point" id="tc0a32bc656404c2295c0e22537fb38fd"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(595.5363235276817, 145.0)"><circle r="3.5"></circle></g></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t6ac1aface969478fb9c4e0decfda88d4"><g class="toyplot-Series"><path d="M 569.0560166956654 160.0 L 621.2883070989409 160.0" style="stroke:rgb(50.2%,50.2%,50.2%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Point" id="t6f90c448e55b408ab1a8ffa23888b039"><g class="toyplot-Series"><g style="fill:rgb(50.2%,50.2%,50.2%);fill-opacity:1.0;opacity:1.0;stroke:rgb(50.2%,50.2%,50.2%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(595.1721618973031, 160.0)"><circle r="3.0"></circle></g></g></g><g class="toyplot-mark-Point" id="t4f35cd9788844829afcb3decfe0a5856"><g class="toyplot-Series"><g style="fill:rgb(0%,0%,0%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,0%,0%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(590.0, 152.5)"><rect x="-3.5" y="-3.5" width="7.0" height="7.0" transform="rotate(-45)"></rect></g></g></g><g class="toyplot-mark-Plot" style="fill:none" id="te7eb22a945bf44f9b45d7385c38607c0"><g class="toyplot-Series"><path d="M 194.0833216345406 70.0 L 276.49820828205907 70.0" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:3.0"></path></g></g><g class="toyplot-mark-Point" id="t56ed786c022b474aa297748638423ca2"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(235.18851404772136, 70.0)"><circle r="3.5"></circle></g></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t2ac8433bb9a9489abf2bbfff88d1819e"><g class="toyplot-Series"><path d="M 200.8439140032703 85.0 L 274.0090179886731 85.0" style="stroke:rgb(50.2%,50.2%,50.2%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Point" id="tc10277800726418eb7757d59fd85d335"><g class="toyplot-Series"><g style="fill:rgb(50.2%,50.2%,50.2%);fill-opacity:1.0;opacity:1.0;stroke:rgb(50.2%,50.2%,50.2%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(237.42646599597174, 85.0)"><circle r="3.0"></circle></g></g></g><g class="toyplot-mark-Point" id="tdf8d95695d7b4b948f7af8894b38c192"><g class="toyplot-Series"><g style="fill:rgb(0%,0%,0%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,0%,0%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(230.0, 77.5)"><rect x="-3.5" y="-3.5" width="7.0" height="7.0" transform="rotate(-45)"></rect></g></g></g></g><g class="toyplot-coordinates-Axis" id="t762d35b30b9b4a158b04ab3653c6f48e" transform="translate(160.0,190.0)translate(0,10.0)"><line x1="34.08332163454059" y1="0" x2="464.6141866424166" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-8.615" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1.0</text></g><g transform="translate(125.0,6)"><text x="-8.615" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-0.5</text></g><g transform="translate(250.0,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.0</text></g><g transform="translate(375.0,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(500.0,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.0</text></g></g><g transform="translate(250.0,22)"><text x="-112.36200000000001" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Pigment change per unit TF expression</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t395ea9891ba844859e3481b8fae962a1" transform="translate(160.0,190.0)rotate(-90.0)translate(0,-10.0)"><line x1="30.0" y1="0" x2="120.0" y2="0" style=""></line><g><g transform="translate(37.5,-6)rotate(90)"><text x="-55.03" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">Anthocyanin</text></g><g transform="translate(112.5,-6)rotate(90)"><text x="-48.91" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">Carotenoid</text></g></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t165ef3e56a7040a18cc82e61989adc4e";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t38e9c759392742d3ac3fdeb6e8b4843a";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t0c70ac99359a415297b0e4e9bc3cd44c","data","plot data",["x", "y0"],[[0.6347190446321797, 0.8584567465696663], [0.1, 0.1]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tc0a32bc656404c2295c0e22537fb38fd","data","point",["x", "y0"],[[0.7421452941107265], [0.1]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t6ac1aface969478fb9c4e0decfda88d4","data","plot data",["x", "y0"],[[0.6362240667826617, 0.8451532283957635], [-0.1, -0.1]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t6f90c448e55b408ab1a8ffa23888b039","data","point",["x", "y0"],[[0.7406886475892126], [-0.1]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t4f35cd9788844829afcb3decfe0a5856","data","point",["x", "y0"],[[0.72], [0.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"te7eb22a945bf44f9b45d7385c38607c0","data","plot data",["x", "y0"],[[-0.8636667134618377, -0.5340071668717635], [1.1, 1.1]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t56ed786c022b474aa297748638423ca2","data","point",["x", "y0"],[[-0.6992459438091145], [1.1]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t2ac8433bb9a9489abf2bbfff88d1819e","data","plot data",["x", "y0"],[[-0.8366243439869188, -0.5439639280453075], [0.9, 0.9]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tc10277800726418eb7757d59fd85d335","data","point",["x", "y0"],[[-0.6902941360161131], [0.9]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tdf8d95695d7b4b948f7af8894b38c192","data","point",["x", "y0"],[[-0.72], [1.0]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t762d35b30b9b4a158b04ab3653c6f48e",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.0, "min": -1.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 500.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t395ea9891ba844859e3481b8fae962a1",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.5, "min": -0.5}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 150.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



Teal shows hierarchical posterior means and 95% credible intervals; gray shows naive ML estimates and conditional 95% intervals. Black diamonds mark the generating total effects, +0.72 and −0.72, through the two pathways. These generating values are used only for comparison, not supplied to the fit. The simulator's TF noise is modest, so a large difference from naive slopes is not guaranteed.


```python
opposite_signs = fit.joint_sign_probability(
    "tf_flower", {"log_anthocyanin": 1, "log_carotenoid": -1},
)
opposite_signs
```




    {'probability': 1.0,
     'diagnostics': {'rhat': nan,
      'ess_bulk': nan,
      'ess_tail': nan,
      'ess_mean': nan,
      'mcse_mean': nan},
     'constant_trace': True,
     'converged': True}



This is a joint posterior sign probability, not a p-value, a genome-wide discovery threshold, or evidence of direct molecular regulation. A constant sign trace means the run did not visit the opposite event; it does not resolve arbitrarily small tail probabilities. The returned event diagnostics preserve that limitation.

## Recover population means and predict new plants

Population estimates condition on all supplied assays and the species tree. Their uncertainty includes finite replication and uncertain regression/variance parameters. Prediction for a new plant adds within-population variation. They are distinct targets.


```python
population_summary = fit.population_summary(seed=81042)
latent_diagnostic_ranges = fit.latent_diagnostics[["rhat", "ess_bulk", "ess_tail"]].agg(["min", "max"])
```


```python
latent_diagnostic_ranges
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
      <th>rhat</th>
      <th>ess_bulk</th>
      <th>ess_tail</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>min</th>
      <td>0.999120</td>
      <td>1572.701599</td>
      <td>1657.851208</td>
    </tr>
    <tr>
      <th>max</th>
      <td>1.002099</td>
      <td>2193.222580</td>
      <td>2095.507666</td>
    </tr>
  </tbody>
</table>
</div>




```python
# Display eight tips chosen by their labels, not by effect size.
selected_tips = tree.get_tip_labels()[:8]
latent_tf = population_summary.xs("tf_flower", level="trait").loc[selected_tips]
mean_canvas = toyplot.Canvas(width=720, height=300)
mean_axis = mean_canvas.cartesian(
    bounds=(65, 650, 35, 225), xlabel="Species", ylabel="TF expression",
)
mean_axis.y.ticks.labels.angle = -90
mean_axis.x.ticks.locator = toyplot.locator.Explicit(range(8), selected_tips)
for idx, tip in enumerate(selected_tips):
    row = latent_tf.loc[tip]
    mean_axis.plot([idx, idx], [row.lower, row.upper], color="darkcyan", stroke_width=3)
    mean_axis.scatterplot(idx, row["mean"], color="darkcyan", size=7)
    mean_axis.scatterplot(idx + 0.12, rna_means.loc[tip], color="gray", size=6)
    mean_axis.scatterplot(idx - 0.12, 5 + example.population.loc[tip, "tf_flower"], marker="d", color="black", size=6)
mean_canvas
```




<div class="toyplot" id="tc45563511832493ea902374c7431c826" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="720.0px" height="300.0px" viewBox="0 0 720.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tc189322cffb944d891674aff609e4a99"><g class="toyplot-coordinates-Cartesian" id="t4c68f1379a2d4f8da2cee3789a2ed3b0"><clipPath id="tae58f2b899304f7b8179ed7f20c98d34"><rect x="55.0" y="25.0" width="605.0" height="210.0"></rect></clipPath><g clip-path="url(#tae58f2b899304f7b8179ed7f20c98d34)"><g class="toyplot-mark-Plot" style="fill:none" id="t76e19c832fa644fda021040aa79492a2"><g class="toyplot-Series"><path d="M 77.56723784951062 107.46504335470132 L 77.56723784951062 89.60139905085204" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:3.0"></path></g></g><g class="toyplot-mark-Point" id="t8e2b2c54ce48450584318ecdcc850384"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(77.56723784951062, 98.61300163054025)"><circle r="3.5"></circle></g></g></g><g class="toyplot-mark-Point" id="t5a686756211d481b90aca633f60e8a24"><g class="toyplot-Series"><g style="fill:rgb(50.2%,50.2%,50.2%);fill-opacity:1.0;opacity:1.0;stroke:rgb(50.2%,50.2%,50.2%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(87.16493255181311, 98.09622976649108)"><circle r="3.0"></circle></g></g></g><g class="toyplot-mark-Point" id="t161d69a5bb404a1a80613176577a04c0"><g class="toyplot-Series"><g style="fill:rgb(0%,0%,0%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,0%,0%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(67.96954314720813, 93.10931175237278)"><rect x="-3.0" y="-3.0" width="6.0" height="6.0" transform="rotate(-45)"></rect></g></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tc99d7d3770d04f77b76614e0a32d3447"><g class="toyplot-Series"><path d="M 157.54802703536473 114.74338485489614 L 157.54802703536473 96.0726947380048" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:3.0"></path></g></g><g class="toyplot-mark-Point" id="t0409fbec38af475193507c31d0d4c6ab"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(157.54802703536473, 105.50756765716059)"><circle r="3.5"></circle></g></g></g><g class="toyplot-mark-Point" id="te41ef7ab6ac34f41bbee382a7a2c73ba"><g class="toyplot-Series"><g style="fill:rgb(50.2%,50.2%,50.2%);fill-opacity:1.0;opacity:1.0;stroke:rgb(50.2%,50.2%,50.2%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(167.14572173766723, 102.98942967236945)"><circle r="3.0"></circle></g></g></g><g class="toyplot-mark-Point" id="tdbc11eb7556b42089458316bde802395"><g class="toyplot-Series"><g style="fill:rgb(0%,0%,0%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,0%,0%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(147.95033233306222, 110.89859841112838)"><rect x="-3.0" y="-3.0" width="6.0" height="6.0" transform="rotate(-45)"></rect></g></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tf32b340c153e4d5cba0387dad67c3003"><g class="toyplot-Series"><path d="M 237.52881622121882 79.32429350723376 L 237.52881622121882 60.840034866403286" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:3.0"></path></g></g><g class="toyplot-mark-Point" id="tf634a93f6cd64083915aaaa780579963"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(237.52881622121882, 69.80192903493429)"><circle r="3.5"></circle></g></g></g><g class="toyplot-mark-Point" id="ta86297ac3b774b8682aeff9b0c7655b1"><g class="toyplot-Series"><g style="fill:rgb(50.2%,50.2%,50.2%);fill-opacity:1.0;opacity:1.0;stroke:rgb(50.2%,50.2%,50.2%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(247.12651092352135, 67.57362122546009)"><circle r="3.0"></circle></g></g></g><g class="toyplot-mark-Point" id="t5daaa6bc79c448d0afd24d263ccca297"><g class="toyplot-Series"><g style="fill:rgb(0%,0%,0%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,0%,0%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(227.93112151891634, 59.358225190919846)"><rect x="-3.0" y="-3.0" width="6.0" height="6.0" transform="rotate(-45)"></rect></g></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t9e3a46b8e9954b0fa1513d3f393ed60c"><g class="toyplot-Series"><path d="M 317.5096054070729 66.53862680713894 L 317.5096054070729 47.95649124938244" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:3.0"></path></g></g><g class="toyplot-mark-Point" id="tc887ee6b5e0a4636b1804e95cbca7135"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(317.5096054070729, 57.396328818857725)"><circle r="3.5"></circle></g></g></g><g class="toyplot-mark-Point" id="t6cd06b6b18f3465d9b52ec040a0391ca"><g class="toyplot-Series"><g style="fill:rgb(50.2%,50.2%,50.2%);fill-opacity:1.0;opacity:1.0;stroke:rgb(50.2%,50.2%,50.2%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(327.1073001093755, 59.35506285986975)"><circle r="3.0"></circle></g></g></g><g class="toyplot-mark-Point" id="t295b732d430b4be58492e15f73349baf"><g class="toyplot-Series"><g style="fill:rgb(0%,0%,0%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,0%,0%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(307.91191070477043, 57.66524365088012)"><rect x="-3.0" y="-3.0" width="6.0" height="6.0" transform="rotate(-45)"></rect></g></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t36f7af8aad994d3fa3a0c7256cbe9ba5"><g class="toyplot-Series"><path d="M 397.49039459292703 169.34047465581628 L 397.49039459292703 150.2323744279921" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:3.0"></path></g></g><g class="toyplot-mark-Point" id="tf41acac9ad60461bbc431d548cd80369"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(397.49039459292703, 159.86969272100094)"><circle r="3.5"></circle></g></g></g><g class="toyplot-mark-Point" id="td7e26b79628b433caa5b4512888dd361"><g class="toyplot-Series"><g style="fill:rgb(50.2%,50.2%,50.2%);fill-opacity:1.0;opacity:1.0;stroke:rgb(50.2%,50.2%,50.2%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(407.0880892952295, 158.0548375838686)"><circle r="3.0"></circle></g></g></g><g class="toyplot-mark-Point" id="tf06f214b699b4f7eab81b06fedf640b6"><g class="toyplot-Series"><g style="fill:rgb(0%,0%,0%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,0%,0%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(387.8926998906245, 151.98285490142786)"><rect x="-3.0" y="-3.0" width="6.0" height="6.0" transform="rotate(-45)"></rect></g></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t88cc164c502d4128b7d91022276cadae"><g class="toyplot-Series"><path d="M 477.47118377878115 189.96324350710887 L 477.47118377878115 171.75837992701562" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:3.0"></path></g></g><g class="toyplot-mark-Point" id="t801580d2c9bb4a57b680edb1f4433357"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(477.47118377878115, 180.87081195168906)"><circle r="3.5"></circle></g></g></g><g class="toyplot-mark-Point" id="t57674a9f0b824f588d32200166c0cfc7"><g class="toyplot-Series"><g style="fill:rgb(50.2%,50.2%,50.2%);fill-opacity:1.0;opacity:1.0;stroke:rgb(50.2%,50.2%,50.2%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(487.0688784810837, 183.0251311749719)"><circle r="3.0"></circle></g></g></g><g class="toyplot-mark-Point" id="ted5caf7ac92b4ee6b485440f6a58f023"><g class="toyplot-Series"><g style="fill:rgb(0%,0%,0%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,0%,0%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(467.8734890764787, 181.90989683893432)"><rect x="-3.0" y="-3.0" width="6.0" height="6.0" transform="rotate(-45)"></rect></g></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t656639c9f6f94fe7ad831c461188f1e3"><g class="toyplot-Series"><path d="M 557.4519729646353 225.0 L 557.4519729646353 206.88774397939554" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:3.0"></path></g></g><g class="toyplot-mark-Point" id="tee7479b741ad4f99ad4d15c41ddd3196"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(557.4519729646353, 215.82182424426028)"><circle r="3.5"></circle></g></g></g><g class="toyplot-mark-Point" id="tbe823b88f6a34e08b4339be19bf104b8"><g class="toyplot-Series"><g style="fill:rgb(50.2%,50.2%,50.2%);fill-opacity:1.0;opacity:1.0;stroke:rgb(50.2%,50.2%,50.2%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(567.0496676669378, 217.4504070193812)"><circle r="3.0"></circle></g></g></g><g class="toyplot-mark-Point" id="t2d339e513fbd490591fa9fcde853eff9"><g class="toyplot-Series"><g style="fill:rgb(0%,0%,0%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,0%,0%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(547.8542782623327, 218.6509070164901)"><rect x="-3.0" y="-3.0" width="6.0" height="6.0" transform="rotate(-45)"></rect></g></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t2a291cfa879149f8b331de9db4b77dbc"><g class="toyplot-Series"><path d="M 637.4327621504893 129.02379784411391 L 637.4327621504893 110.9314899812142" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:3.0"></path></g></g><g class="toyplot-mark-Point" id="tf9197f6ed4434cb7a79d86ee305ed739"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(637.4327621504893, 120.10869065346695)"><circle r="3.5"></circle></g></g></g><g class="toyplot-mark-Point" id="tba8159f280bd4ce6bc3617338ca3f011"><g class="toyplot-Series"><g style="fill:rgb(50.2%,50.2%,50.2%);fill-opacity:1.0;opacity:1.0;stroke:rgb(50.2%,50.2%,50.2%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(647.0304568527919, 121.1768514283018)"><circle r="3.0"></circle></g></g></g><g class="toyplot-mark-Point" id="t3b1b71b871c74973ad3760112dc92f9b"><g class="toyplot-Series"><g style="fill:rgb(0%,0%,0%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,0%,0%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(627.8350674481869, 126.2962522116682)"><rect x="-3.0" y="-3.0" width="6.0" height="6.0" transform="rotate(-45)"></rect></g></g></g></g><g class="toyplot-coordinates-Axis" id="td84610795d2145c78202c8ce29b88cdb" transform="translate(65.0,225.0)translate(0,10.0)"><line x1="2.9695431472081224" y1="0" x2="582.0304568527919" y2="0" style=""></line><g><g transform="translate(12.567237849510615,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">r0</text></g><g transform="translate(92.54802703536473,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">r1</text></g><g transform="translate(172.52881622121882,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">r2</text></g><g transform="translate(252.50960540707294,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">r3</text></g><g transform="translate(332.49039459292703,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">r4</text></g><g transform="translate(412.47118377878115,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">r5</text></g><g transform="translate(492.4519729646352,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">r6</text></g><g transform="translate(572.4327621504893,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">r7</text></g></g><g transform="translate(292.5,22)"><text x="-22.680000000000003" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Species</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t50acf7e92c83454d90355b6cb3945e0a" transform="translate(65.0,225.0)rotate(-90.0)translate(0,-10.0)"><line x1="0" y1="0" x2="177.04350875061755" y2="0" style=""></line><g><g transform="translate(13.097721264865097,-6)rotate(90)"><text x="-5.56" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(57.32329094864882,-6)rotate(90)"><text x="-5.56" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(101.54886063243255,-6)rotate(90)"><text x="-5.56" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(145.7744303162163,-6)rotate(90)"><text x="-5.56" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">6</text></g><g transform="translate(190.0,-6)rotate(90)"><text x="-5.56" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">7</text></g></g><g transform="translate(95.0,-22)"><text x="-40.68" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">TF expression</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "tc45563511832493ea902374c7431c826";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "tc189322cffb944d891674aff609e4a99";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t76e19c832fa644fda021040aa79492a2","data","plot data",["x", "y0"],[[0.0, 0.0], [5.361467271697526, 5.765388451946322]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t8e2b2c54ce48450584318ecdcc850384","data","point",["x", "y0"],[[0.0], [5.5616239183490865]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t5a686756211d481b90aca633f60e8a24","data","point",["x", "y0"],[[0.12], [5.573308829764454]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t161d69a5bb404a1a80613176577a04c0","data","point",["x", "y0"],[[-0.12], [5.6860697970007195]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tc99d7d3770d04f77b76614e0a32d3447","data","plot data",["x", "y0"],[[1.0, 1.0], [5.196894117473951, 5.619063696077194]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t0409fbec38af475193507c31d0d4c6ab","data","point",["x", "y0"],[[1.0], [5.405728447111135]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"te41ef7ab6ac34f41bbee382a7a2c73ba","data","point",["x", "y0"],[[1.12], [5.462666955824443]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tdbc11eb7556b42089458316bde802395","data","point",["x", "y0"],[[0.88], [5.283829943767615]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tf32b340c153e4d5cba0387dad67c3003","data","plot data",["x", "y0"],[[2.0, 2.0], [5.997767720706462, 6.4157218312582165]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tf634a93f6cd64083915aaaa780579963","data","point",["x", "y0"],[[2.0], [6.213081272128979]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"ta86297ac3b774b8682aeff9b0c7655b1","data","point",["x", "y0"],[[2.12], [6.2634663282267695]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t5daaa6bc79c448d0afd24d263ccca297","data","point",["x", "y0"],[[1.88], [6.449227553990077]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t9e3a46b8e9954b0fa1513d3f393ed60c","data","plot data",["x", "y0"],[[3.0, 3.0], [6.286868953127284, 6.7070361932695866]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tc887ee6b5e0a4636b1804e95cbca7135","data","point",["x", "y0"],[[3.0], [6.493588686839011]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t6cd06b6b18f3465d9b52ec040a0391ca","data","point",["x", "y0"],[[3.12], [6.44929905857606]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t295b732d430b4be58492e15f73349baf","data","point",["x", "y0"],[[2.88], [6.487508158449097]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t36f7af8aad994d3fa3a0c7256cbe9ba5","data","plot data",["x", "y0"],[[4.0, 4.0], [3.9623800073947915, 4.3944400207411105]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tf41acac9ad60461bbc431d548cd80369","data","point",["x", "y0"],[[4.0], [4.176527207815999]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"td7e26b79628b433caa5b4512888dd361","data","point",["x", "y0"],[[4.12], [4.217563539289142]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tf06f214b699b4f7eab81b06fedf640b6","data","point",["x", "y0"],[[3.88], [4.354859287560016]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t88cc164c502d4128b7d91022276cadae","data","plot data",["x", "y0"],[[5.0, 5.0], [3.4960712860205496, 3.9077078960237546]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t801580d2c9bb4a57b680edb1f4433357","data","point",["x", "y0"],[[5.0], [3.701663472179629]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t57674a9f0b824f588d32200166c0cfc7","data","point",["x", "y0"],[[5.12], [3.6529513981761426]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"ted5caf7ac92b4ee6b485440f6a58f023","data","point",["x", "y0"],[[4.88], [3.6781683562393535]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t656639c9f6f94fe7ad831c461188f1e3","data","plot data",["x", "y0"],[[6.0, 6.0], [2.7038427914323133, 3.11338541914991]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tee7479b741ad4f99ad4d15c41ddd3196","data","point",["x", "y0"],[[6.0], [2.911373770035063]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tbe823b88f6a34e08b4339be19bf104b8","data","point",["x", "y0"],[[6.12], [2.874549308829353]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t2d339e513fbd490591fa9fcde853eff9","data","point",["x", "y0"],[[5.88], [2.8474043787426955]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t2a291cfa879149f8b331de9db4b77dbc","data","plot data",["x", "y0"],[[7.0, 7.0], [4.873994647974206, 5.283086220841692]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tf9197f6ed4434cb7a79d86ee305ed739","data","point",["x", "y0"],[[7.0], [5.075577290196582]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tba8159f280bd4ce6bc3617338ca3f011","data","point",["x", "y0"],[[7.12], [5.0514247290770244]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t3b1b71b871c74973ad3760112dc92f9b","data","point",["x", "y0"],[[6.88], [4.935668147082253]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"td84610795d2145c78202c8ce29b88cdb",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 7.157128205128205, "min": -0.15712820512820513}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 585.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t50acf7e92c83454d90355b6cb3945e0a",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 7.0, "min": 2.7038427914323133}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 190.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



Teal shows inferred population TF means and intervals, gray the three-plant sample mean, and black the generating mean. Conditioning on the jointly modeled pigments can also inform the latent TF mean; this is model-based information, not a new measurement of expression. Inspect `latent_diagnostics` for these derived quantities.


```python
new_buds = fit.plant_predictive("LCMS", n=100, seed=81043)
new_buds.iloc[:4, :4]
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
      <th>species</th>
      <th colspan="2" halign="left">r0</th>
      <th colspan="2" halign="left">r1</th>
    </tr>
    <tr>
      <th>trait</th>
      <th>log_anthocyanin</th>
      <th>log_carotenoid</th>
      <th>log_anthocyanin</th>
      <th>log_carotenoid</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>2.244392</td>
      <td>0.859233</td>
      <td>1.500861</td>
      <td>1.261848</td>
    </tr>
    <tr>
      <th>1</th>
      <td>2.298196</td>
      <td>1.117696</td>
      <td>1.403426</td>
      <td>1.136881</td>
    </tr>
    <tr>
      <th>2</th>
      <td>2.182912</td>
      <td>1.154553</td>
      <td>1.388006</td>
      <td>1.181350</td>
    </tr>
    <tr>
      <th>3</th>
      <td>2.169917</td>
      <td>1.414110</td>
      <td>1.598539</td>
      <td>1.067101</td>
    </tr>
  </tbody>
</table>
</div>



For a withheld species with known placement, omit all its observations before fitting but retain its tip in the tree and any fixed covariates. `population_draws()` then uses training-to-test phylogenetic covariance when conditioning its latent state. Do not use the withheld species to choose scaling or module weights. Posterior predictions at tips whose observations were fitted are not cross-validation.

## Summary measurements and sensitivity

If only mean estimates and supplied error covariances are available, pass the same assay-table schema with one row per species mean and `error_cov[assay][sample]` as a labeled covariance DataFrame. The covariance describes uncertainty in that supplied mean, in squared/cross-trait units. The model still integrates uncertain predictors, but treats the supplied covariance as known and does not infer additional plant variation. `plant_predictive()` is therefore unavailable for this route. Three-plant sample variances should not be treated as exact without checking this approximation.

For the replicate fit, sensitivity checks should change the fixed log-SD pooling width (including zero), coefficient/variance prior scales, and fixed predictor lambda. Refit with measured nuisance covariates through `covariates` and a RHS `formula` when justified. To adjust for uncertain leaf expression, give the leaf assay its own table and trait name (for example, `tf_leaf`), add that name to `predictors` and `standardization`, and declare it in `assay_spec`. The leaf and flower specimens remain independent. Fixed covariates affect the response mean; the predictor process retains a constant mean.

Latent predictors remain affine; nonlinear transformations or interactions involving uncertain predictors are not silently supported. For gene modules, keep externally chosen weights fixed or explicitly propagate their estimation uncertainty in a larger model.

## Validation and scope

Independent tests compare the marginalized likelihood with a raw-specimen Gaussian calculation, check all parameter gradients and correlation/scale Jacobians, and verify summary-mean reduction when variances are known. Conditional population sampling is checked against Gaussian conditioning; the small-predictor-error limit agrees with fixed-predictor regression. Tests also cover assay IDs, missing values, tree units, transformed output units, and incomplete-chain handling.

An independent scalar quadrature reference and simulation studies are recorded in the [hierarchical validation report](https://github.com/eaton-lab/toytree/blob/master/validation/pcm_inference/pgls_hierarchical/README.md). The known-covariance study completed 200 datasets and passed its prespecified rank check, with 95% and 92% coefficient-interval coverage; 114/200 short fits passed every strict diagnostic gate. A 24-dataset replicate-variance recovery pilot completed without divergences but did not pass all short-chain gates and showed 91.7%/87.5% coverage. These are distinct checks, not a general calibration guarantee for the replicate model. This initial implementation should not be described as a general repair for small-sample PGLS undercoverage. The full partial-pooling model, missing-assay mechanisms, and predictor-prior misspecification need broader confirmation before confirmatory biological use.

## References

- Ives, Midford, and Garland (2007), [Within-species variation and measurement error in phylogenetic comparative methods](https://doi.org/10.1080/10635150701313830).
- PyTorch, [probability distributions and correlation transforms](https://docs.pytorch.org/docs/stable/distributions.html), for the implemented LKJ and transformation conventions.
- Pyro, [NUTS implementation](https://docs.pyro.ai/en/stable/_modules/pyro/infer/mcmc/nuts.html), for the sampling backend.
