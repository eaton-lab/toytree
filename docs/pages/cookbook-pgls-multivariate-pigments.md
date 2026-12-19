<div class="nb-md-page-hook" aria-hidden="true"></div>

# Multivariate PGLS: modeling correlated traits

Multivariate phylogenetic generalized least squares (PGLS) asks how one or more predictors relate to **several continuous response traits measured across species**. It accounts for two kinds of dependence: related species may have similar residuals because of shared ancestry, and different response traits may remain correlated after accounting for the predictors. Examples include several morphological measurements, physiological traits, or gene-expression pathway scores.

The model estimates a separate set of regression coefficients for each response, together with the residual covariance between responses. It supports joint questions such as “Is this predictor associated with any of these traits?” as well as estimates of the direction and magnitude of each association. In this implementation, all responses share the same predictor design and phylogenetic covariance structure. The [standard PGLS tutorial](pgls.md) introduces the corresponding single-response model.

Here we demonstrate `pgls_multivariate()` with **simulated flower data from 40 species**. Our predictor is a transcription factor's expression, and our first two responses are anthocyanin and carotenoid pathway expression scores. We ask whether the TF is associated with changes in either pathway and whether the estimated slopes have opposing signs. We then apply the same method to pigment abundance. The example illustrates coefficient estimation, a joint bootstrap test, and alternative treatments of covariance and response uncertainty.

We begin with known generating species-level values to isolate the regression problem. The simulator also produces noisy replicate observations for visualizing the sampling design. The [hierarchical PGLS Cookbook](cookbook-pgls-replicate-uncertainty.md) models uncertain population means from those replicates.


```python
import numpy as np
import pandas as pd
import toyplot
import toytree

from toytree.pcm.examples.flower_pigments import simulate_flower_pigments
```

## Input data (simulated)

`simulate_flower_pigments()` is an example-specific generator that returns a **tree, species-level traits, replicate observations, and generating parameters** in a `FlowerPigmentExample` object. It uses the general `simulate_pgls_multivariate()` simulator to draw Gaussian response data under a multivariate PGLS model at each stage of a biological sequence:

**TF expression → pathway expression scores → log pigment abundance → color summaries.**

The function first creates a random ultrametric tree (40 tips by default) and a phylogenetically structured TF predictor. It adds six separated branch shifts to TF expression, producing repeated contrasts across the tree. Shift locations depend on tree topology, not on fitted associations. Conditional on this predictor, it generates the two pathway scores jointly. With `mechanism="reciprocal"`, the TF slopes are +0.9 and −0.8; residuals have phylogenetic lambda 0.7 and a covariance between the two pathways. Subsequent multivariate Gaussian regressions generate pigments from pathway scores and color summaries from pigments, each with additional phylogenetically structured residual variation.

It then adds specimen-level variation to create three independent plants per species and tissue for RNA, plus three independent specimens per species for each of chemistry and images. Structural-gene expression varies around the pathway scores. These observation tables are a sampling layer around the population model; their errors are not incorporated automatically by fitting PGLS to species averages. The color summaries are numerical stand-ins for image-derived measurements, not simulated photographs.

The returned object's attributes are:

| Attribute | Contents |
| --- | --- |
| `tree` | A `ToyTree` with tip labels matching species identifiers in the tables |
| `population` | A DataFrame of generating species-level TF expression, pathway scores, log pigments, and color summaries, including extra candidate predictors |
| `rna` | A DataFrame of flower and leaf specimens, with 18 gene-expression columns and species, plant, and tissue identifiers |
| `chemistry` | A DataFrame of independent whole-bud specimens with two log pigment measurements |
| `images` | A DataFrame of independent specimens with two numerical color summaries |
| `annotation` | A DataFrame identifying structural genes, TFs, and pathway membership |
| `truth` | A dictionary containing generating coefficients, pathway residual covariance, lambda, shift locations, and other simulation metadata |

`ntips` and `nrep` control the species and replicate counts; `seed` makes the simulation reproducible. Other `mechanism` settings generate shared positive pathway effects (`"shared"`), no TF effects (`"null"`), or effects that switch above a TF cutoff (`"threshold"`). We use the reciprocal linear case throughout this tutorial. The call below creates the entire example; the following assignments extract its tree and population traits for analysis.


```python
example = simulate_flower_pigments(mechanism="reciprocal", seed=81031)
tree = example.tree
population = example.population
responses = ["anthocyanin_module", "carotenoid_module"]

# Observed replicates are kept separately from population truth.
sampling = pd.DataFrame({
    "assay": ["RNA", "LC-MS", "image"],
    "specimens": [len(example.rna), len(example.chemistry), len(example.images)],
})
```


```python
sampling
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
      <th>assay</th>
      <th>specimens</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>RNA</td>
      <td>240</td>
    </tr>
    <tr>
      <th>1</th>
      <td>LC-MS</td>
      <td>120</td>
    </tr>
    <tr>
      <th>2</th>
      <td>image</td>
      <td>120</td>
    </tr>
  </tbody>
</table>
</div>



The RNA table has **240 rows**, one per specimen: 40 species × two tissues × three independent plants. Its **18 gene columns** contain continuous quantitative expression measurements, with species, plant, and tissue recorded in separate columns. Each gene represents a comparable gene identity across species in this simplified example.

| Gene group | Columns | Number |
| --- | --- | ---: |
| Anthocyanin structural genes | `anthocyanin_0`–`anthocyanin_5` | 6 |
| Carotenoid structural genes | `carotenoid_0`–`carotenoid_5` | 6 |
| Candidate TF with a generating effect | `tf_candidate` | 1 |
| TF correlated with the candidate, without a direct generating effect | `tf_decoy` | 1 |
| TFs without generating effects | `tf_null_0`–`tf_null_3` | 4 |

The values are **synthetic normalized log expression**, not raw read counts or TPM. Each structural gene varies around its pathway's shared expression state, with additional plant and gene measurement variation. This creates correlated expression among pathway genes. TFs are represented by the same kind of quantitative expression character, rather than presence/absence labels. `example.annotation` records gene roles and pathway membership.

The two `population` module columns are **latent pathway expression scores used to generate the genes**; they are not individual genes or module scores estimated from the observed RNA table. The first regression uses these known scores and the centered population TF predictor `tf_flower` to demonstrate the method without predictor measurement error. An empirical workflow would construct or infer pathway scores from annotated genes and propagate their uncertainty. `tf_candidate` in the specimen table includes an expression baseline and plant-level noise around that population predictor.

Chemistry supplies two log pigment abundances per whole colored bud. The image table supplies two numerical color summaries, `color_a` and `color_b`, per independent specimen. These are illustrative color-like coordinates, not actual photographs or calibrated CIELAB measurements. Each assay has its own plant identifiers; matching species rows across assays does not create matched individual plants.

In the generating model, the candidate TF has effects **+0.9** on the anthocyanin module and **−0.8** on the carotenoid module. Color dominance is an outcome to explain, rather than a binary variable imposed on the analysis.

### View the measured traits across species

The tree below displays **observed species means**, averaging the three independent specimens within each tissue or assay. It includes flower and leaf expression of the candidate TF, a null TF, two structural genes per pathway, both pigments, and both color summaries. The sampled genes illustrate the data; all 18 genes remain available in `example.rna`.

Each column is standardized across species for display: blue indicates a value below that column's mean, and red a value above it. Thus the figure compares patterns across different units; its colors are not flower colors and do not compare absolute abundance between genes or pigment classes. Replicate uncertainty is not shown by these tiles. The regressions below still use the separately stored population truth.


```python
# Summarize each assay separately, then align species means by name.
flower_means = example.rna.query("tissue == 'flower'").groupby("species").mean(numeric_only=True)
leaf_means = example.rna.query("tissue == 'leaf'").groupby("species").mean(numeric_only=True)
pigment_means = example.chemistry.groupby("species").mean(numeric_only=True)
color_means = example.images.groupby("species").mean(numeric_only=True)

observed_means = pd.DataFrame({
    "TF flower": flower_means.tf_candidate,
    "TF leaf": leaf_means.tf_candidate,
    "Null TF": flower_means.tf_null_0,
    "A gene 1": flower_means.anthocyanin_0,
    "A gene 2": flower_means.anthocyanin_1,
    "C gene 1": flower_means.carotenoid_0,
    "C gene 2": flower_means.carotenoid_1,
    "A pigment": pigment_means.log_anthocyanin,
    "C pigment": pigment_means.log_carotenoid,
    "Color a": color_means.color_a,
    "Color b": color_means.color_b,
}).loc[tree.get_tip_labels()]

# Standardize columns only for the shared display scale.
observed_z = (observed_means - observed_means.mean()) / observed_means.std()
color_limit = float(np.ceil(observed_z.abs().to_numpy().max()))
plot_tree = tree.copy()
for trait in observed_z:
    plot_tree = plot_tree.set_node_data(trait, observed_z[trait].to_dict())
```


```python
tree_canvas, tree_axes, tree_mark = plot_tree.draw(
    width=760, height=800, tip_labels_style={"font-size": 11},
)

# Leave gaps between TFs, structural genes, pigments, and color summaries.
for idx, trait in enumerate(observed_z):
    group_gap = 10 * sum(idx >= boundary for boundary in [3, 7, 9])
    plot_tree.annotate.add_tip_tiles(
        tree_axes, color=(trait, "BlueRed", -color_limit, color_limit),
        depth=22, offset=40 + 25 * idx + group_gap, label=trait,
        label_style={"font-size": 11},
        style={"stroke": "#666666", "stroke-width": 0.4},
    )
plot_tree.annotate.add_color_scale(
    tree_axes, -color_limit, color_limit, colormap="BlueRed",
    side="height+", length=180, gap=22,
    label="Within-column SD from species mean",
    ticks=[-color_limit, 0, color_limit],
);
```


<div class="toyplot" id="t65309a3d74c74d03ae5953757e253333" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="760.0px" height="800.0px" viewBox="0 0 760.0 800.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t1e970e7c8f9a497e96ceaa0bbdae58df"><defs><linearGradient x1="0%" y1="0%" x2="100%" y2="0%" id="ted0acc6f61f8476a83ff62fec32a7ab2-gradient-0"><stop offset="0.0%" stop-color="rgb(2.0%,18.8%,38.0%)" stop-opacity="1.0"></stop><stop offset="0.39215686274509803%" stop-color="rgb(2.4%,19.7%,39.2%)" stop-opacity="1.0"></stop><stop offset="0.7843137254901961%" stop-color="rgb(2.8%,20.5%,40.3%)" stop-opacity="1.0"></stop><stop offset="1.1764705882352942%" stop-color="rgb(3.3%,21.3%,41.5%)" stop-opacity="1.0"></stop><stop offset="1.5686274509803921%" stop-color="rgb(3.7%,22.1%,42.7%)" stop-opacity="1.0"></stop><stop offset="1.9607843137254901%" stop-color="rgb(4.1%,23.0%,43.8%)" stop-opacity="1.0"></stop><stop offset="2.3529411764705883%" stop-color="rgb(4.5%,23.8%,45.0%)" stop-opacity="1.0"></stop><stop offset="2.7450980392156863%" stop-color="rgb(5.0%,24.6%,46.1%)" stop-opacity="1.0"></stop><stop offset="3.1372549019607843%" stop-color="rgb(5.4%,25.5%,47.3%)" stop-opacity="1.0"></stop><stop offset="3.5294117647058822%" stop-color="rgb(5.8%,26.3%,48.4%)" stop-opacity="1.0"></stop><stop offset="3.9215686274509802%" stop-color="rgb(6.3%,27.1%,49.6%)" stop-opacity="1.0"></stop><stop offset="4.313725490196078%" stop-color="rgb(6.7%,28.0%,50.7%)" stop-opacity="1.0"></stop><stop offset="4.705882352941177%" stop-color="rgb(7.1%,28.8%,51.9%)" stop-opacity="1.0"></stop><stop offset="5.098039215686274%" stop-color="rgb(7.6%,29.6%,53.0%)" stop-opacity="1.0"></stop><stop offset="5.490196078431373%" stop-color="rgb(8.0%,30.4%,54.2%)" stop-opacity="1.0"></stop><stop offset="5.88235294117647%" stop-color="rgb(8.4%,31.3%,55.3%)" stop-opacity="1.0"></stop><stop offset="6.2745098039215685%" stop-color="rgb(8.9%,32.1%,56.5%)" stop-opacity="1.0"></stop><stop offset="6.666666666666667%" stop-color="rgb(9.3%,32.9%,57.6%)" stop-opacity="1.0"></stop><stop offset="7.0588235294117645%" stop-color="rgb(9.7%,33.8%,58.8%)" stop-opacity="1.0"></stop><stop offset="7.450980392156863%" stop-color="rgb(10.1%,34.6%,60.0%)" stop-opacity="1.0"></stop><stop offset="7.8431372549019605%" stop-color="rgb(10.6%,35.4%,61.1%)" stop-opacity="1.0"></stop><stop offset="8.235294117647058%" stop-color="rgb(11.0%,36.3%,62.3%)" stop-opacity="1.0"></stop><stop offset="8.627450980392156%" stop-color="rgb(11.4%,37.1%,63.4%)" stop-opacity="1.0"></stop><stop offset="9.019607843137255%" stop-color="rgb(11.9%,37.9%,64.6%)" stop-opacity="1.0"></stop><stop offset="9.411764705882353%" stop-color="rgb(12.3%,38.8%,65.7%)" stop-opacity="1.0"></stop><stop offset="9.803921568627452%" stop-color="rgb(12.7%,39.6%,66.9%)" stop-opacity="1.0"></stop><stop offset="10.196078431372548%" stop-color="rgb(13.2%,40.3%,67.6%)" stop-opacity="1.0"></stop><stop offset="10.588235294117647%" stop-color="rgb(13.7%,41.0%,68.0%)" stop-opacity="1.0"></stop><stop offset="10.980392156862745%" stop-color="rgb(14.2%,41.7%,68.3%)" stop-opacity="1.0"></stop><stop offset="11.372549019607844%" stop-color="rgb(14.8%,42.4%,68.7%)" stop-opacity="1.0"></stop><stop offset="11.76470588235294%" stop-color="rgb(15.3%,43.1%,69.0%)" stop-opacity="1.0"></stop><stop offset="12.156862745098039%" stop-color="rgb(15.8%,43.8%,69.4%)" stop-opacity="1.0"></stop><stop offset="12.549019607843137%" stop-color="rgb(16.3%,44.5%,69.8%)" stop-opacity="1.0"></stop><stop offset="12.941176470588236%" stop-color="rgb(16.9%,45.2%,70.1%)" stop-opacity="1.0"></stop><stop offset="13.333333333333334%" stop-color="rgb(17.4%,45.9%,70.5%)" stop-opacity="1.0"></stop><stop offset="13.72549019607843%" stop-color="rgb(17.9%,46.6%,70.8%)" stop-opacity="1.0"></stop><stop offset="14.117647058823529%" stop-color="rgb(18.4%,47.3%,71.2%)" stop-opacity="1.0"></stop><stop offset="14.509803921568627%" stop-color="rgb(19.0%,48.0%,71.5%)" stop-opacity="1.0"></stop><stop offset="14.901960784313726%" stop-color="rgb(19.5%,48.7%,71.9%)" stop-opacity="1.0"></stop><stop offset="15.294117647058822%" stop-color="rgb(20.0%,49.3%,72.2%)" stop-opacity="1.0"></stop><stop offset="15.686274509803921%" stop-color="rgb(20.5%,50.0%,72.6%)" stop-opacity="1.0"></stop><stop offset="16.07843137254902%" stop-color="rgb(21.0%,50.7%,72.9%)" stop-opacity="1.0"></stop><stop offset="16.470588235294116%" stop-color="rgb(21.6%,51.4%,73.3%)" stop-opacity="1.0"></stop><stop offset="16.862745098039216%" stop-color="rgb(22.1%,52.1%,73.6%)" stop-opacity="1.0"></stop><stop offset="17.254901960784313%" stop-color="rgb(22.6%,52.8%,74.0%)" stop-opacity="1.0"></stop><stop offset="17.647058823529413%" stop-color="rgb(23.1%,53.5%,74.3%)" stop-opacity="1.0"></stop><stop offset="18.03921568627451%" stop-color="rgb(23.7%,54.2%,74.7%)" stop-opacity="1.0"></stop><stop offset="18.431372549019606%" stop-color="rgb(24.2%,54.9%,75.1%)" stop-opacity="1.0"></stop><stop offset="18.823529411764707%" stop-color="rgb(24.7%,55.6%,75.4%)" stop-opacity="1.0"></stop><stop offset="19.215686274509803%" stop-color="rgb(25.2%,56.3%,75.8%)" stop-opacity="1.0"></stop><stop offset="19.607843137254903%" stop-color="rgb(25.8%,57.0%,76.1%)" stop-opacity="1.0"></stop><stop offset="20.0%" stop-color="rgb(26.3%,57.6%,76.5%)" stop-opacity="1.0"></stop><stop offset="20.392156862745097%" stop-color="rgb(27.5%,58.4%,76.9%)" stop-opacity="1.0"></stop><stop offset="20.784313725490197%" stop-color="rgb(28.7%,59.2%,77.3%)" stop-opacity="1.0"></stop><stop offset="21.176470588235293%" stop-color="rgb(29.9%,60.0%,77.7%)" stop-opacity="1.0"></stop><stop offset="21.56862745098039%" stop-color="rgb(31.1%,60.7%,78.1%)" stop-opacity="1.0"></stop><stop offset="21.96078431372549%" stop-color="rgb(32.3%,61.5%,78.5%)" stop-opacity="1.0"></stop><stop offset="22.352941176470587%" stop-color="rgb(33.6%,62.3%,79.0%)" stop-opacity="1.0"></stop><stop offset="22.745098039215687%" stop-color="rgb(34.8%,63.0%,79.4%)" stop-opacity="1.0"></stop><stop offset="23.137254901960784%" stop-color="rgb(36.0%,63.8%,79.8%)" stop-opacity="1.0"></stop><stop offset="23.52941176470588%" stop-color="rgb(37.2%,64.6%,80.2%)" stop-opacity="1.0"></stop><stop offset="23.92156862745098%" stop-color="rgb(38.4%,65.3%,80.6%)" stop-opacity="1.0"></stop><stop offset="24.313725490196077%" stop-color="rgb(39.6%,66.1%,81.0%)" stop-opacity="1.0"></stop><stop offset="24.705882352941178%" stop-color="rgb(40.9%,66.9%,81.5%)" stop-opacity="1.0"></stop><stop offset="25.098039215686274%" stop-color="rgb(42.1%,67.6%,81.9%)" stop-opacity="1.0"></stop><stop offset="25.49019607843137%" stop-color="rgb(43.3%,68.4%,82.3%)" stop-opacity="1.0"></stop><stop offset="25.88235294117647%" stop-color="rgb(44.5%,69.2%,82.7%)" stop-opacity="1.0"></stop><stop offset="26.274509803921568%" stop-color="rgb(45.7%,70.0%,83.1%)" stop-opacity="1.0"></stop><stop offset="26.666666666666668%" stop-color="rgb(46.9%,70.7%,83.5%)" stop-opacity="1.0"></stop><stop offset="27.058823529411764%" stop-color="rgb(48.1%,71.5%,83.9%)" stop-opacity="1.0"></stop><stop offset="27.45098039215686%" stop-color="rgb(49.4%,72.3%,84.4%)" stop-opacity="1.0"></stop><stop offset="27.84313725490196%" stop-color="rgb(50.6%,73.0%,84.8%)" stop-opacity="1.0"></stop><stop offset="28.235294117647058%" stop-color="rgb(51.8%,73.8%,85.2%)" stop-opacity="1.0"></stop><stop offset="28.627450980392158%" stop-color="rgb(53.0%,74.6%,85.6%)" stop-opacity="1.0"></stop><stop offset="29.019607843137255%" stop-color="rgb(54.2%,75.3%,86.0%)" stop-opacity="1.0"></stop><stop offset="29.41176470588235%" stop-color="rgb(55.4%,76.1%,86.4%)" stop-opacity="1.0"></stop><stop offset="29.80392156862745%" stop-color="rgb(56.6%,76.9%,86.9%)" stop-opacity="1.0"></stop><stop offset="30.19607843137255%" stop-color="rgb(57.7%,77.5%,87.2%)" stop-opacity="1.0"></stop><stop offset="30.588235294117645%" stop-color="rgb(58.7%,78.0%,87.5%)" stop-opacity="1.0"></stop><stop offset="30.980392156862745%" stop-color="rgb(59.7%,78.5%,87.8%)" stop-opacity="1.0"></stop><stop offset="31.372549019607842%" stop-color="rgb(60.6%,79.0%,88.0%)" stop-opacity="1.0"></stop><stop offset="31.764705882352942%" stop-color="rgb(61.6%,79.5%,88.3%)" stop-opacity="1.0"></stop><stop offset="32.15686274509804%" stop-color="rgb(62.6%,80.0%,88.6%)" stop-opacity="1.0"></stop><stop offset="32.549019607843135%" stop-color="rgb(63.6%,80.5%,88.9%)" stop-opacity="1.0"></stop><stop offset="32.94117647058823%" stop-color="rgb(64.5%,80.9%,89.1%)" stop-opacity="1.0"></stop><stop offset="33.333333333333336%" stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0"></stop><stop offset="33.72549019607843%" stop-color="rgb(66.5%,81.9%,89.7%)" stop-opacity="1.0"></stop><stop offset="34.11764705882353%" stop-color="rgb(67.4%,82.4%,90.0%)" stop-opacity="1.0"></stop><stop offset="34.509803921568626%" stop-color="rgb(68.4%,82.9%,90.2%)" stop-opacity="1.0"></stop><stop offset="34.90196078431372%" stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0"></stop><stop offset="35.294117647058826%" stop-color="rgb(70.3%,83.9%,90.8%)" stop-opacity="1.0"></stop><stop offset="35.68627450980392%" stop-color="rgb(71.3%,84.4%,91.1%)" stop-opacity="1.0"></stop><stop offset="36.07843137254902%" stop-color="rgb(72.3%,84.9%,91.3%)" stop-opacity="1.0"></stop><stop offset="36.470588235294116%" stop-color="rgb(73.2%,85.4%,91.6%)" stop-opacity="1.0"></stop><stop offset="36.86274509803921%" stop-color="rgb(74.2%,85.9%,91.9%)" stop-opacity="1.0"></stop><stop offset="37.254901960784316%" stop-color="rgb(75.2%,86.4%,92.2%)" stop-opacity="1.0"></stop><stop offset="37.64705882352941%" stop-color="rgb(76.1%,86.9%,92.5%)" stop-opacity="1.0"></stop><stop offset="38.03921568627451%" stop-color="rgb(77.1%,87.3%,92.7%)" stop-opacity="1.0"></stop><stop offset="38.431372549019606%" stop-color="rgb(78.1%,87.8%,93.0%)" stop-opacity="1.0"></stop><stop offset="38.8235294117647%" stop-color="rgb(79.1%,88.3%,93.3%)" stop-opacity="1.0"></stop><stop offset="39.21568627450981%" stop-color="rgb(80.0%,88.8%,93.6%)" stop-opacity="1.0"></stop><stop offset="39.6078431372549%" stop-color="rgb(81.0%,89.3%,93.8%)" stop-opacity="1.0"></stop><stop offset="40.0%" stop-color="rgb(82.0%,89.8%,94.1%)" stop-opacity="1.0"></stop><stop offset="40.3921568627451%" stop-color="rgb(82.5%,90.1%,94.2%)" stop-opacity="1.0"></stop><stop offset="40.78431372549019%" stop-color="rgb(83.1%,90.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="41.1764705882353%" stop-color="rgb(83.7%,90.6%,94.4%)" stop-opacity="1.0"></stop><stop offset="41.568627450980394%" stop-color="rgb(84.3%,90.9%,94.5%)" stop-opacity="1.0"></stop><stop offset="41.96078431372549%" stop-color="rgb(84.9%,91.2%,94.7%)" stop-opacity="1.0"></stop><stop offset="42.35294117647059%" stop-color="rgb(85.5%,91.5%,94.8%)" stop-opacity="1.0"></stop><stop offset="42.745098039215684%" stop-color="rgb(86.1%,91.7%,94.9%)" stop-opacity="1.0"></stop><stop offset="43.13725490196078%" stop-color="rgb(86.6%,92.0%,95.0%)" stop-opacity="1.0"></stop><stop offset="43.529411764705884%" stop-color="rgb(87.2%,92.3%,95.1%)" stop-opacity="1.0"></stop><stop offset="43.92156862745098%" stop-color="rgb(87.8%,92.6%,95.2%)" stop-opacity="1.0"></stop><stop offset="44.31372549019608%" stop-color="rgb(88.4%,92.8%,95.3%)" stop-opacity="1.0"></stop><stop offset="44.705882352941174%" stop-color="rgb(89.0%,93.1%,95.4%)" stop-opacity="1.0"></stop><stop offset="45.09803921568627%" stop-color="rgb(89.6%,93.4%,95.5%)" stop-opacity="1.0"></stop><stop offset="45.490196078431374%" stop-color="rgb(90.1%,93.7%,95.6%)" stop-opacity="1.0"></stop><stop offset="45.88235294117647%" stop-color="rgb(90.7%,94.0%,95.7%)" stop-opacity="1.0"></stop><stop offset="46.27450980392157%" stop-color="rgb(91.3%,94.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="46.666666666666664%" stop-color="rgb(91.9%,94.5%,95.9%)" stop-opacity="1.0"></stop><stop offset="47.05882352941176%" stop-color="rgb(92.5%,94.8%,96.1%)" stop-opacity="1.0"></stop><stop offset="47.450980392156865%" stop-color="rgb(93.1%,95.1%,96.2%)" stop-opacity="1.0"></stop><stop offset="47.84313725490196%" stop-color="rgb(93.6%,95.3%,96.3%)" stop-opacity="1.0"></stop><stop offset="48.23529411764706%" stop-color="rgb(94.2%,95.6%,96.4%)" stop-opacity="1.0"></stop><stop offset="48.627450980392155%" stop-color="rgb(94.8%,95.9%,96.5%)" stop-opacity="1.0"></stop><stop offset="49.01960784313725%" stop-color="rgb(95.4%,96.2%,96.6%)" stop-opacity="1.0"></stop><stop offset="49.411764705882355%" stop-color="rgb(96.0%,96.4%,96.7%)" stop-opacity="1.0"></stop><stop offset="49.80392156862745%" stop-color="rgb(96.6%,96.7%,96.8%)" stop-opacity="1.0"></stop><stop offset="50.19607843137255%" stop-color="rgb(96.9%,96.6%,96.5%)" stop-opacity="1.0"></stop><stop offset="50.588235294117645%" stop-color="rgb(97.0%,96.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="50.98039215686274%" stop-color="rgb(97.1%,95.8%,95.0%)" stop-opacity="1.0"></stop><stop offset="51.372549019607845%" stop-color="rgb(97.2%,95.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="51.76470588235294%" stop-color="rgb(97.3%,94.9%,93.5%)" stop-opacity="1.0"></stop><stop offset="52.15686274509804%" stop-color="rgb(97.4%,94.5%,92.8%)" stop-opacity="1.0"></stop><stop offset="52.549019607843135%" stop-color="rgb(97.5%,94.1%,92.1%)" stop-opacity="1.0"></stop><stop offset="52.94117647058823%" stop-color="rgb(97.6%,93.6%,91.3%)" stop-opacity="1.0"></stop><stop offset="53.333333333333336%" stop-color="rgb(97.6%,93.2%,90.6%)" stop-opacity="1.0"></stop><stop offset="53.72549019607843%" stop-color="rgb(97.7%,92.8%,89.9%)" stop-opacity="1.0"></stop><stop offset="54.11764705882353%" stop-color="rgb(97.8%,92.3%,89.1%)" stop-opacity="1.0"></stop><stop offset="54.509803921568626%" stop-color="rgb(97.9%,91.9%,88.4%)" stop-opacity="1.0"></stop><stop offset="54.90196078431372%" stop-color="rgb(98.0%,91.5%,87.6%)" stop-opacity="1.0"></stop><stop offset="55.294117647058826%" stop-color="rgb(98.1%,91.0%,86.9%)" stop-opacity="1.0"></stop><stop offset="55.68627450980392%" stop-color="rgb(98.2%,90.6%,86.2%)" stop-opacity="1.0"></stop><stop offset="56.07843137254902%" stop-color="rgb(98.3%,90.2%,85.4%)" stop-opacity="1.0"></stop><stop offset="56.470588235294116%" stop-color="rgb(98.4%,89.8%,84.7%)" stop-opacity="1.0"></stop><stop offset="56.86274509803921%" stop-color="rgb(98.5%,89.3%,83.9%)" stop-opacity="1.0"></stop><stop offset="57.254901960784316%" stop-color="rgb(98.6%,88.9%,83.2%)" stop-opacity="1.0"></stop><stop offset="57.64705882352941%" stop-color="rgb(98.7%,88.5%,82.5%)" stop-opacity="1.0"></stop><stop offset="58.03921568627451%" stop-color="rgb(98.8%,88.0%,81.7%)" stop-opacity="1.0"></stop><stop offset="58.431372549019606%" stop-color="rgb(98.8%,87.6%,81.0%)" stop-opacity="1.0"></stop><stop offset="58.8235294117647%" stop-color="rgb(98.9%,87.2%,80.3%)" stop-opacity="1.0"></stop><stop offset="59.2156862745098%" stop-color="rgb(99.0%,86.7%,79.5%)" stop-opacity="1.0"></stop><stop offset="59.6078431372549%" stop-color="rgb(99.1%,86.3%,78.8%)" stop-opacity="1.0"></stop><stop offset="60.0%" stop-color="rgb(99.2%,85.9%,78.0%)" stop-opacity="1.0"></stop><stop offset="60.3921568627451%" stop-color="rgb(99.1%,85.1%,77.0%)" stop-opacity="1.0"></stop><stop offset="60.78431372549019%" stop-color="rgb(98.9%,84.2%,75.9%)" stop-opacity="1.0"></stop><stop offset="61.17647058823529%" stop-color="rgb(98.8%,83.4%,74.9%)" stop-opacity="1.0"></stop><stop offset="61.568627450980394%" stop-color="rgb(98.7%,82.6%,73.8%)" stop-opacity="1.0"></stop><stop offset="61.96078431372549%" stop-color="rgb(98.5%,81.7%,72.7%)" stop-opacity="1.0"></stop><stop offset="62.35294117647059%" stop-color="rgb(98.4%,80.9%,71.7%)" stop-opacity="1.0"></stop><stop offset="62.745098039215684%" stop-color="rgb(98.2%,80.1%,70.6%)" stop-opacity="1.0"></stop><stop offset="63.13725490196078%" stop-color="rgb(98.1%,79.2%,69.6%)" stop-opacity="1.0"></stop><stop offset="63.529411764705884%" stop-color="rgb(98.0%,78.4%,68.5%)" stop-opacity="1.0"></stop><stop offset="63.92156862745098%" stop-color="rgb(97.8%,77.6%,67.4%)" stop-opacity="1.0"></stop><stop offset="64.31372549019608%" stop-color="rgb(97.7%,76.7%,66.4%)" stop-opacity="1.0"></stop><stop offset="64.70588235294117%" stop-color="rgb(97.6%,75.9%,65.3%)" stop-opacity="1.0"></stop><stop offset="65.09803921568627%" stop-color="rgb(97.4%,75.1%,64.2%)" stop-opacity="1.0"></stop><stop offset="65.49019607843137%" stop-color="rgb(97.3%,74.3%,63.2%)" stop-opacity="1.0"></stop><stop offset="65.88235294117646%" stop-color="rgb(97.1%,73.4%,62.1%)" stop-opacity="1.0"></stop><stop offset="66.27450980392157%" stop-color="rgb(97.0%,72.6%,61.1%)" stop-opacity="1.0"></stop><stop offset="66.66666666666667%" stop-color="rgb(96.9%,71.8%,60.0%)" stop-opacity="1.0"></stop><stop offset="67.05882352941177%" stop-color="rgb(96.7%,70.9%,58.9%)" stop-opacity="1.0"></stop><stop offset="67.45098039215686%" stop-color="rgb(96.6%,70.1%,57.9%)" stop-opacity="1.0"></stop><stop offset="67.84313725490196%" stop-color="rgb(96.4%,69.3%,56.8%)" stop-opacity="1.0"></stop><stop offset="68.23529411764706%" stop-color="rgb(96.3%,68.4%,55.8%)" stop-opacity="1.0"></stop><stop offset="68.62745098039215%" stop-color="rgb(96.2%,67.6%,54.7%)" stop-opacity="1.0"></stop><stop offset="69.01960784313725%" stop-color="rgb(96.0%,66.8%,53.6%)" stop-opacity="1.0"></stop><stop offset="69.41176470588235%" stop-color="rgb(95.9%,66.0%,52.6%)" stop-opacity="1.0"></stop><stop offset="69.80392156862744%" stop-color="rgb(95.8%,65.1%,51.5%)" stop-opacity="1.0"></stop><stop offset="70.19607843137254%" stop-color="rgb(95.5%,64.2%,50.6%)" stop-opacity="1.0"></stop><stop offset="70.58823529411765%" stop-color="rgb(95.0%,63.1%,49.8%)" stop-opacity="1.0"></stop><stop offset="70.98039215686275%" stop-color="rgb(94.5%,62.1%,48.9%)" stop-opacity="1.0"></stop><stop offset="71.37254901960785%" stop-color="rgb(94.1%,61.0%,48.1%)" stop-opacity="1.0"></stop><stop offset="71.76470588235294%" stop-color="rgb(93.6%,59.9%,47.3%)" stop-opacity="1.0"></stop><stop offset="72.15686274509804%" stop-color="rgb(93.1%,58.9%,46.5%)" stop-opacity="1.0"></stop><stop offset="72.54901960784314%" stop-color="rgb(92.7%,57.8%,45.7%)" stop-opacity="1.0"></stop><stop offset="72.94117647058823%" stop-color="rgb(92.2%,56.7%,44.9%)" stop-opacity="1.0"></stop><stop offset="73.33333333333333%" stop-color="rgb(91.8%,55.7%,44.1%)" stop-opacity="1.0"></stop><stop offset="73.72549019607843%" stop-color="rgb(91.3%,54.6%,43.2%)" stop-opacity="1.0"></stop><stop offset="74.11764705882352%" stop-color="rgb(90.8%,53.6%,42.4%)" stop-opacity="1.0"></stop><stop offset="74.50980392156863%" stop-color="rgb(90.4%,52.5%,41.6%)" stop-opacity="1.0"></stop><stop offset="74.90196078431373%" stop-color="rgb(89.9%,51.4%,40.8%)" stop-opacity="1.0"></stop><stop offset="75.29411764705883%" stop-color="rgb(89.5%,50.4%,40.0%)" stop-opacity="1.0"></stop><stop offset="75.68627450980392%" stop-color="rgb(89.0%,49.3%,39.2%)" stop-opacity="1.0"></stop><stop offset="76.07843137254902%" stop-color="rgb(88.5%,48.3%,38.3%)" stop-opacity="1.0"></stop><stop offset="76.47058823529412%" stop-color="rgb(88.1%,47.2%,37.5%)" stop-opacity="1.0"></stop><stop offset="76.86274509803921%" stop-color="rgb(87.6%,46.1%,36.7%)" stop-opacity="1.0"></stop><stop offset="77.25490196078431%" stop-color="rgb(87.2%,45.1%,35.9%)" stop-opacity="1.0"></stop><stop offset="77.6470588235294%" stop-color="rgb(86.7%,44.0%,35.1%)" stop-opacity="1.0"></stop><stop offset="78.0392156862745%" stop-color="rgb(86.2%,43.0%,34.3%)" stop-opacity="1.0"></stop><stop offset="78.43137254901961%" stop-color="rgb(85.8%,41.9%,33.5%)" stop-opacity="1.0"></stop><stop offset="78.82352941176471%" stop-color="rgb(85.3%,40.8%,32.6%)" stop-opacity="1.0"></stop><stop offset="79.2156862745098%" stop-color="rgb(84.8%,39.8%,31.8%)" stop-opacity="1.0"></stop><stop offset="79.6078431372549%" stop-color="rgb(84.4%,38.7%,31.0%)" stop-opacity="1.0"></stop><stop offset="80.0%" stop-color="rgb(83.9%,37.6%,30.2%)" stop-opacity="1.0"></stop><stop offset="80.3921568627451%" stop-color="rgb(83.4%,36.5%,29.7%)" stop-opacity="1.0"></stop><stop offset="80.7843137254902%" stop-color="rgb(82.8%,35.4%,29.2%)" stop-opacity="1.0"></stop><stop offset="81.17647058823529%" stop-color="rgb(82.3%,34.3%,28.6%)" stop-opacity="1.0"></stop><stop offset="81.56862745098039%" stop-color="rgb(81.7%,33.2%,28.1%)" stop-opacity="1.0"></stop><stop offset="81.96078431372548%" stop-color="rgb(81.2%,32.1%,27.6%)" stop-opacity="1.0"></stop><stop offset="82.3529411764706%" stop-color="rgb(80.6%,31.0%,27.1%)" stop-opacity="1.0"></stop><stop offset="82.74509803921569%" stop-color="rgb(80.0%,29.9%,26.5%)" stop-opacity="1.0"></stop><stop offset="83.13725490196079%" stop-color="rgb(79.5%,28.8%,26.0%)" stop-opacity="1.0"></stop><stop offset="83.52941176470588%" stop-color="rgb(78.9%,27.7%,25.5%)" stop-opacity="1.0"></stop><stop offset="83.92156862745098%" stop-color="rgb(78.4%,26.6%,25.0%)" stop-opacity="1.0"></stop><stop offset="84.31372549019608%" stop-color="rgb(77.8%,25.5%,24.4%)" stop-opacity="1.0"></stop><stop offset="84.70588235294117%" stop-color="rgb(77.3%,24.4%,23.9%)" stop-opacity="1.0"></stop><stop offset="85.09803921568627%" stop-color="rgb(76.7%,23.3%,23.4%)" stop-opacity="1.0"></stop><stop offset="85.49019607843137%" stop-color="rgb(76.2%,22.1%,22.9%)" stop-opacity="1.0"></stop><stop offset="85.88235294117646%" stop-color="rgb(75.6%,21.0%,22.4%)" stop-opacity="1.0"></stop><stop offset="86.27450980392156%" stop-color="rgb(75.1%,19.9%,21.8%)" stop-opacity="1.0"></stop><stop offset="86.66666666666667%" stop-color="rgb(74.5%,18.8%,21.3%)" stop-opacity="1.0"></stop><stop offset="87.05882352941177%" stop-color="rgb(74.0%,17.7%,20.8%)" stop-opacity="1.0"></stop><stop offset="87.45098039215686%" stop-color="rgb(73.4%,16.6%,20.3%)" stop-opacity="1.0"></stop><stop offset="87.84313725490196%" stop-color="rgb(72.8%,15.5%,19.7%)" stop-opacity="1.0"></stop><stop offset="88.23529411764706%" stop-color="rgb(72.3%,14.4%,19.2%)" stop-opacity="1.0"></stop><stop offset="88.62745098039215%" stop-color="rgb(71.7%,13.3%,18.7%)" stop-opacity="1.0"></stop><stop offset="89.01960784313725%" stop-color="rgb(71.2%,12.2%,18.2%)" stop-opacity="1.0"></stop><stop offset="89.41176470588235%" stop-color="rgb(70.6%,11.1%,17.6%)" stop-opacity="1.0"></stop><stop offset="89.80392156862744%" stop-color="rgb(70.1%,10.0%,17.1%)" stop-opacity="1.0"></stop><stop offset="90.19607843137254%" stop-color="rgb(69.2%,9.2%,16.8%)" stop-opacity="1.0"></stop><stop offset="90.58823529411765%" stop-color="rgb(68.1%,8.9%,16.6%)" stop-opacity="1.0"></stop><stop offset="90.98039215686275%" stop-color="rgb(66.9%,8.5%,16.4%)" stop-opacity="1.0"></stop><stop offset="91.37254901960785%" stop-color="rgb(65.8%,8.1%,16.2%)" stop-opacity="1.0"></stop><stop offset="91.76470588235294%" stop-color="rgb(64.6%,7.8%,16.0%)" stop-opacity="1.0"></stop><stop offset="92.15686274509804%" stop-color="rgb(63.5%,7.4%,15.8%)" stop-opacity="1.0"></stop><stop offset="92.54901960784314%" stop-color="rgb(62.3%,7.0%,15.7%)" stop-opacity="1.0"></stop><stop offset="92.94117647058823%" stop-color="rgb(61.2%,6.6%,15.5%)" stop-opacity="1.0"></stop><stop offset="93.33333333333333%" stop-color="rgb(60.0%,6.3%,15.3%)" stop-opacity="1.0"></stop><stop offset="93.72549019607843%" stop-color="rgb(58.8%,5.9%,15.1%)" stop-opacity="1.0"></stop><stop offset="94.11764705882352%" stop-color="rgb(57.7%,5.5%,14.9%)" stop-opacity="1.0"></stop><stop offset="94.50980392156863%" stop-color="rgb(56.5%,5.2%,14.7%)" stop-opacity="1.0"></stop><stop offset="94.90196078431373%" stop-color="rgb(55.4%,4.8%,14.6%)" stop-opacity="1.0"></stop><stop offset="95.29411764705883%" stop-color="rgb(54.2%,4.4%,14.4%)" stop-opacity="1.0"></stop><stop offset="95.68627450980392%" stop-color="rgb(53.1%,4.1%,14.2%)" stop-opacity="1.0"></stop><stop offset="96.07843137254902%" stop-color="rgb(51.9%,3.7%,14.0%)" stop-opacity="1.0"></stop><stop offset="96.47058823529412%" stop-color="rgb(50.8%,3.3%,13.8%)" stop-opacity="1.0"></stop><stop offset="96.86274509803921%" stop-color="rgb(49.6%,3.0%,13.6%)" stop-opacity="1.0"></stop><stop offset="97.25490196078431%" stop-color="rgb(48.5%,2.6%,13.4%)" stop-opacity="1.0"></stop><stop offset="97.6470588235294%" stop-color="rgb(47.3%,2.2%,13.3%)" stop-opacity="1.0"></stop><stop offset="98.0392156862745%" stop-color="rgb(46.2%,1.8%,13.1%)" stop-opacity="1.0"></stop><stop offset="98.43137254901961%" stop-color="rgb(45.0%,1.5%,12.9%)" stop-opacity="1.0"></stop><stop offset="98.82352941176471%" stop-color="rgb(43.9%,1.1%,12.7%)" stop-opacity="1.0"></stop><stop offset="99.2156862745098%" stop-color="rgb(42.7%,0.7%,12.5%)" stop-opacity="1.0"></stop><stop offset="99.6078431372549%" stop-color="rgb(41.5%,0.4%,12.3%)" stop-opacity="1.0"></stop><stop offset="100.0%" stop-color="rgb(40.4%,0.0%,12.2%)" stop-opacity="1.0"></stop></linearGradient></defs><g class="toyplot-coordinates-Cartesian" id="t47f1cd2a8193457694232d96c8994f7c"><clipPath id="t5aa56abad170461c960093442009cf53"><rect x="35.0" y="35.0" width="690.0" height="730.0"></rect></clipPath><g clip-path="url(#t5aa56abad170461c960093442009cf53)"><g class="toytree-Annotation-TipTiles" id="tcfbfd64d25f94bae9c4d89beba800250" style="stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"><path id="TipTile-0" d="M 407.839 735.06081 L 429.839 735.06081 L 429.839 749.6 L 407.839 749.6 Z" style="fill:rgb(99.1%,86.6%,79.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-1" d="M 407.839 720.52162 L 429.839 720.52162 L 429.839 735.06081 L 407.839 735.06081 Z" style="fill:rgb(98.6%,88.6%,82.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-2" d="M 407.839 705.98243 L 429.839 705.98243 L 429.839 720.52162 L 407.839 720.52162 Z" style="fill:rgb(95.1%,63.4%,50.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-3" d="M 407.839 691.44324 L 429.839 691.44324 L 429.839 705.98243 L 407.839 705.98243 Z" style="fill:rgb(91.6%,55.3%,43.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-4" d="M 407.839 676.90405 L 429.839 676.90405 L 429.839 691.44324 L 407.839 691.44324 Z" style="fill:rgb(75.8%,86.7%,92.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-5" d="M 407.839 662.36486 L 429.839 662.36486 L 429.839 676.90405 L 407.839 676.90405 Z" style="fill:rgb(52.3%,74.1%,85.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-6" d="M 407.839 647.82567 L 429.839 647.82567 L 429.839 662.36486 L 407.839 662.36486 Z" style="fill:rgb(20.7%,50.3%,72.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-7" d="M 407.839 633.28648 L 429.839 633.28648 L 429.839 647.82567 L 407.839 647.82567 Z" style="fill:rgb(97.1%,95.8%,95.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-8" d="M 407.839 618.74729 L 429.839 618.74729 L 429.839 633.28648 L 407.839 633.28648 Z" style="fill:rgb(66.9%,8.5%,16.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-9" d="M 407.839 604.2081 L 429.839 604.2081 L 429.839 618.74729 L 407.839 618.74729 Z" style="fill:rgb(69.7%,9.4%,16.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-10" d="M 407.839 589.66891 L 429.839 589.66891 L 429.839 604.2081 L 407.839 604.2081 Z" style="fill:rgb(97.9%,78.3%,68.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-11" d="M 407.839 575.12972 L 429.839 575.12972 L 429.839 589.66891 L 407.839 589.66891 Z" style="fill:rgb(89.7%,93.5%,95.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-12" d="M 407.839 560.59053 L 429.839 560.59053 L 429.839 575.12972 L 407.839 575.12972 Z" style="fill:rgb(55.0%,75.8%,86.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-13" d="M 407.839 546.05134 L 429.839 546.05134 L 429.839 560.59053 L 407.839 560.59053 Z" style="fill:rgb(57.3%,77.3%,87.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-14" d="M 407.839 531.51215 L 429.839 531.51215 L 429.839 546.05134 L 407.839 546.05134 Z" style="fill:rgb(99.0%,86.8%,79.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-15" d="M 407.839 516.97296 L 429.839 516.97296 L 429.839 531.51215 L 407.839 531.51215 Z" style="fill:rgb(68.8%,83.1%,90.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-16" d="M 407.839 502.43377 L 429.839 502.43377 L 429.839 516.97296 L 407.839 516.97296 Z" style="fill:rgb(92.5%,57.3%,45.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-17" d="M 407.839 487.89458 L 429.839 487.89458 L 429.839 502.43377 L 407.839 502.43377 Z" style="fill:rgb(89.2%,49.8%,39.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-18" d="M 407.839 473.35539 L 429.839 473.35539 L 429.839 487.89458 L 407.839 487.89458 Z" style="fill:rgb(98.1%,79.4%,69.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-19" d="M 407.839 458.8162 L 429.839 458.8162 L 429.839 473.35539 L 407.839 473.35539 Z" style="fill:rgb(41.7%,67.4%,81.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-20" d="M 407.839 444.27701 L 429.839 444.27701 L 429.839 458.8162 L 407.839 458.8162 Z" style="fill:rgb(65.5%,81.5%,89.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-21" d="M 407.839 429.73782 L 429.839 429.73782 L 429.839 444.27701 L 407.839 444.27701 Z" style="fill:rgb(99.1%,85.3%,77.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-22" d="M 407.839 415.19863 L 429.839 415.19863 L 429.839 429.73782 L 407.839 429.73782 Z" style="fill:rgb(88.9%,93.1%,95.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-23" d="M 407.839 400.65944 L 429.839 400.65944 L 429.839 415.19863 L 407.839 415.19863 Z" style="fill:rgb(84.4%,90.9%,94.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-24" d="M 407.839 386.12025 L 429.839 386.12025 L 429.839 400.65944 L 407.839 400.65944 Z" style="fill:rgb(86.5%,92.0%,95.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-25" d="M 407.839 371.58106 L 429.839 371.58106 L 429.839 386.12025 L 407.839 386.12025 Z" style="fill:rgb(86.6%,92.0%,95.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-26" d="M 407.839 357.04187 L 429.839 357.04187 L 429.839 371.58106 L 407.839 371.58106 Z" style="fill:rgb(90.4%,93.8%,95.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-27" d="M 407.839 342.50268 L 429.839 342.50268 L 429.839 357.04187 L 407.839 357.04187 Z" style="fill:rgb(98.6%,88.6%,82.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-28" d="M 407.839 327.96349 L 429.839 327.96349 L 429.839 342.50268 L 407.839 342.50268 Z" style="fill:rgb(98.4%,89.9%,84.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-29" d="M 407.839 313.4243 L 429.839 313.4243 L 429.839 327.96349 L 407.839 327.96349 Z" style="fill:rgb(70.8%,84.1%,90.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-30" d="M 407.839 298.88511 L 429.839 298.88511 L 429.839 313.4243 L 407.839 313.4243 Z" style="fill:rgb(82.1%,89.9%,94.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-31" d="M 407.839 284.34592 L 429.839 284.34592 L 429.839 298.88511 L 407.839 298.88511 Z" style="fill:rgb(81.8%,89.7%,94.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-32" d="M 407.839 269.80673 L 429.839 269.80673 L 429.839 284.34592 L 407.839 284.34592 Z" style="fill:rgb(91.4%,94.3%,95.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-33" d="M 407.839 255.26754 L 429.839 255.26754 L 429.839 269.80673 L 407.839 269.80673 Z" style="fill:rgb(97.7%,93.0%,90.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-34" d="M 407.839 240.72835 L 429.839 240.72835 L 429.839 255.26754 L 407.839 255.26754 Z" style="fill:rgb(97.1%,95.7%,94.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-35" d="M 407.839 226.18916 L 429.839 226.18916 L 429.839 240.72835 L 407.839 240.72835 Z" style="fill:rgb(93.8%,95.4%,96.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-36" d="M 407.839 211.64997 L 429.839 211.64997 L 429.839 226.18916 L 407.839 226.18916 Z" style="fill:rgb(89.7%,93.5%,95.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-37" d="M 407.839 197.11078 L 429.839 197.11078 L 429.839 211.64997 L 407.839 211.64997 Z" style="fill:rgb(86.0%,91.7%,94.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-38" d="M 407.839 182.57159 L 429.839 182.57159 L 429.839 197.11078 L 407.839 197.11078 Z" style="fill:rgb(98.6%,88.9%,83.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-39" d="M 407.839 168.0324 L 429.839 168.0324 L 429.839 182.57159 L 407.839 182.57159 Z" style="fill:rgb(85.3%,91.4%,94.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><g class="toytree-Annotation-TileLabel" transform="translate(418.839,136.714)rotate(-90)"><text x="-22.918499999999998" y="2.8104999999999993" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:helvetica;font-size:11.0px;font-weight:normal;vertical-align:baseline;white-space:pre">TF flower</text></g></g><g class="toytree-Annotation-TipTiles" id="t3c46193cec784370abe0b76eba44392f" style="stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"><path id="TipTile-0" d="M 432.839 735.06081 L 454.839 735.06081 L 454.839 749.6 L 432.839 749.6 Z" style="fill:rgb(97.1%,95.8%,95.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-1" d="M 432.839 720.52162 L 454.839 720.52162 L 454.839 735.06081 L 432.839 735.06081 Z" style="fill:rgb(98.6%,88.6%,82.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-2" d="M 432.839 705.98243 L 454.839 705.98243 L 454.839 720.52162 L 432.839 720.52162 Z" style="fill:rgb(98.1%,79.5%,69.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-3" d="M 432.839 691.44324 L 454.839 691.44324 L 454.839 705.98243 L 432.839 705.98243 Z" style="fill:rgb(76.7%,87.1%,92.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-4" d="M 432.839 676.90405 L 454.839 676.90405 L 454.839 691.44324 L 432.839 691.44324 Z" style="fill:rgb(96.2%,67.9%,55.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-5" d="M 432.839 662.36486 L 454.839 662.36486 L 454.839 676.90405 L 432.839 676.90405 Z" style="fill:rgb(27.0%,58.1%,76.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-6" d="M 432.839 647.82567 L 454.839 647.82567 L 454.839 662.36486 L 432.839 662.36486 Z" style="fill:rgb(72.4%,84.9%,91.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-7" d="M 432.839 633.28648 L 454.839 633.28648 L 454.839 647.82567 L 432.839 647.82567 Z" style="fill:rgb(89.9%,93.6%,95.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-8" d="M 432.839 618.74729 L 454.839 618.74729 L 454.839 633.28648 L 432.839 633.28648 Z" style="fill:rgb(85.9%,91.7%,94.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-9" d="M 432.839 604.2081 L 454.839 604.2081 L 454.839 618.74729 L 432.839 618.74729 Z" style="fill:rgb(97.1%,73.4%,62.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-10" d="M 432.839 589.66891 L 454.839 589.66891 L 454.839 604.2081 L 432.839 604.2081 Z" style="fill:rgb(98.7%,88.1%,81.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-11" d="M 432.839 575.12972 L 454.839 575.12972 L 454.839 589.66891 L 432.839 589.66891 Z" style="fill:rgb(97.6%,93.6%,91.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-12" d="M 432.839 560.59053 L 454.839 560.59053 L 454.839 575.12972 L 432.839 575.12972 Z" style="fill:rgb(56.7%,76.9%,86.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-13" d="M 432.839 546.05134 L 454.839 546.05134 L 454.839 560.59053 L 432.839 560.59053 Z" style="fill:rgb(90.1%,93.7%,95.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-14" d="M 432.839 531.51215 L 454.839 531.51215 L 454.839 546.05134 L 432.839 546.05134 Z" style="fill:rgb(83.0%,35.8%,29.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-15" d="M 432.839 516.97296 L 454.839 516.97296 L 454.839 531.51215 L 432.839 531.51215 Z" style="fill:rgb(47.0%,70.7%,83.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-16" d="M 432.839 502.43377 L 454.839 502.43377 L 454.839 516.97296 L 432.839 516.97296 Z" style="fill:rgb(86.0%,42.4%,33.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-17" d="M 432.839 487.89458 L 454.839 487.89458 L 454.839 502.43377 L 432.839 502.43377 Z" style="fill:rgb(98.4%,81.3%,72.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-18" d="M 432.839 473.35539 L 454.839 473.35539 L 454.839 487.89458 L 432.839 487.89458 Z" style="fill:rgb(45.8%,70.0%,83.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-19" d="M 432.839 458.8162 L 454.839 458.8162 L 454.839 473.35539 L 432.839 473.35539 Z" style="fill:rgb(98.1%,91.1%,87.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-20" d="M 432.839 444.27701 L 454.839 444.27701 L 454.839 458.8162 L 432.839 458.8162 Z" style="fill:rgb(93.9%,95.4%,96.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-21" d="M 432.839 429.73782 L 454.839 429.73782 L 454.839 444.27701 L 432.839 444.27701 Z" style="fill:rgb(97.4%,94.5%,92.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-22" d="M 432.839 415.19863 L 454.839 415.19863 L 454.839 429.73782 L 432.839 429.73782 Z" style="fill:rgb(95.7%,64.7%,50.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-23" d="M 432.839 400.65944 L 454.839 400.65944 L 454.839 415.19863 L 432.839 415.19863 Z" style="fill:rgb(65.9%,81.6%,89.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-24" d="M 432.839 386.12025 L 454.839 386.12025 L 454.839 400.65944 L 432.839 400.65944 Z" style="fill:rgb(98.3%,90.3%,85.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-25" d="M 432.839 371.58106 L 454.839 371.58106 L 454.839 386.12025 L 432.839 386.12025 Z" style="fill:rgb(98.2%,90.6%,86.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-26" d="M 432.839 357.04187 L 454.839 357.04187 L 454.839 371.58106 L 432.839 371.58106 Z" style="fill:rgb(98.3%,90.3%,85.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-27" d="M 432.839 342.50268 L 454.839 342.50268 L 454.839 357.04187 L 432.839 357.04187 Z" style="fill:rgb(98.8%,87.9%,81.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-28" d="M 432.839 327.96349 L 454.839 327.96349 L 454.839 342.50268 L 432.839 342.50268 Z" style="fill:rgb(25.9%,57.1%,76.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-29" d="M 432.839 313.4243 L 454.839 313.4243 L 454.839 327.96349 L 432.839 327.96349 Z" style="fill:rgb(74.5%,86.0%,92.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-30" d="M 432.839 298.88511 L 454.839 298.88511 L 454.839 313.4243 L 432.839 313.4243 Z" style="fill:rgb(86.7%,92.0%,95.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-31" d="M 432.839 284.34592 L 454.839 284.34592 L 454.839 298.88511 L 432.839 298.88511 Z" style="fill:rgb(53.2%,74.7%,85.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-32" d="M 432.839 269.80673 L 454.839 269.80673 L 454.839 284.34592 L 432.839 284.34592 Z" style="fill:rgb(85.8%,91.6%,94.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-33" d="M 432.839 255.26754 L 454.839 255.26754 L 454.839 269.80673 L 432.839 269.80673 Z" style="fill:rgb(98.2%,80.1%,70.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-34" d="M 432.839 240.72835 L 454.839 240.72835 L 454.839 255.26754 L 432.839 255.26754 Z" style="fill:rgb(95.8%,65.6%,52.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-35" d="M 432.839 226.18916 L 454.839 226.18916 L 454.839 240.72835 L 432.839 240.72835 Z" style="fill:rgb(76.3%,22.4%,23.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-36" d="M 432.839 211.64997 L 454.839 211.64997 L 454.839 226.18916 L 432.839 226.18916 Z" style="fill:rgb(97.6%,76.2%,65.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-37" d="M 432.839 197.11078 L 454.839 197.11078 L 454.839 211.64997 L 432.839 211.64997 Z" style="fill:rgb(75.4%,86.5%,92.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-38" d="M 432.839 182.57159 L 454.839 182.57159 L 454.839 197.11078 L 432.839 197.11078 Z" style="fill:rgb(48.2%,71.5%,84.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-39" d="M 432.839 168.0324 L 454.839 168.0324 L 454.839 182.57159 L 432.839 182.57159 Z" style="fill:rgb(95.8%,96.3%,96.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><g class="toytree-Annotation-TileLabel" transform="translate(443.839,142.516)rotate(-90)"><text x="-17.116" y="2.8104999999999993" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:helvetica;font-size:11.0px;font-weight:normal;vertical-align:baseline;white-space:pre">TF leaf</text></g></g><g class="toytree-Annotation-TipTiles" id="t31d5289832994a84b7f2b6137a70da8e" style="stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"><path id="TipTile-0" d="M 457.839 735.06081 L 479.839 735.06081 L 479.839 749.6 L 457.839 749.6 Z" style="fill:rgb(84.2%,38.2%,30.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-1" d="M 457.839 720.52162 L 479.839 720.52162 L 479.839 735.06081 L 457.839 735.06081 Z" style="fill:rgb(92.3%,56.8%,44.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-2" d="M 457.839 705.98243 L 479.839 705.98243 L 479.839 720.52162 L 457.839 720.52162 Z" style="fill:rgb(90.6%,93.9%,95.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-3" d="M 457.839 691.44324 L 479.839 691.44324 L 479.839 705.98243 L 457.839 705.98243 Z" style="fill:rgb(75.8%,21.5%,22.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-4" d="M 457.839 676.90405 L 479.839 676.90405 L 479.839 691.44324 L 457.839 691.44324 Z" style="fill:rgb(46.8%,2.0%,13.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-5" d="M 457.839 662.36486 L 479.839 662.36486 L 479.839 676.90405 L 457.839 676.90405 Z" style="fill:rgb(98.2%,90.5%,85.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-6" d="M 457.839 647.82567 L 479.839 647.82567 L 479.839 662.36486 L 457.839 662.36486 Z" style="fill:rgb(96.1%,96.5%,96.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-7" d="M 457.839 633.28648 L 479.839 633.28648 L 479.839 647.82567 L 457.839 647.82567 Z" style="fill:rgb(82.6%,90.1%,94.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-8" d="M 457.839 618.74729 L 479.839 618.74729 L 479.839 633.28648 L 457.839 633.28648 Z" style="fill:rgb(97.4%,94.5%,92.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-9" d="M 457.839 604.2081 L 479.839 604.2081 L 479.839 618.74729 L 457.839 618.74729 Z" style="fill:rgb(82.9%,90.3%,94.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-10" d="M 457.839 589.66891 L 479.839 589.66891 L 479.839 604.2081 L 457.839 604.2081 Z" style="fill:rgb(87.8%,92.6%,95.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-11" d="M 457.839 575.12972 L 479.839 575.12972 L 479.839 589.66891 L 457.839 589.66891 Z" style="fill:rgb(99.2%,86.1%,78.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-12" d="M 457.839 560.59053 L 479.839 560.59053 L 479.839 575.12972 L 457.839 575.12972 Z" style="fill:rgb(95.6%,96.3%,96.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-13" d="M 457.839 546.05134 L 479.839 546.05134 L 479.839 560.59053 L 457.839 560.59053 Z" style="fill:rgb(82.0%,89.8%,94.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-14" d="M 457.839 531.51215 L 479.839 531.51215 L 479.839 546.05134 L 457.839 546.05134 Z" style="fill:rgb(89.3%,93.3%,95.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-15" d="M 457.839 516.97296 L 479.839 516.97296 L 479.839 531.51215 L 457.839 531.51215 Z" style="fill:rgb(81.8%,89.7%,94.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-16" d="M 457.839 502.43377 L 479.839 502.43377 L 479.839 516.97296 L 457.839 516.97296 Z" style="fill:rgb(95.7%,65.1%,51.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-17" d="M 457.839 487.89458 L 479.839 487.89458 L 479.839 502.43377 L 457.839 502.43377 Z" style="fill:rgb(90.4%,93.8%,95.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-18" d="M 457.839 473.35539 L 479.839 473.35539 L 479.839 487.89458 L 457.839 487.89458 Z" style="fill:rgb(96.9%,96.8%,96.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-19" d="M 457.839 458.8162 L 479.839 458.8162 L 479.839 473.35539 L 457.839 473.35539 Z" style="fill:rgb(98.7%,82.8%,74.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-20" d="M 457.839 444.27701 L 479.839 444.27701 L 479.839 458.8162 L 457.839 458.8162 Z" style="fill:rgb(98.7%,88.2%,82.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-21" d="M 457.839 429.73782 L 479.839 429.73782 L 479.839 444.27701 L 457.839 444.27701 Z" style="fill:rgb(19.1%,48.2%,71.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-22" d="M 457.839 415.19863 L 479.839 415.19863 L 479.839 429.73782 L 457.839 429.73782 Z" style="fill:rgb(98.9%,84.0%,75.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-23" d="M 457.839 400.65944 L 479.839 400.65944 L 479.839 415.19863 L 457.839 415.19863 Z" style="fill:rgb(97.4%,94.2%,92.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-24" d="M 457.839 386.12025 L 479.839 386.12025 L 479.839 400.65944 L 457.839 400.65944 Z" style="fill:rgb(85.7%,91.6%,94.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-25" d="M 457.839 371.58106 L 479.839 371.58106 L 479.839 386.12025 L 457.839 386.12025 Z" style="fill:rgb(26.2%,57.6%,76.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-26" d="M 457.839 357.04187 L 479.839 357.04187 L 479.839 371.58106 L 457.839 371.58106 Z" style="fill:rgb(95.1%,63.5%,50.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-27" d="M 457.839 342.50268 L 479.839 342.50268 L 479.839 357.04187 L 457.839 357.04187 Z" style="fill:rgb(34.1%,62.6%,79.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-28" d="M 457.839 327.96349 L 479.839 327.96349 L 479.839 342.50268 L 457.839 342.50268 Z" style="fill:rgb(64.8%,81.1%,89.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-29" d="M 457.839 313.4243 L 479.839 313.4243 L 479.839 327.96349 L 457.839 327.96349 Z" style="fill:rgb(60.5%,78.9%,88.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-30" d="M 457.839 298.88511 L 479.839 298.88511 L 479.839 313.4243 L 457.839 313.4243 Z" style="fill:rgb(97.8%,92.3%,89.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-31" d="M 457.839 284.34592 L 479.839 284.34592 L 479.839 298.88511 L 457.839 298.88511 Z" style="fill:rgb(96.9%,96.7%,96.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-32" d="M 457.839 269.80673 L 479.839 269.80673 L 479.839 284.34592 L 457.839 284.34592 Z" style="fill:rgb(93.2%,95.1%,96.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-33" d="M 457.839 255.26754 L 479.839 255.26754 L 479.839 269.80673 L 457.839 269.80673 Z" style="fill:rgb(85.2%,91.3%,94.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-34" d="M 457.839 240.72835 L 479.839 240.72835 L 479.839 255.26754 L 457.839 255.26754 Z" style="fill:rgb(81.6%,89.6%,94.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-35" d="M 457.839 226.18916 L 479.839 226.18916 L 479.839 240.72835 L 457.839 240.72835 Z" style="fill:rgb(82.1%,89.9%,94.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-36" d="M 457.839 211.64997 L 479.839 211.64997 L 479.839 226.18916 L 457.839 226.18916 Z" style="fill:rgb(94.4%,95.7%,96.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-37" d="M 457.839 197.11078 L 479.839 197.11078 L 479.839 211.64997 L 457.839 211.64997 Z" style="fill:rgb(99.1%,85.0%,76.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-38" d="M 457.839 182.57159 L 479.839 182.57159 L 479.839 197.11078 L 457.839 197.11078 Z" style="fill:rgb(81.4%,89.5%,93.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-39" d="M 457.839 168.0324 L 479.839 168.0324 L 479.839 182.57159 L 457.839 182.57159 Z" style="fill:rgb(91.5%,94.3%,95.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><g class="toytree-Annotation-TileLabel" transform="translate(468.839,141.911)rotate(-90)"><text x="-17.721" y="2.8104999999999993" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:helvetica;font-size:11.0px;font-weight:normal;vertical-align:baseline;white-space:pre">Null TF</text></g></g><g class="toytree-Annotation-TipTiles" id="tfba9fdfddec94d5c8a77fb68910cba6a" style="stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"><path id="TipTile-0" d="M 492.839 735.06081 L 514.839 735.06081 L 514.839 749.6 L 492.839 749.6 Z" style="fill:rgb(98.9%,83.8%,75.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-1" d="M 492.839 720.52162 L 514.839 720.52162 L 514.839 735.06081 L 492.839 735.06081 Z" style="fill:rgb(97.4%,94.4%,92.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-2" d="M 492.839 705.98243 L 514.839 705.98243 L 514.839 720.52162 L 492.839 720.52162 Z" style="fill:rgb(98.5%,89.4%,84.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-3" d="M 492.839 691.44324 L 514.839 691.44324 L 514.839 705.98243 L 492.839 705.98243 Z" style="fill:rgb(94.1%,61.0%,48.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-4" d="M 492.839 676.90405 L 514.839 676.90405 L 514.839 691.44324 L 492.839 691.44324 Z" style="fill:rgb(90.0%,93.6%,95.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-5" d="M 492.839 662.36486 L 514.839 662.36486 L 514.839 676.90405 L 492.839 676.90405 Z" style="fill:rgb(92.9%,95.0%,96.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-6" d="M 492.839 647.82567 L 514.839 647.82567 L 514.839 662.36486 L 492.839 662.36486 Z" style="fill:rgb(24.5%,55.3%,75.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-7" d="M 492.839 633.28648 L 514.839 633.28648 L 514.839 647.82567 L 492.839 647.82567 Z" style="fill:rgb(98.9%,84.2%,75.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-8" d="M 492.839 618.74729 L 514.839 618.74729 L 514.839 633.28648 L 492.839 633.28648 Z" style="fill:rgb(73.7%,17.2%,20.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-9" d="M 492.839 604.2081 L 514.839 604.2081 L 514.839 618.74729 L 492.839 618.74729 Z" style="fill:rgb(87.6%,46.2%,36.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-10" d="M 492.839 589.66891 L 514.839 589.66891 L 514.839 604.2081 L 492.839 604.2081 Z" style="fill:rgb(97.7%,76.6%,66.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-11" d="M 492.839 575.12972 L 514.839 575.12972 L 514.839 589.66891 L 492.839 589.66891 Z" style="fill:rgb(93.8%,95.4%,96.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-12" d="M 492.839 560.59053 L 514.839 560.59053 L 514.839 575.12972 L 492.839 575.12972 Z" style="fill:rgb(28.3%,59.0%,77.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-13" d="M 492.839 546.05134 L 514.839 546.05134 L 514.839 560.59053 L 492.839 560.59053 Z" style="fill:rgb(26.8%,58.0%,76.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-14" d="M 492.839 531.51215 L 514.839 531.51215 L 514.839 546.05134 L 492.839 546.05134 Z" style="fill:rgb(98.5%,89.1%,83.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-15" d="M 492.839 516.97296 L 514.839 516.97296 L 514.839 531.51215 L 492.839 531.51215 Z" style="fill:rgb(57.6%,77.4%,87.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-16" d="M 492.839 502.43377 L 514.839 502.43377 L 514.839 516.97296 L 492.839 516.97296 Z" style="fill:rgb(96.2%,67.9%,55.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-17" d="M 492.839 487.89458 L 514.839 487.89458 L 514.839 502.43377 L 492.839 502.43377 Z" style="fill:rgb(88.6%,48.4%,38.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-18" d="M 492.839 473.35539 L 514.839 473.35539 L 514.839 487.89458 L 492.839 487.89458 Z" style="fill:rgb(89.6%,50.7%,40.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-19" d="M 492.839 458.8162 L 514.839 458.8162 L 514.839 473.35539 L 492.839 473.35539 Z" style="fill:rgb(66.0%,81.7%,89.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-20" d="M 492.839 444.27701 L 514.839 444.27701 L 514.839 458.8162 L 492.839 458.8162 Z" style="fill:rgb(93.7%,95.4%,96.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-21" d="M 492.839 429.73782 L 514.839 429.73782 L 514.839 444.27701 L 492.839 444.27701 Z" style="fill:rgb(98.7%,83.0%,74.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-22" d="M 492.839 415.19863 L 514.839 415.19863 L 514.839 429.73782 L 492.839 429.73782 Z" style="fill:rgb(95.4%,96.2%,96.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-23" d="M 492.839 400.65944 L 514.839 400.65944 L 514.839 415.19863 L 492.839 415.19863 Z" style="fill:rgb(88.2%,92.8%,95.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-24" d="M 492.839 386.12025 L 514.839 386.12025 L 514.839 400.65944 L 492.839 400.65944 Z" style="fill:rgb(36.9%,64.3%,80.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-25" d="M 492.839 371.58106 L 514.839 371.58106 L 514.839 386.12025 L 492.839 386.12025 Z" style="fill:rgb(86.4%,91.9%,94.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-26" d="M 492.839 357.04187 L 514.839 357.04187 L 514.839 371.58106 L 492.839 371.58106 Z" style="fill:rgb(79.5%,88.6%,93.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-27" d="M 492.839 342.50268 L 514.839 342.50268 L 514.839 357.04187 L 492.839 357.04187 Z" style="fill:rgb(99.0%,87.1%,80.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-28" d="M 492.839 327.96349 L 514.839 327.96349 L 514.839 342.50268 L 492.839 342.50268 Z" style="fill:rgb(98.8%,83.2%,74.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-29" d="M 492.839 313.4243 L 514.839 313.4243 L 514.839 327.96349 L 492.839 327.96349 Z" style="fill:rgb(81.2%,89.4%,93.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-30" d="M 492.839 298.88511 L 514.839 298.88511 L 514.839 313.4243 L 492.839 313.4243 Z" style="fill:rgb(55.4%,76.1%,86.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-31" d="M 492.839 284.34592 L 514.839 284.34592 L 514.839 298.88511 L 492.839 298.88511 Z" style="fill:rgb(59.7%,78.5%,87.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-32" d="M 492.839 269.80673 L 514.839 269.80673 L 514.839 284.34592 L 492.839 284.34592 Z" style="fill:rgb(96.8%,96.8%,96.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-33" d="M 492.839 255.26754 L 514.839 255.26754 L 514.839 269.80673 L 492.839 269.80673 Z" style="fill:rgb(94.4%,95.7%,96.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-34" d="M 492.839 240.72835 L 514.839 240.72835 L 514.839 255.26754 L 492.839 255.26754 Z" style="fill:rgb(97.7%,93.1%,90.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-35" d="M 492.839 226.18916 L 514.839 226.18916 L 514.839 240.72835 L 492.839 240.72835 Z" style="fill:rgb(93.6%,95.3%,96.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-36" d="M 492.839 211.64997 L 514.839 211.64997 L 514.839 226.18916 L 492.839 226.18916 Z" style="fill:rgb(78.5%,88.0%,93.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-37" d="M 492.839 197.11078 L 514.839 197.11078 L 514.839 211.64997 L 492.839 211.64997 Z" style="fill:rgb(97.4%,94.5%,92.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-38" d="M 492.839 182.57159 L 514.839 182.57159 L 514.839 197.11078 L 492.839 197.11078 Z" style="fill:rgb(96.7%,70.5%,58.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-39" d="M 492.839 168.0324 L 514.839 168.0324 L 514.839 182.57159 L 492.839 182.57159 Z" style="fill:rgb(86.4%,91.9%,94.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><g class="toytree-Annotation-TileLabel" transform="translate(503.839,137.616)rotate(-90)"><text x="-22.016499999999997" y="2.8104999999999993" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:helvetica;font-size:11.0px;font-weight:normal;vertical-align:baseline;white-space:pre">A gene 1</text></g></g><g class="toytree-Annotation-TipTiles" id="t2d091c3fbfe74b03a60eb36fa087503b" style="stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"><path id="TipTile-0" d="M 517.839 735.06081 L 539.839 735.06081 L 539.839 749.6 L 517.839 749.6 Z" style="fill:rgb(98.5%,89.0%,83.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-1" d="M 517.839 720.52162 L 539.839 720.52162 L 539.839 735.06081 L 517.839 735.06081 Z" style="fill:rgb(97.2%,95.2%,94.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-2" d="M 517.839 705.98243 L 539.839 705.98243 L 539.839 720.52162 L 517.839 720.52162 Z" style="fill:rgb(98.6%,88.6%,82.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-3" d="M 517.839 691.44324 L 539.839 691.44324 L 539.839 705.98243 L 517.839 705.98243 Z" style="fill:rgb(92.8%,58.0%,45.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-4" d="M 517.839 676.90405 L 539.839 676.90405 L 539.839 691.44324 L 517.839 691.44324 Z" style="fill:rgb(89.0%,93.1%,95.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-5" d="M 517.839 662.36486 L 539.839 662.36486 L 539.839 676.90405 L 517.839 676.90405 Z" style="fill:rgb(85.3%,91.4%,94.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-6" d="M 517.839 647.82567 L 539.839 647.82567 L 539.839 662.36486 L 517.839 662.36486 Z" style="fill:rgb(28.4%,59.0%,77.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-7" d="M 517.839 633.28648 L 539.839 633.28648 L 539.839 647.82567 L 517.839 647.82567 Z" style="fill:rgb(97.5%,75.8%,65.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-8" d="M 517.839 618.74729 L 539.839 618.74729 L 539.839 633.28648 L 517.839 633.28648 Z" style="fill:rgb(72.2%,14.3%,19.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-9" d="M 517.839 604.2081 L 539.839 604.2081 L 539.839 618.74729 L 517.839 618.74729 Z" style="fill:rgb(84.4%,38.7%,31.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-10" d="M 517.839 589.66891 L 539.839 589.66891 L 539.839 604.2081 L 517.839 604.2081 Z" style="fill:rgb(98.4%,80.9%,71.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-11" d="M 517.839 575.12972 L 539.839 575.12972 L 539.839 589.66891 L 517.839 589.66891 Z" style="fill:rgb(90.6%,93.9%,95.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-12" d="M 517.839 560.59053 L 539.839 560.59053 L 539.839 575.12972 L 517.839 575.12972 Z" style="fill:rgb(49.0%,72.0%,84.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-13" d="M 517.839 546.05134 L 539.839 546.05134 L 539.839 560.59053 L 517.839 560.59053 Z" style="fill:rgb(42.1%,67.7%,81.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-14" d="M 517.839 531.51215 L 539.839 531.51215 L 539.839 546.05134 L 517.839 546.05134 Z" style="fill:rgb(97.7%,93.0%,90.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-15" d="M 517.839 516.97296 L 539.839 516.97296 L 539.839 531.51215 L 517.839 531.51215 Z" style="fill:rgb(30.1%,60.1%,77.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-16" d="M 517.839 502.43377 L 539.839 502.43377 L 539.839 516.97296 L 517.839 516.97296 Z" style="fill:rgb(93.7%,60.0%,47.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-17" d="M 517.839 487.89458 L 539.839 487.89458 L 539.839 502.43377 L 517.839 502.43377 Z" style="fill:rgb(97.0%,72.4%,60.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-18" d="M 517.839 473.35539 L 539.839 473.35539 L 539.839 487.89458 L 517.839 487.89458 Z" style="fill:rgb(81.3%,32.4%,27.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-19" d="M 517.839 458.8162 L 539.839 458.8162 L 539.839 473.35539 L 517.839 473.35539 Z" style="fill:rgb(66.9%,82.1%,89.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-20" d="M 517.839 444.27701 L 539.839 444.27701 L 539.839 458.8162 L 517.839 458.8162 Z" style="fill:rgb(90.1%,93.7%,95.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-21" d="M 517.839 429.73782 L 539.839 429.73782 L 539.839 444.27701 L 517.839 444.27701 Z" style="fill:rgb(98.1%,78.9%,69.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-22" d="M 517.839 415.19863 L 539.839 415.19863 L 539.839 429.73782 L 517.839 429.73782 Z" style="fill:rgb(97.6%,93.3%,90.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-23" d="M 517.839 400.65944 L 539.839 400.65944 L 539.839 415.19863 L 517.839 415.19863 Z" style="fill:rgb(85.8%,91.6%,94.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-24" d="M 517.839 386.12025 L 539.839 386.12025 L 539.839 400.65944 L 517.839 400.65944 Z" style="fill:rgb(48.0%,71.4%,83.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-25" d="M 517.839 371.58106 L 539.839 371.58106 L 539.839 386.12025 L 517.839 386.12025 Z" style="fill:rgb(85.2%,91.3%,94.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-26" d="M 517.839 357.04187 L 539.839 357.04187 L 539.839 371.58106 L 517.839 371.58106 Z" style="fill:rgb(78.8%,88.2%,93.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-27" d="M 517.839 342.50268 L 539.839 342.50268 L 539.839 357.04187 L 517.839 357.04187 Z" style="fill:rgb(98.6%,82.0%,73.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-28" d="M 517.839 327.96349 L 539.839 327.96349 L 539.839 342.50268 L 517.839 342.50268 Z" style="fill:rgb(99.0%,84.7%,76.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-29" d="M 517.839 313.4243 L 539.839 313.4243 L 539.839 327.96349 L 517.839 327.96349 Z" style="fill:rgb(79.9%,88.8%,93.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-30" d="M 517.839 298.88511 L 539.839 298.88511 L 539.839 313.4243 L 517.839 313.4243 Z" style="fill:rgb(57.4%,77.3%,87.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-31" d="M 517.839 284.34592 L 539.839 284.34592 L 539.839 298.88511 L 517.839 298.88511 Z" style="fill:rgb(58.4%,77.9%,87.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-32" d="M 517.839 269.80673 L 539.839 269.80673 L 539.839 284.34592 L 517.839 284.34592 Z" style="fill:rgb(92.2%,94.7%,96.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-33" d="M 517.839 255.26754 L 539.839 255.26754 L 539.839 269.80673 L 517.839 269.80673 Z" style="fill:rgb(94.4%,95.7%,96.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-34" d="M 517.839 240.72835 L 539.839 240.72835 L 539.839 255.26754 L 517.839 255.26754 Z" style="fill:rgb(98.4%,89.8%,84.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-35" d="M 517.839 226.18916 L 539.839 226.18916 L 539.839 240.72835 L 517.839 240.72835 Z" style="fill:rgb(90.5%,93.8%,95.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-36" d="M 517.839 211.64997 L 539.839 211.64997 L 539.839 226.18916 L 517.839 226.18916 Z" style="fill:rgb(80.9%,89.2%,93.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-37" d="M 517.839 197.11078 L 539.839 197.11078 L 539.839 211.64997 L 517.839 211.64997 Z" style="fill:rgb(98.1%,91.2%,87.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-38" d="M 517.839 182.57159 L 539.839 182.57159 L 539.839 197.11078 L 517.839 197.11078 Z" style="fill:rgb(98.3%,80.4%,71.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-39" d="M 517.839 168.0324 L 539.839 168.0324 L 539.839 182.57159 L 517.839 182.57159 Z" style="fill:rgb(85.5%,91.5%,94.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><g class="toytree-Annotation-TileLabel" transform="translate(528.839,137.616)rotate(-90)"><text x="-22.016499999999997" y="2.8104999999999993" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:helvetica;font-size:11.0px;font-weight:normal;vertical-align:baseline;white-space:pre">A gene 2</text></g></g><g class="toytree-Annotation-TipTiles" id="t85ccee41cc7c4f058ec7a5e893420897" style="stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"><path id="TipTile-0" d="M 542.839 735.06081 L 564.839 735.06081 L 564.839 749.6 L 542.839 749.6 Z" style="fill:rgb(93.1%,95.1%,96.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-1" d="M 542.839 720.52162 L 564.839 720.52162 L 564.839 735.06081 L 542.839 735.06081 Z" style="fill:rgb(84.8%,91.2%,94.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-2" d="M 542.839 705.98243 L 564.839 705.98243 L 564.839 720.52162 L 542.839 720.52162 Z" style="fill:rgb(66.0%,81.7%,89.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-3" d="M 542.839 691.44324 L 564.839 691.44324 L 564.839 705.98243 L 542.839 705.98243 Z" style="fill:rgb(21.8%,51.7%,73.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-4" d="M 542.839 676.90405 L 564.839 676.90405 L 564.839 691.44324 L 542.839 691.44324 Z" style="fill:rgb(96.6%,70.5%,58.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-5" d="M 542.839 662.36486 L 564.839 662.36486 L 564.839 676.90405 L 542.839 676.90405 Z" style="fill:rgb(97.4%,75.0%,64.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-6" d="M 542.839 647.82567 L 564.839 647.82567 L 564.839 662.36486 L 542.839 662.36486 Z" style="fill:rgb(97.9%,77.9%,67.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-7" d="M 542.839 633.28648 L 564.839 633.28648 L 564.839 647.82567 L 542.839 647.82567 Z" style="fill:rgb(97.6%,93.2%,90.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-8" d="M 542.839 618.74729 L 564.839 618.74729 L 564.839 633.28648 L 542.839 633.28648 Z" style="fill:rgb(4.7%,24.1%,45.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-9" d="M 542.839 604.2081 L 564.839 604.2081 L 564.839 618.74729 L 542.839 618.74729 Z" style="fill:rgb(19.4%,48.6%,71.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-10" d="M 542.839 589.66891 L 564.839 589.66891 L 564.839 604.2081 L 542.839 604.2081 Z" style="fill:rgb(71.0%,84.2%,91.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-11" d="M 542.839 575.12972 L 564.839 575.12972 L 564.839 589.66891 L 542.839 589.66891 Z" style="fill:rgb(89.0%,93.1%,95.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-12" d="M 542.839 560.59053 L 564.839 560.59053 L 564.839 575.12972 L 542.839 575.12972 Z" style="fill:rgb(99.0%,86.7%,79.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-13" d="M 542.839 546.05134 L 564.839 546.05134 L 564.839 560.59053 L 542.839 560.59053 Z" style="fill:rgb(97.9%,91.9%,88.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-14" d="M 542.839 531.51215 L 564.839 531.51215 L 564.839 546.05134 L 542.839 546.05134 Z" style="fill:rgb(87.1%,92.2%,95.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-15" d="M 542.839 516.97296 L 564.839 516.97296 L 564.839 531.51215 L 542.839 531.51215 Z" style="fill:rgb(98.0%,91.7%,88.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-16" d="M 542.839 502.43377 L 564.839 502.43377 L 564.839 516.97296 L 542.839 516.97296 Z" style="fill:rgb(43.8%,68.7%,82.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-17" d="M 542.839 487.89458 L 564.839 487.89458 L 564.839 502.43377 L 542.839 502.43377 Z" style="fill:rgb(32.0%,61.3%,78.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-18" d="M 542.839 473.35539 L 564.839 473.35539 L 564.839 487.89458 L 542.839 487.89458 Z" style="fill:rgb(92.5%,94.8%,96.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-19" d="M 542.839 458.8162 L 564.839 458.8162 L 564.839 473.35539 L 542.839 473.35539 Z" style="fill:rgb(99.0%,86.7%,79.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-20" d="M 542.839 444.27701 L 564.839 444.27701 L 564.839 458.8162 L 542.839 458.8162 Z" style="fill:rgb(97.8%,92.5%,89.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-21" d="M 542.839 429.73782 L 564.839 429.73782 L 564.839 444.27701 L 542.839 444.27701 Z" style="fill:rgb(76.3%,86.9%,92.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-22" d="M 542.839 415.19863 L 564.839 415.19863 L 564.839 429.73782 L 542.839 429.73782 Z" style="fill:rgb(98.4%,81.0%,71.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-23" d="M 542.839 400.65944 L 564.839 400.65944 L 564.839 415.19863 L 542.839 415.19863 Z" style="fill:rgb(96.1%,67.0%,53.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-24" d="M 542.839 386.12025 L 564.839 386.12025 L 564.839 400.65944 L 542.839 400.65944 Z" style="fill:rgb(90.7%,93.9%,95.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-25" d="M 542.839 371.58106 L 564.839 371.58106 L 564.839 386.12025 L 542.839 386.12025 Z" style="fill:rgb(97.4%,74.9%,64.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-26" d="M 542.839 357.04187 L 564.839 357.04187 L 564.839 371.58106 L 542.839 371.58106 Z" style="fill:rgb(91.3%,94.2%,95.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-27" d="M 542.839 342.50268 L 564.839 342.50268 L 564.839 357.04187 L 542.839 357.04187 Z" style="fill:rgb(73.4%,85.5%,91.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-28" d="M 542.839 327.96349 L 564.839 327.96349 L 564.839 342.50268 L 542.839 342.50268 Z" style="fill:rgb(91.0%,94.1%,95.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-29" d="M 542.839 313.4243 L 564.839 313.4243 L 564.839 327.96349 L 542.839 327.96349 Z" style="fill:rgb(93.5%,59.7%,47.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-30" d="M 542.839 298.88511 L 564.839 298.88511 L 564.839 313.4243 L 542.839 313.4243 Z" style="fill:rgb(98.8%,83.4%,74.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-31" d="M 542.839 284.34592 L 564.839 284.34592 L 564.839 298.88511 L 542.839 298.88511 Z" style="fill:rgb(97.3%,74.3%,63.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-32" d="M 542.839 269.80673 L 564.839 269.80673 L 564.839 284.34592 L 542.839 284.34592 Z" style="fill:rgb(97.1%,72.9%,61.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-33" d="M 542.839 255.26754 L 564.839 255.26754 L 564.839 269.80673 L 542.839 269.80673 Z" style="fill:rgb(97.1%,95.8%,95.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-34" d="M 542.839 240.72835 L 564.839 240.72835 L 564.839 255.26754 L 542.839 255.26754 Z" style="fill:rgb(98.6%,88.9%,83.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-35" d="M 542.839 226.18916 L 564.839 226.18916 L 564.839 240.72835 L 542.839 240.72835 Z" style="fill:rgb(96.2%,67.8%,55.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-36" d="M 542.839 211.64997 L 564.839 211.64997 L 564.839 226.18916 L 542.839 226.18916 Z" style="fill:rgb(97.0%,72.3%,60.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-37" d="M 542.839 197.11078 L 564.839 197.11078 L 564.839 211.64997 L 542.839 211.64997 Z" style="fill:rgb(99.2%,85.6%,77.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-38" d="M 542.839 182.57159 L 564.839 182.57159 L 564.839 197.11078 L 542.839 197.11078 Z" style="fill:rgb(97.0%,96.3%,96.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-39" d="M 542.839 168.0324 L 564.839 168.0324 L 564.839 182.57159 L 542.839 182.57159 Z" style="fill:rgb(96.9%,72.3%,60.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><g class="toytree-Annotation-TileLabel" transform="translate(553.839,137.313)rotate(-90)"><text x="-22.319" y="2.8104999999999993" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:helvetica;font-size:11.0px;font-weight:normal;vertical-align:baseline;white-space:pre">C gene 1</text></g></g><g class="toytree-Annotation-TipTiles" id="t5931cb2caa5241478911325cb22aea4c" style="stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"><path id="TipTile-0" d="M 567.839 735.06081 L 589.839 735.06081 L 589.839 749.6 L 567.839 749.6 Z" style="fill:rgb(91.2%,94.2%,95.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-1" d="M 567.839 720.52162 L 589.839 720.52162 L 589.839 735.06081 L 567.839 735.06081 Z" style="fill:rgb(84.0%,90.8%,94.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-2" d="M 567.839 705.98243 L 589.839 705.98243 L 589.839 720.52162 L 567.839 720.52162 Z" style="fill:rgb(60.5%,78.9%,88.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-3" d="M 567.839 691.44324 L 589.839 691.44324 L 589.839 705.98243 L 567.839 705.98243 Z" style="fill:rgb(22.9%,53.2%,74.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-4" d="M 567.839 676.90405 L 589.839 676.90405 L 589.839 691.44324 L 567.839 691.44324 Z" style="fill:rgb(95.5%,64.2%,50.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-5" d="M 567.839 662.36486 L 589.839 662.36486 L 589.839 676.90405 L 567.839 676.90405 Z" style="fill:rgb(97.3%,74.2%,63.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-6" d="M 567.839 647.82567 L 589.839 647.82567 L 589.839 662.36486 L 567.839 662.36486 Z" style="fill:rgb(97.0%,72.8%,61.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-7" d="M 567.839 633.28648 L 589.839 633.28648 L 589.839 647.82567 L 567.839 647.82567 Z" style="fill:rgb(95.5%,96.2%,96.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-8" d="M 567.839 618.74729 L 589.839 618.74729 L 589.839 633.28648 L 567.839 633.28648 Z" style="fill:rgb(7.7%,29.8%,53.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-9" d="M 567.839 604.2081 L 589.839 604.2081 L 589.839 618.74729 L 567.839 618.74729 Z" style="fill:rgb(19.4%,48.5%,71.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-10" d="M 567.839 589.66891 L 589.839 589.66891 L 589.839 604.2081 L 567.839 604.2081 Z" style="fill:rgb(76.5%,87.0%,92.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-11" d="M 567.839 575.12972 L 589.839 575.12972 L 589.839 589.66891 L 567.839 589.66891 Z" style="fill:rgb(86.9%,92.1%,95.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-12" d="M 567.839 560.59053 L 589.839 560.59053 L 589.839 575.12972 L 567.839 575.12972 Z" style="fill:rgb(98.6%,88.7%,82.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-13" d="M 567.839 546.05134 L 589.839 546.05134 L 589.839 560.59053 L 567.839 560.59053 Z" style="fill:rgb(98.1%,90.9%,86.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-14" d="M 567.839 531.51215 L 589.839 531.51215 L 589.839 546.05134 L 567.839 546.05134 Z" style="fill:rgb(74.4%,86.0%,92.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-15" d="M 567.839 516.97296 L 589.839 516.97296 L 589.839 531.51215 L 567.839 531.51215 Z" style="fill:rgb(97.7%,93.2%,90.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-16" d="M 567.839 502.43377 L 589.839 502.43377 L 589.839 516.97296 L 567.839 516.97296 Z" style="fill:rgb(52.3%,74.1%,85.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-17" d="M 567.839 487.89458 L 589.839 487.89458 L 589.839 502.43377 L 567.839 502.43377 Z" style="fill:rgb(25.4%,56.5%,75.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-18" d="M 567.839 473.35539 L 589.839 473.35539 L 589.839 487.89458 L 567.839 487.89458 Z" style="fill:rgb(98.1%,91.0%,86.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-19" d="M 567.839 458.8162 L 589.839 458.8162 L 589.839 473.35539 L 567.839 473.35539 Z" style="fill:rgb(98.2%,90.8%,86.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-20" d="M 567.839 444.27701 L 589.839 444.27701 L 589.839 458.8162 L 567.839 458.8162 Z" style="fill:rgb(97.6%,93.5%,91.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-21" d="M 567.839 429.73782 L 589.839 429.73782 L 589.839 444.27701 L 567.839 444.27701 Z" style="fill:rgb(86.3%,91.8%,94.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-22" d="M 567.839 415.19863 L 589.839 415.19863 L 589.839 429.73782 L 567.839 429.73782 Z" style="fill:rgb(98.9%,84.2%,75.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-23" d="M 567.839 400.65944 L 589.839 400.65944 L 589.839 415.19863 L 567.839 415.19863 Z" style="fill:rgb(96.9%,71.8%,60.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-24" d="M 567.839 386.12025 L 589.839 386.12025 L 589.839 400.65944 L 567.839 400.65944 Z" style="fill:rgb(89.2%,93.2%,95.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-25" d="M 567.839 371.58106 L 589.839 371.58106 L 589.839 386.12025 L 567.839 386.12025 Z" style="fill:rgb(98.9%,87.3%,80.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-26" d="M 567.839 357.04187 L 589.839 357.04187 L 589.839 371.58106 L 567.839 371.58106 Z" style="fill:rgb(88.4%,92.8%,95.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-27" d="M 567.839 342.50268 L 589.839 342.50268 L 589.839 357.04187 L 567.839 357.04187 Z" style="fill:rgb(71.2%,84.3%,91.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-28" d="M 567.839 327.96349 L 589.839 327.96349 L 589.839 342.50268 L 567.839 342.50268 Z" style="fill:rgb(93.6%,95.3%,96.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-29" d="M 567.839 313.4243 L 589.839 313.4243 L 589.839 327.96349 L 567.839 327.96349 Z" style="fill:rgb(95.8%,65.2%,51.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-30" d="M 567.839 298.88511 L 589.839 298.88511 L 589.839 313.4243 L 567.839 313.4243 Z" style="fill:rgb(98.1%,79.3%,69.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-31" d="M 567.839 284.34592 L 589.839 284.34592 L 589.839 298.88511 L 567.839 298.88511 Z" style="fill:rgb(97.7%,76.7%,66.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-32" d="M 567.839 269.80673 L 589.839 269.80673 L 589.839 284.34592 L 567.839 284.34592 Z" style="fill:rgb(95.5%,64.2%,50.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-33" d="M 567.839 255.26754 L 589.839 255.26754 L 589.839 269.80673 L 567.839 269.80673 Z" style="fill:rgb(94.7%,95.8%,96.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-34" d="M 567.839 240.72835 L 589.839 240.72835 L 589.839 255.26754 L 567.839 255.26754 Z" style="fill:rgb(98.6%,82.0%,73.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-35" d="M 567.839 226.18916 L 589.839 226.18916 L 589.839 240.72835 L 567.839 240.72835 Z" style="fill:rgb(98.1%,79.2%,69.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-36" d="M 567.839 211.64997 L 589.839 211.64997 L 589.839 226.18916 L 567.839 226.18916 Z" style="fill:rgb(96.2%,67.9%,55.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-37" d="M 567.839 197.11078 L 589.839 197.11078 L 589.839 211.64997 L 567.839 211.64997 Z" style="fill:rgb(99.0%,84.3%,76.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-38" d="M 567.839 182.57159 L 589.839 182.57159 L 589.839 197.11078 L 567.839 197.11078 Z" style="fill:rgb(97.5%,94.0%,91.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-39" d="M 567.839 168.0324 L 589.839 168.0324 L 589.839 182.57159 L 567.839 182.57159 Z" style="fill:rgb(92.9%,58.4%,46.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><g class="toytree-Annotation-TileLabel" transform="translate(578.839,137.313)rotate(-90)"><text x="-22.319" y="2.8104999999999993" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:helvetica;font-size:11.0px;font-weight:normal;vertical-align:baseline;white-space:pre">C gene 2</text></g></g><g class="toytree-Annotation-TipTiles" id="t7b16782b172843dba0a406d9f11a1285" style="stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"><path id="TipTile-0" d="M 602.839 735.06081 L 624.839 735.06081 L 624.839 749.6 L 602.839 749.6 Z" style="fill:rgb(99.1%,86.4%,79.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-1" d="M 602.839 720.52162 L 624.839 720.52162 L 624.839 735.06081 L 602.839 735.06081 Z" style="fill:rgb(90.5%,93.9%,95.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-2" d="M 602.839 705.98243 L 624.839 705.98243 L 624.839 720.52162 L 602.839 720.52162 Z" style="fill:rgb(99.2%,86.0%,78.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-3" d="M 602.839 691.44324 L 624.839 691.44324 L 624.839 705.98243 L 602.839 705.98243 Z" style="fill:rgb(94.0%,60.8%,48.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-4" d="M 602.839 676.90405 L 624.839 676.90405 L 624.839 691.44324 L 602.839 691.44324 Z" style="fill:rgb(74.0%,85.8%,91.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-5" d="M 602.839 662.36486 L 624.839 662.36486 L 624.839 676.90405 L 602.839 676.90405 Z" style="fill:rgb(77.2%,87.4%,92.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-6" d="M 602.839 647.82567 L 624.839 647.82567 L 624.839 662.36486 L 602.839 662.36486 Z" style="fill:rgb(21.2%,50.9%,73.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-7" d="M 602.839 633.28648 L 624.839 633.28648 L 624.839 647.82567 L 602.839 647.82567 Z" style="fill:rgb(99.1%,86.4%,78.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-8" d="M 602.839 618.74729 L 624.839 618.74729 L 624.839 633.28648 L 602.839 633.28648 Z" style="fill:rgb(72.1%,13.9%,19.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-9" d="M 602.839 604.2081 L 624.839 604.2081 L 624.839 618.74729 L 602.839 618.74729 Z" style="fill:rgb(85.2%,40.7%,32.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-10" d="M 602.839 589.66891 L 624.839 589.66891 L 624.839 604.2081 L 602.839 604.2081 Z" style="fill:rgb(97.5%,93.8%,91.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-11" d="M 602.839 575.12972 L 624.839 575.12972 L 624.839 589.66891 L 602.839 589.66891 Z" style="fill:rgb(78.7%,88.1%,93.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-12" d="M 602.839 560.59053 L 624.839 560.59053 L 624.839 575.12972 L 602.839 575.12972 Z" style="fill:rgb(19.6%,48.8%,72.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-13" d="M 602.839 546.05134 L 624.839 546.05134 L 624.839 560.59053 L 602.839 560.59053 Z" style="fill:rgb(28.6%,59.1%,77.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-14" d="M 602.839 531.51215 L 624.839 531.51215 L 624.839 546.05134 L 602.839 546.05134 Z" style="fill:rgb(97.8%,92.7%,89.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-15" d="M 602.839 516.97296 L 624.839 516.97296 L 624.839 531.51215 L 602.839 531.51215 Z" style="fill:rgb(45.9%,70.0%,83.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-16" d="M 602.839 502.43377 L 624.839 502.43377 L 624.839 516.97296 L 602.839 516.97296 Z" style="fill:rgb(96.8%,71.6%,59.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-17" d="M 602.839 487.89458 L 624.839 487.89458 L 624.839 502.43377 L 602.839 502.43377 Z" style="fill:rgb(96.4%,69.3%,56.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-18" d="M 602.839 473.35539 L 624.839 473.35539 L 624.839 487.89458 L 602.839 487.89458 Z" style="fill:rgb(89.3%,50.0%,39.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-19" d="M 602.839 458.8162 L 624.839 458.8162 L 624.839 473.35539 L 602.839 473.35539 Z" style="fill:rgb(59.6%,78.5%,87.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-20" d="M 602.839 444.27701 L 624.839 444.27701 L 624.839 458.8162 L 602.839 458.8162 Z" style="fill:rgb(83.9%,90.7%,94.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-21" d="M 602.839 429.73782 L 624.839 429.73782 L 624.839 444.27701 L 602.839 444.27701 Z" style="fill:rgb(98.5%,89.2%,83.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-22" d="M 602.839 415.19863 L 624.839 415.19863 L 624.839 429.73782 L 602.839 429.73782 Z" style="fill:rgb(89.7%,93.5%,95.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-23" d="M 602.839 400.65944 L 624.839 400.65944 L 624.839 415.19863 L 602.839 415.19863 Z" style="fill:rgb(96.9%,96.6%,96.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-24" d="M 602.839 386.12025 L 624.839 386.12025 L 624.839 400.65944 L 602.839 400.65944 Z" style="fill:rgb(54.7%,75.7%,86.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-25" d="M 602.839 371.58106 L 624.839 371.58106 L 624.839 386.12025 L 602.839 386.12025 Z" style="fill:rgb(75.1%,86.3%,92.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-26" d="M 602.839 357.04187 L 624.839 357.04187 L 624.839 371.58106 L 602.839 371.58106 Z" style="fill:rgb(74.9%,86.2%,92.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-27" d="M 602.839 342.50268 L 624.839 342.50268 L 624.839 357.04187 L 602.839 357.04187 Z" style="fill:rgb(95.2%,96.1%,96.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-28" d="M 602.839 327.96349 L 624.839 327.96349 L 624.839 342.50268 L 602.839 342.50268 Z" style="fill:rgb(97.3%,74.2%,63.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-29" d="M 602.839 313.4243 L 624.839 313.4243 L 624.839 327.96349 L 602.839 327.96349 Z" style="fill:rgb(91.5%,94.3%,95.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-30" d="M 602.839 298.88511 L 624.839 298.88511 L 624.839 313.4243 L 602.839 313.4243 Z" style="fill:rgb(86.3%,91.9%,94.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-31" d="M 602.839 284.34592 L 624.839 284.34592 L 624.839 298.88511 L 602.839 298.88511 Z" style="fill:rgb(95.7%,96.3%,96.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-32" d="M 602.839 269.80673 L 624.839 269.80673 L 624.839 284.34592 L 602.839 284.34592 Z" style="fill:rgb(97.5%,93.7%,91.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-33" d="M 602.839 255.26754 L 624.839 255.26754 L 624.839 269.80673 L 602.839 269.80673 Z" style="fill:rgb(98.5%,89.1%,83.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-34" d="M 602.839 240.72835 L 624.839 240.72835 L 624.839 255.26754 L 602.839 255.26754 Z" style="fill:rgb(99.2%,85.6%,77.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-35" d="M 602.839 226.18916 L 624.839 226.18916 L 624.839 240.72835 L 602.839 240.72835 Z" style="fill:rgb(97.6%,76.5%,66.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-36" d="M 602.839 211.64997 L 624.839 211.64997 L 624.839 226.18916 L 602.839 226.18916 Z" style="fill:rgb(96.7%,96.8%,96.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-37" d="M 602.839 197.11078 L 624.839 197.11078 L 624.839 211.64997 L 602.839 211.64997 Z" style="fill:rgb(98.5%,89.1%,83.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-38" d="M 602.839 182.57159 L 624.839 182.57159 L 624.839 197.11078 L 602.839 197.11078 Z" style="fill:rgb(97.8%,77.4%,67.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-39" d="M 602.839 168.0324 L 624.839 168.0324 L 624.839 182.57159 L 602.839 182.57159 Z" style="fill:rgb(83.9%,90.7%,94.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><g class="toytree-Annotation-TileLabel" transform="translate(613.839,134.871)rotate(-90)"><text x="-24.761" y="2.8104999999999993" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:helvetica;font-size:11.0px;font-weight:normal;vertical-align:baseline;white-space:pre">A pigment</text></g></g><g class="toytree-Annotation-TipTiles" id="t632f5548712f4116978277e8646cdcae" style="stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"><path id="TipTile-0" d="M 627.839 735.06081 L 649.839 735.06081 L 649.839 749.6 L 627.839 749.6 Z" style="fill:rgb(95.5%,96.2%,96.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-1" d="M 627.839 720.52162 L 649.839 720.52162 L 649.839 735.06081 L 627.839 735.06081 Z" style="fill:rgb(94.1%,95.6%,96.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-2" d="M 627.839 705.98243 L 649.839 705.98243 L 649.839 720.52162 L 627.839 720.52162 Z" style="fill:rgb(65.7%,81.6%,89.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-3" d="M 627.839 691.44324 L 649.839 691.44324 L 649.839 705.98243 L 627.839 705.98243 Z" style="fill:rgb(24.7%,55.5%,75.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-4" d="M 627.839 676.90405 L 649.839 676.90405 L 649.839 691.44324 L 627.839 691.44324 Z" style="fill:rgb(92.6%,57.6%,45.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-5" d="M 627.839 662.36486 L 649.839 662.36486 L 649.839 676.90405 L 627.839 676.90405 Z" style="fill:rgb(96.3%,68.3%,55.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-6" d="M 627.839 647.82567 L 649.839 647.82567 L 649.839 662.36486 L 627.839 662.36486 Z" style="fill:rgb(96.4%,68.8%,56.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-7" d="M 627.839 633.28648 L 649.839 633.28648 L 649.839 647.82567 L 627.839 647.82567 Z" style="fill:rgb(97.1%,95.6%,94.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-8" d="M 627.839 618.74729 L 649.839 618.74729 L 649.839 633.28648 L 627.839 633.28648 Z" style="fill:rgb(4.5%,23.7%,44.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-9" d="M 627.839 604.2081 L 649.839 604.2081 L 649.839 618.74729 L 627.839 618.74729 Z" style="fill:rgb(18.8%,47.7%,71.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-10" d="M 627.839 589.66891 L 649.839 589.66891 L 649.839 604.2081 L 627.839 604.2081 Z" style="fill:rgb(74.2%,85.9%,91.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-11" d="M 627.839 575.12972 L 649.839 575.12972 L 649.839 589.66891 L 627.839 589.66891 Z" style="fill:rgb(87.7%,92.5%,95.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-12" d="M 627.839 560.59053 L 649.839 560.59053 L 649.839 575.12972 L 627.839 575.12972 Z" style="fill:rgb(98.0%,91.5%,87.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-13" d="M 627.839 546.05134 L 649.839 546.05134 L 649.839 560.59053 L 627.839 560.59053 Z" style="fill:rgb(98.0%,78.4%,68.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-14" d="M 627.839 531.51215 L 649.839 531.51215 L 649.839 546.05134 L 627.839 546.05134 Z" style="fill:rgb(82.5%,90.1%,94.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-15" d="M 627.839 516.97296 L 649.839 516.97296 L 649.839 531.51215 L 627.839 531.51215 Z" style="fill:rgb(96.4%,96.7%,96.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-16" d="M 627.839 502.43377 L 649.839 502.43377 L 649.839 516.97296 L 627.839 516.97296 Z" style="fill:rgb(60.1%,78.7%,87.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-17" d="M 627.839 487.89458 L 649.839 487.89458 L 649.839 502.43377 L 627.839 502.43377 Z" style="fill:rgb(23.8%,54.4%,74.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-18" d="M 627.839 473.35539 L 649.839 473.35539 L 649.839 487.89458 L 627.839 487.89458 Z" style="fill:rgb(91.3%,94.2%,95.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-19" d="M 627.839 458.8162 L 649.839 458.8162 L 649.839 473.35539 L 627.839 473.35539 Z" style="fill:rgb(98.2%,90.7%,86.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-20" d="M 627.839 444.27701 L 649.839 444.27701 L 649.839 458.8162 L 627.839 458.8162 Z" style="fill:rgb(94.6%,95.8%,96.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-21" d="M 627.839 429.73782 L 649.839 429.73782 L 649.839 444.27701 L 627.839 444.27701 Z" style="fill:rgb(71.3%,84.4%,91.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-22" d="M 627.839 415.19863 L 649.839 415.19863 L 649.839 429.73782 L 627.839 429.73782 Z" style="fill:rgb(97.8%,77.3%,67.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-23" d="M 627.839 400.65944 L 649.839 400.65944 L 649.839 415.19863 L 627.839 415.19863 Z" style="fill:rgb(96.0%,66.4%,53.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-24" d="M 627.839 386.12025 L 649.839 386.12025 L 649.839 400.65944 L 627.839 400.65944 Z" style="fill:rgb(94.0%,95.5%,96.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-25" d="M 627.839 371.58106 L 649.839 371.58106 L 649.839 386.12025 L 627.839 386.12025 Z" style="fill:rgb(98.9%,87.2%,80.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-26" d="M 627.839 357.04187 L 649.839 357.04187 L 649.839 371.58106 L 627.839 371.58106 Z" style="fill:rgb(97.0%,96.3%,95.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-27" d="M 627.839 342.50268 L 649.839 342.50268 L 649.839 357.04187 L 627.839 357.04187 Z" style="fill:rgb(80.0%,88.8%,93.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-28" d="M 627.839 327.96349 L 649.839 327.96349 L 649.839 342.50268 L 627.839 342.50268 Z" style="fill:rgb(89.0%,93.1%,95.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-29" d="M 627.839 313.4243 L 649.839 313.4243 L 649.839 327.96349 L 627.839 327.96349 Z" style="fill:rgb(94.8%,62.6%,49.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-30" d="M 627.839 298.88511 L 649.839 298.88511 L 649.839 313.4243 L 627.839 313.4243 Z" style="fill:rgb(98.5%,89.4%,84.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-31" d="M 627.839 284.34592 L 649.839 284.34592 L 649.839 298.88511 L 627.839 298.88511 Z" style="fill:rgb(99.1%,85.1%,77.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-32" d="M 627.839 269.80673 L 649.839 269.80673 L 649.839 284.34592 L 627.839 284.34592 Z" style="fill:rgb(95.9%,65.9%,52.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-33" d="M 627.839 255.26754 L 649.839 255.26754 L 649.839 269.80673 L 627.839 269.80673 Z" style="fill:rgb(97.3%,94.8%,93.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-34" d="M 627.839 240.72835 L 649.839 240.72835 L 649.839 255.26754 L 627.839 255.26754 Z" style="fill:rgb(97.9%,91.9%,88.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-35" d="M 627.839 226.18916 L 649.839 226.18916 L 649.839 240.72835 L 627.839 240.72835 Z" style="fill:rgb(98.4%,89.6%,84.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-36" d="M 627.839 211.64997 L 649.839 211.64997 L 649.839 226.18916 L 627.839 226.18916 Z" style="fill:rgb(95.7%,64.8%,51.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-37" d="M 627.839 197.11078 L 649.839 197.11078 L 649.839 211.64997 L 627.839 211.64997 Z" style="fill:rgb(99.2%,85.8%,77.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-38" d="M 627.839 182.57159 L 649.839 182.57159 L 649.839 197.11078 L 627.839 197.11078 Z" style="fill:rgb(98.0%,91.7%,88.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-39" d="M 627.839 168.0324 L 649.839 168.0324 L 649.839 182.57159 L 627.839 182.57159 Z" style="fill:rgb(95.8%,65.4%,51.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><g class="toytree-Annotation-TileLabel" transform="translate(638.839,134.569)rotate(-90)"><text x="-25.0635" y="2.8104999999999993" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:helvetica;font-size:11.0px;font-weight:normal;vertical-align:baseline;white-space:pre">C pigment</text></g></g><g class="toytree-Annotation-TipTiles" id="t003f36609d3944d8bbecd665dde63967" style="stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"><path id="TipTile-0" d="M 662.839 735.06081 L 684.839 735.06081 L 684.839 749.6 L 662.839 749.6 Z" style="fill:rgb(98.4%,89.5%,84.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-1" d="M 662.839 720.52162 L 684.839 720.52162 L 684.839 735.06081 L 662.839 735.06081 Z" style="fill:rgb(91.7%,94.4%,95.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-2" d="M 662.839 705.98243 L 684.839 705.98243 L 684.839 720.52162 L 662.839 720.52162 Z" style="fill:rgb(99.1%,86.3%,78.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-3" d="M 662.839 691.44324 L 684.839 691.44324 L 684.839 705.98243 L 662.839 705.98243 Z" style="fill:rgb(94.1%,61.1%,48.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-4" d="M 662.839 676.90405 L 684.839 676.90405 L 684.839 691.44324 L 662.839 691.44324 Z" style="fill:rgb(71.7%,84.6%,91.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-5" d="M 662.839 662.36486 L 684.839 662.36486 L 684.839 676.90405 L 662.839 676.90405 Z" style="fill:rgb(97.2%,95.5%,94.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-6" d="M 662.839 647.82567 L 684.839 647.82567 L 684.839 662.36486 L 662.839 662.36486 Z" style="fill:rgb(22.8%,53.0%,74.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-7" d="M 662.839 633.28648 L 684.839 633.28648 L 684.839 647.82567 L 662.839 647.82567 Z" style="fill:rgb(97.5%,75.8%,65.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-8" d="M 662.839 618.74729 L 684.839 618.74729 L 684.839 633.28648 L 662.839 633.28648 Z" style="fill:rgb(82.9%,35.7%,29.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-9" d="M 662.839 604.2081 L 684.839 604.2081 L 684.839 618.74729 L 662.839 618.74729 Z" style="fill:rgb(96.2%,67.9%,55.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-10" d="M 662.839 589.66891 L 684.839 589.66891 L 684.839 604.2081 L 662.839 604.2081 Z" style="fill:rgb(98.1%,90.9%,86.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-11" d="M 662.839 575.12972 L 684.839 575.12972 L 684.839 589.66891 L 662.839 589.66891 Z" style="fill:rgb(87.5%,92.4%,95.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-12" d="M 662.839 560.59053 L 684.839 560.59053 L 684.839 575.12972 L 662.839 575.12972 Z" style="fill:rgb(20.4%,49.8%,72.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-13" d="M 662.839 546.05134 L 684.839 546.05134 L 684.839 560.59053 L 662.839 560.59053 Z" style="fill:rgb(48.4%,71.6%,84.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-14" d="M 662.839 531.51215 L 684.839 531.51215 L 684.839 546.05134 L 662.839 546.05134 Z" style="fill:rgb(94.4%,95.7%,96.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-15" d="M 662.839 516.97296 L 684.839 516.97296 L 684.839 531.51215 L 662.839 531.51215 Z" style="fill:rgb(53.4%,74.8%,85.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-16" d="M 662.839 502.43377 L 684.839 502.43377 L 684.839 516.97296 L 662.839 516.97296 Z" style="fill:rgb(94.3%,61.6%,48.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-17" d="M 662.839 487.89458 L 684.839 487.89458 L 684.839 502.43377 L 662.839 502.43377 Z" style="fill:rgb(97.1%,73.0%,61.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-18" d="M 662.839 473.35539 L 684.839 473.35539 L 684.839 487.89458 L 662.839 487.89458 Z" style="fill:rgb(82.9%,35.6%,29.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-19" d="M 662.839 458.8162 L 684.839 458.8162 L 684.839 473.35539 L 662.839 473.35539 Z" style="fill:rgb(55.4%,76.1%,86.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-20" d="M 662.839 444.27701 L 684.839 444.27701 L 684.839 458.8162 L 662.839 458.8162 Z" style="fill:rgb(66.9%,82.2%,89.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-21" d="M 662.839 429.73782 L 684.839 429.73782 L 684.839 444.27701 L 662.839 444.27701 Z" style="fill:rgb(98.7%,82.9%,74.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-22" d="M 662.839 415.19863 L 684.839 415.19863 L 684.839 429.73782 L 662.839 429.73782 Z" style="fill:rgb(92.4%,94.7%,96.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-23" d="M 662.839 400.65944 L 684.839 400.65944 L 684.839 415.19863 L 662.839 415.19863 Z" style="fill:rgb(98.9%,87.5%,80.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-24" d="M 662.839 386.12025 L 684.839 386.12025 L 684.839 400.65944 L 662.839 400.65944 Z" style="fill:rgb(37.1%,64.5%,80.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-25" d="M 662.839 371.58106 L 684.839 371.58106 L 684.839 386.12025 L 662.839 386.12025 Z" style="fill:rgb(89.8%,93.5%,95.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-26" d="M 662.839 357.04187 L 684.839 357.04187 L 684.839 371.58106 L 662.839 371.58106 Z" style="fill:rgb(40.8%,66.8%,81.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-27" d="M 662.839 342.50268 L 684.839 342.50268 L 684.839 357.04187 L 662.839 357.04187 Z" style="fill:rgb(96.6%,96.7%,96.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-28" d="M 662.839 327.96349 L 684.839 327.96349 L 684.839 342.50268 L 662.839 342.50268 Z" style="fill:rgb(98.5%,81.8%,72.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-29" d="M 662.839 313.4243 L 684.839 313.4243 L 684.839 327.96349 L 662.839 327.96349 Z" style="fill:rgb(97.6%,93.5%,91.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-30" d="M 662.839 298.88511 L 684.839 298.88511 L 684.839 313.4243 L 662.839 313.4243 Z" style="fill:rgb(72.9%,85.2%,91.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-31" d="M 662.839 284.34592 L 684.839 284.34592 L 684.839 298.88511 L 662.839 298.88511 Z" style="fill:rgb(89.4%,93.3%,95.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-32" d="M 662.839 269.80673 L 684.839 269.80673 L 684.839 284.34592 L 662.839 284.34592 Z" style="fill:rgb(92.5%,94.8%,96.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-33" d="M 662.839 255.26754 L 684.839 255.26754 L 684.839 269.80673 L 662.839 269.80673 Z" style="fill:rgb(98.5%,89.4%,84.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-34" d="M 662.839 240.72835 L 684.839 240.72835 L 684.839 255.26754 L 662.839 255.26754 Z" style="fill:rgb(99.1%,86.6%,79.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-35" d="M 662.839 226.18916 L 684.839 226.18916 L 684.839 240.72835 L 662.839 240.72835 Z" style="fill:rgb(97.8%,77.5%,67.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-36" d="M 662.839 211.64997 L 684.839 211.64997 L 684.839 226.18916 L 662.839 226.18916 Z" style="fill:rgb(98.4%,89.5%,84.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-37" d="M 662.839 197.11078 L 684.839 197.11078 L 684.839 211.64997 L 662.839 211.64997 Z" style="fill:rgb(98.5%,89.1%,83.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-38" d="M 662.839 182.57159 L 684.839 182.57159 L 684.839 197.11078 L 662.839 197.11078 Z" style="fill:rgb(97.1%,73.1%,61.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-39" d="M 662.839 168.0324 L 684.839 168.0324 L 684.839 182.57159 L 662.839 182.57159 Z" style="fill:rgb(66.5%,81.9%,89.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><g class="toytree-Annotation-TileLabel" transform="translate(673.839,141.906)rotate(-90)"><text x="-17.726499999999998" y="2.8104999999999993" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:helvetica;font-size:11.0px;font-weight:normal;vertical-align:baseline;white-space:pre">Color a</text></g></g><g class="toytree-Annotation-TipTiles" id="t3401f68cdbfd41378e050d223be0103a" style="stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"><path id="TipTile-0" d="M 687.839 735.06081 L 709.839 735.06081 L 709.839 749.6 L 687.839 749.6 Z" style="fill:rgb(91.8%,94.5%,95.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-1" d="M 687.839 720.52162 L 709.839 720.52162 L 709.839 735.06081 L 687.839 735.06081 Z" style="fill:rgb(95.2%,96.1%,96.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-2" d="M 687.839 705.98243 L 709.839 705.98243 L 709.839 720.52162 L 687.839 720.52162 Z" style="fill:rgb(82.2%,89.9%,94.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-3" d="M 687.839 691.44324 L 709.839 691.44324 L 709.839 705.98243 L 687.839 705.98243 Z" style="fill:rgb(22.8%,53.1%,74.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-4" d="M 687.839 676.90405 L 709.839 676.90405 L 709.839 691.44324 L 687.839 691.44324 Z" style="fill:rgb(92.5%,57.3%,45.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-5" d="M 687.839 662.36486 L 709.839 662.36486 L 709.839 676.90405 L 687.839 676.90405 Z" style="fill:rgb(95.9%,65.8%,52.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-6" d="M 687.839 647.82567 L 709.839 647.82567 L 709.839 662.36486 L 687.839 662.36486 Z" style="fill:rgb(96.4%,68.9%,56.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-7" d="M 687.839 633.28648 L 709.839 633.28648 L 709.839 647.82567 L 687.839 647.82567 Z" style="fill:rgb(93.8%,95.4%,96.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-8" d="M 687.839 618.74729 L 709.839 618.74729 L 709.839 633.28648 L 687.839 633.28648 Z" style="fill:rgb(2.6%,20.0%,39.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-9" d="M 687.839 604.2081 L 709.839 604.2081 L 709.839 618.74729 L 687.839 618.74729 Z" style="fill:rgb(21.0%,50.7%,72.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-10" d="M 687.839 589.66891 L 709.839 589.66891 L 709.839 604.2081 L 687.839 604.2081 Z" style="fill:rgb(73.6%,85.6%,91.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-11" d="M 687.839 575.12972 L 709.839 575.12972 L 709.839 589.66891 L 687.839 589.66891 Z" style="fill:rgb(97.1%,95.6%,94.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-12" d="M 687.839 560.59053 L 709.839 560.59053 L 709.839 575.12972 L 687.839 575.12972 Z" style="fill:rgb(95.0%,63.2%,49.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-13" d="M 687.839 546.05134 L 709.839 546.05134 L 709.839 560.59053 L 687.839 560.59053 Z" style="fill:rgb(87.1%,44.9%,35.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-14" d="M 687.839 531.51215 L 709.839 531.51215 L 709.839 546.05134 L 687.839 546.05134 Z" style="fill:rgb(75.5%,86.5%,92.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-15" d="M 687.839 516.97296 L 709.839 516.97296 L 709.839 531.51215 L 687.839 531.51215 Z" style="fill:rgb(98.9%,87.2%,80.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-16" d="M 687.839 502.43377 L 709.839 502.43377 L 709.839 516.97296 L 687.839 516.97296 Z" style="fill:rgb(52.3%,74.1%,85.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-17" d="M 687.839 487.89458 L 709.839 487.89458 L 709.839 502.43377 L 687.839 502.43377 Z" style="fill:rgb(30.7%,60.4%,78.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-18" d="M 687.839 473.35539 L 709.839 473.35539 L 709.839 487.89458 L 687.839 487.89458 Z" style="fill:rgb(81.2%,89.4%,93.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-19" d="M 687.839 458.8162 L 709.839 458.8162 L 709.839 473.35539 L 687.839 473.35539 Z" style="fill:rgb(99.0%,86.8%,79.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-20" d="M 687.839 444.27701 L 709.839 444.27701 L 709.839 458.8162 L 687.839 458.8162 Z" style="fill:rgb(96.2%,96.5%,96.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-21" d="M 687.839 429.73782 L 709.839 429.73782 L 709.839 444.27701 L 687.839 444.27701 Z" style="fill:rgb(75.4%,86.5%,92.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-22" d="M 687.839 415.19863 L 709.839 415.19863 L 709.839 429.73782 L 687.839 429.73782 Z" style="fill:rgb(97.7%,76.7%,66.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-23" d="M 687.839 400.65944 L 709.839 400.65944 L 709.839 415.19863 L 687.839 415.19863 Z" style="fill:rgb(98.8%,83.2%,74.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-24" d="M 687.839 386.12025 L 709.839 386.12025 L 709.839 400.65944 L 687.839 400.65944 Z" style="fill:rgb(97.8%,92.7%,89.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-25" d="M 687.839 371.58106 L 709.839 371.58106 L 709.839 386.12025 L 687.839 386.12025 Z" style="fill:rgb(99.0%,84.4%,76.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-26" d="M 687.839 357.04187 L 709.839 357.04187 L 709.839 371.58106 L 687.839 371.58106 Z" style="fill:rgb(98.0%,91.7%,88.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-27" d="M 687.839 342.50268 L 709.839 342.50268 L 709.839 357.04187 L 687.839 357.04187 Z" style="fill:rgb(87.6%,92.5%,95.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-28" d="M 687.839 327.96349 L 709.839 327.96349 L 709.839 342.50268 L 687.839 342.50268 Z" style="fill:rgb(92.1%,94.6%,96.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-29" d="M 687.839 313.4243 L 709.839 313.4243 L 709.839 327.96349 L 687.839 327.96349 Z" style="fill:rgb(96.7%,70.7%,58.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-30" d="M 687.839 298.88511 L 709.839 298.88511 L 709.839 313.4243 L 687.839 313.4243 Z" style="fill:rgb(99.2%,86.2%,78.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-31" d="M 687.839 284.34592 L 709.839 284.34592 L 709.839 298.88511 L 687.839 298.88511 Z" style="fill:rgb(99.1%,86.3%,78.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-32" d="M 687.839 269.80673 L 709.839 269.80673 L 709.839 284.34592 L 687.839 284.34592 Z" style="fill:rgb(99.0%,87.1%,80.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-33" d="M 687.839 255.26754 L 709.839 255.26754 L 709.839 269.80673 L 687.839 269.80673 Z" style="fill:rgb(89.7%,93.5%,95.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-34" d="M 687.839 240.72835 L 709.839 240.72835 L 709.839 255.26754 L 687.839 255.26754 Z" style="fill:rgb(91.9%,94.5%,95.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-35" d="M 687.839 226.18916 L 709.839 226.18916 L 709.839 240.72835 L 687.839 240.72835 Z" style="fill:rgb(96.9%,96.5%,96.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-36" d="M 687.839 211.64997 L 709.839 211.64997 L 709.839 226.18916 L 687.839 226.18916 Z" style="fill:rgb(97.0%,72.5%,60.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-37" d="M 687.839 197.11078 L 709.839 197.11078 L 709.839 211.64997 L 687.839 211.64997 Z" style="fill:rgb(98.1%,91.0%,86.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-38" d="M 687.839 182.57159 L 709.839 182.57159 L 709.839 197.11078 L 687.839 197.11078 Z" style="fill:rgb(91.6%,94.4%,95.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-39" d="M 687.839 168.0324 L 709.839 168.0324 L 709.839 182.57159 L 687.839 182.57159 Z" style="fill:rgb(97.9%,78.2%,68.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><g class="toytree-Annotation-TileLabel" transform="translate(698.839,141.906)rotate(-90)"><text x="-17.726499999999998" y="2.8104999999999993" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:helvetica;font-size:11.0px;font-weight:normal;vertical-align:baseline;white-space:pre">Color b</text></g></g><g class="toytree-mark-Toytree" id="t2fd1316611e944f3bae61307fc6208ab"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 146.1 729.6 L 146.1 742.3 L 367.8 742.3" id="42,0" style=""></path><path d="M 177.7 716.9 L 177.7 727.8 L 367.8 727.8" id="41,1" style=""></path><path d="M 209.4 706.0 L 209.4 713.3 L 367.8 713.3" id="40,2" style=""></path><path d="M 209.4 706.0 L 209.4 698.7 L 367.8 698.7" id="40,3" style=""></path><path d="M 177.7 667.8 L 177.7 684.2 L 367.8 684.2" id="45,4" style=""></path><path d="M 241.1 662.4 L 241.1 669.6 L 367.8 669.6" id="43,5" style=""></path><path d="M 241.1 662.4 L 241.1 655.1 L 367.8 655.1" id="43,6" style=""></path><path d="M 209.4 651.5 L 209.4 640.6 L 367.8 640.6" id="44,7" style=""></path><path d="M 241.1 618.7 L 241.1 626.0 L 367.8 626.0" id="46,8" style=""></path><path d="M 241.1 618.7 L 241.1 611.5 L 367.8 611.5" id="46,9" style=""></path><path d="M 209.4 607.8 L 209.4 596.9 L 367.8 596.9" id="47,10" style=""></path><path d="M 272.8 571.5 L 272.8 582.4 L 367.8 582.4" id="49,11" style=""></path><path d="M 304.5 560.6 L 304.5 567.9 L 367.8 567.9" id="48,12" style=""></path><path d="M 304.5 560.6 L 304.5 553.3 L 367.8 553.3" id="48,13" style=""></path><path d="M 241.1 555.1 L 241.1 538.8 L 367.8 538.8" id="50,14" style=""></path><path d="M 241.1 513.3 L 241.1 524.2 L 367.8 524.2" id="52,15" style=""></path><path d="M 272.8 502.4 L 272.8 509.7 L 367.8 509.7" id="51,16" style=""></path><path d="M 272.8 502.4 L 272.8 495.2 L 367.8 495.2" id="51,17" style=""></path><path d="M 114.4 464.3 L 114.4 480.6 L 367.8 480.6" id="59,18" style=""></path><path d="M 177.7 458.8 L 177.7 466.1 L 367.8 466.1" id="57,19" style=""></path><path d="M 177.7 458.8 L 177.7 451.5 L 367.8 451.5" id="57,20" style=""></path><path d="M 146.1 447.9 L 146.1 437.0 L 367.8 437.0" id="58,21" style=""></path><path d="M 146.1 415.2 L 146.1 422.5 L 367.8 422.5" id="61,22" style=""></path><path d="M 146.1 415.2 L 146.1 407.9 L 367.8 407.9" id="61,23" style=""></path><path d="M 177.7 386.1 L 177.7 393.4 L 367.8 393.4" id="62,24" style=""></path><path d="M 177.7 386.1 L 177.7 378.9 L 367.8 378.9" id="62,25" style=""></path><path d="M 177.7 357.0 L 177.7 364.3 L 367.8 364.3" id="63,26" style=""></path><path d="M 177.7 357.0 L 177.7 349.8 L 367.8 349.8" id="63,27" style=""></path><path d="M 146.1 290.4 L 146.1 335.2 L 367.8 335.2" id="74,28" style=""></path><path d="M 209.4 286.6 L 209.4 320.7 L 367.8 320.7" id="72,29" style=""></path><path d="M 336.2 298.9 L 336.2 306.2 L 367.8 306.2" id="66,30" style=""></path><path d="M 336.2 298.9 L 336.2 291.6 L 367.8 291.6" id="66,31" style=""></path><path d="M 304.5 288.0 L 304.5 277.1 L 367.8 277.1" id="67,32" style=""></path><path d="M 272.8 275.3 L 272.8 262.5 L 367.8 262.5" id="68,33" style=""></path><path d="M 304.5 240.7 L 304.5 248.0 L 367.8 248.0" id="69,34" style=""></path><path d="M 304.5 240.7 L 304.5 233.5 L 367.8 233.5" id="69,35" style=""></path><path d="M 272.8 229.8 L 272.8 218.9 L 367.8 218.9" id="70,36" style=""></path><path d="M 177.7 245.5 L 177.7 204.4 L 367.8 204.4" id="73,37" style=""></path><path d="M 146.1 182.6 L 146.1 189.8 L 367.8 189.8" id="75,38" style=""></path><path d="M 146.1 182.6 L 146.1 175.3 L 367.8 175.3" id="75,39" style=""></path><path d="M 177.7 716.9 L 177.7 706.0 L 209.4 706.0" id="41,40" style=""></path><path d="M 146.1 729.6 L 146.1 716.9 L 177.7 716.9" id="42,41" style=""></path><path d="M 114.4 674.5 L 114.4 729.6 L 146.1 729.6" id="56,42" style=""></path><path d="M 209.4 651.5 L 209.4 662.4 L 241.1 662.4" id="44,43" style=""></path><path d="M 177.7 667.8 L 177.7 651.5 L 209.4 651.5" id="45,44" style=""></path><path d="M 146.1 619.4 L 146.1 667.8 L 177.7 667.8" id="55,45" style=""></path><path d="M 209.4 607.8 L 209.4 618.7 L 241.1 618.7" id="47,46" style=""></path><path d="M 177.7 571.0 L 177.7 607.8 L 209.4 607.8" id="54,47" style=""></path><path d="M 272.8 571.5 L 272.8 560.6 L 304.5 560.6" id="49,48" style=""></path><path d="M 241.1 555.1 L 241.1 571.5 L 272.8 571.5" id="50,49" style=""></path><path d="M 209.4 534.2 L 209.4 555.1 L 241.1 555.1" id="53,50" style=""></path><path d="M 241.1 513.3 L 241.1 502.4 L 272.8 502.4" id="52,51" style=""></path><path d="M 209.4 534.2 L 209.4 513.3 L 241.1 513.3" id="53,52" style=""></path><path d="M 177.7 571.0 L 177.7 534.2 L 209.4 534.2" id="54,53" style=""></path><path d="M 146.1 619.4 L 146.1 571.0 L 177.7 571.0" id="55,54" style=""></path><path d="M 114.4 674.5 L 114.4 619.4 L 146.1 619.4" id="56,55" style=""></path><path d="M 82.7 569.4 L 82.7 674.5 L 114.4 674.5" id="60,56" style=""></path><path d="M 146.1 447.9 L 146.1 458.8 L 177.7 458.8" id="58,57" style=""></path><path d="M 114.4 464.3 L 114.4 447.9 L 146.1 447.9" id="59,58" style=""></path><path d="M 82.7 569.4 L 82.7 464.3 L 114.4 464.3" id="60,59" style=""></path><path d="M 51.0 442.2 L 51.0 569.4 L 82.7 569.4" id="78,60" style=""></path><path d="M 114.4 393.4 L 114.4 415.2 L 146.1 415.2" id="65,61" style=""></path><path d="M 146.1 371.6 L 146.1 386.1 L 177.7 386.1" id="64,62" style=""></path><path d="M 146.1 371.6 L 146.1 357.0 L 177.7 357.0" id="64,63" style=""></path><path d="M 114.4 393.4 L 114.4 371.6 L 146.1 371.6" id="65,64" style=""></path><path d="M 82.7 314.9 L 82.7 393.4 L 114.4 393.4" id="77,65" style=""></path><path d="M 304.5 288.0 L 304.5 298.9 L 336.2 298.9" id="67,66" style=""></path><path d="M 272.8 275.3 L 272.8 288.0 L 304.5 288.0" id="68,67" style=""></path><path d="M 241.1 252.5 L 241.1 275.3 L 272.8 275.3" id="71,68" style=""></path><path d="M 272.8 229.8 L 272.8 240.7 L 304.5 240.7" id="70,69" style=""></path><path d="M 241.1 252.5 L 241.1 229.8 L 272.8 229.8" id="71,70" style=""></path><path d="M 209.4 286.6 L 209.4 252.5 L 241.1 252.5" id="72,71" style=""></path><path d="M 177.7 245.5 L 177.7 286.6 L 209.4 286.6" id="73,72" style=""></path><path d="M 146.1 290.4 L 146.1 245.5 L 177.7 245.5" id="74,73" style=""></path><path d="M 114.4 236.5 L 114.4 290.4 L 146.1 290.4" id="76,74" style=""></path><path d="M 114.4 236.5 L 114.4 182.6 L 146.1 182.6" id="76,75" style=""></path><path d="M 82.7 314.9 L 82.7 236.5 L 114.4 236.5" id="77,76" style=""></path><path d="M 51.0 442.2 L 51.0 314.9 L 82.7 314.9" id="78,77" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:11px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(367.839,742.33)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(367.839,727.791)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(367.839,713.252)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(367.839,698.713)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(367.839,684.174)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(367.839,669.634)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(367.839,655.095)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(367.839,640.556)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(367.839,626.017)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(367.839,611.478)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(367.839,596.939)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(367.839,582.399)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(367.839,567.86)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(367.839,553.321)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(367.839,538.782)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(367.839,524.243)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(367.839,509.703)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(367.839,495.164)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(367.839,480.625)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(367.839,466.086)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(367.839,451.547)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(367.839,437.007)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(367.839,422.468)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(367.839,407.929)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(367.839,393.39)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(367.839,378.851)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(367.839,364.311)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(367.839,349.772)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(367.839,335.233)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r28</text></g><g class="toytree-TipLabel" transform="translate(367.839,320.694)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r29</text></g><g class="toytree-TipLabel" transform="translate(367.839,306.155)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r30</text></g><g class="toytree-TipLabel" transform="translate(367.839,291.616)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r31</text></g><g class="toytree-TipLabel" transform="translate(367.839,277.076)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r32</text></g><g class="toytree-TipLabel" transform="translate(367.839,262.537)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r33</text></g><g class="toytree-TipLabel" transform="translate(367.839,247.998)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r34</text></g><g class="toytree-TipLabel" transform="translate(367.839,233.459)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r35</text></g><g class="toytree-TipLabel" transform="translate(367.839,218.92)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r36</text></g><g class="toytree-TipLabel" transform="translate(367.839,204.38)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r37</text></g><g class="toytree-TipLabel" transform="translate(367.839,189.841)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r38</text></g><g class="toytree-TipLabel" transform="translate(367.839,175.302)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r39</text></g></g></g><g id="ted0acc6f61f8476a83ff62fec32a7ab2" class="toytree-Annotation-ColorScale" transform="translate(119.41914963748869,72.77499662271971)"><rect style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.75;fill:url(#ted0acc6f61f8476a83ff62fec32a7ab2-gradient-0)" x="0" y="0" width="180.0" height="12.0"></rect><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="0.0" y1="12.0" x2="0.0" y2="17.0"></line><g transform="translate(0.0,17.0)"><text x="-5.334" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-3</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="90.0" y1="12.0" x2="90.0" y2="17.0"></line><g transform="translate(90.0,17.0)"><text x="-3.3360000000000003" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="180.0" y1="12.0" x2="180.0" y2="17.0"></line><g transform="translate(180.0,17.0)"><text x="-3.3360000000000003" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(90.0,-15.575)"><text x="-107.688" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Within-column SD from species mean</text></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


**A** denotes anthocyanin and **C** carotenoid; numbered genes correspond to the first two structural genes in each pathway. All gene columns except “TF leaf” show flower expression. Compare the coordinated flower TF, structural-gene, pigment, and color patterns with the weaker leaf pattern and the null TF. Co-occurrence of patterns is descriptive evidence, not a test of a regulatory mechanism.

## The TF–pathway relationship we want to detect

Each point below is one species, using the **generating population values**. The candidate TF increases with the anthocyanin pathway score and decreases with the carotenoid score. These opposing slopes are the fundamental association of interest. They are deliberately strong and visually clear in this introductory simulation; the example has not been selected by searching for a significant result.

The scatterplots do not account for shared ancestry. Related species can resemble one another, so 40 plotted species do not provide 40 independent evolutionary contrasts. Multivariate PGLS estimates both slopes with a phylogenetic residual covariance and allows residual association between pathways. Repeated changes in separate clades can provide more information than one deep split, but their number and placement affect precision.

The first fit uses only `~ tf_flower`: it accounts for ancestry and response residual covariance, **not every biological or technical confounder**. For the empirical study, we would specify a small, biologically justified set of measured covariates in the formula—for example developmental stage, assay batch, or leaf TF expression when the question is flower-specific expression conditional on leaf expression. Their effects would then be estimated alongside the flower TF effect. A nearly redundant TF can make separate effects difficult to identify, and a batch perfectly aligned with a clade cannot be resolved merely by adding predictors. With about 40 species, including every candidate gene as a covariate would overfit.

Predictor measurement error, unknown confounders, and a causal distinction between direct and indirect regulation require additional assumptions or extensions. Pathway expression should not automatically be adjusted away when estimating a TF's total association with pigments, because it may lie on the intervening biological pathway. Here the data-generating model supplies a clean baseline before those harder questions.


```python
# Compare both pathway scores with the same TF predictor before fitting.
scatter_canvas = toyplot.Canvas(width=760, height=330)
colors = ["darkcyan", "salmon"]
for idx, response in enumerate(responses):
    axis = scatter_canvas.cartesian(
        bounds=(55 + 380 * idx, 345 + 380 * idx, 35, 280),
        xlabel="TF population expression", ylabel=response.replace("_", " "),
    )
    axis.y.ticks.labels.angle = -90
    axis.scatterplot(population.tf_flower, population[response], color=colors[idx], size=6)
scatter_canvas
```




<div class="toyplot" id="taef4163b91a14531abee094d2e2a6d06" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="760.0px" height="330.0px" viewBox="0 0 760.0 330.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t4a53ff40aba343a0ac4a290849429296"><g class="toyplot-coordinates-Cartesian" id="t611a8c97b1b648c59c3e4d7ee588933f"><clipPath id="t624da0a0636c42b780db77185648fc61"><rect x="45.0" y="25.0" width="310.0" height="265.0"></rect></clipPath><g clip-path="url(#t624da0a0636c42b780db77185648fc61)"><g class="toyplot-mark-Point" id="t969c3ea8977549ecb4ab81c3a3661bc4"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(237.68090369832566, 162.01600965089818)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(212.21144174659315, 188.66383021027352)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(286.0033593142435, 157.83444373872408)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(288.4272523992315, 110.9032164675578)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(153.3898640426955, 203.52230017845866)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(110.54240924719534, 210.73512538761022)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(57.93918918918917, 277.3677969182695)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(190.1661531894053, 155.3843206226207)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(342.0608108108109, 62.404545243613775)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(336.3940291930223, 96.59413019035323)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(234.3212335357703, 158.1895915284399)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(182.11738313770167, 209.31489383251701)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(104.4692777094373, 273.630772945695)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(103.68520241721744, 277.2370852324567)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(221.4547477914038, 169.36946642151486)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(137.83288943795358, 263.58871800597007)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(279.58560589119475, 104.65180410887842)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(296.41314765814684, 114.81746494058571)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(243.51733943109826, 102.82113084798362)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(110.1111841103793, 242.58287743474745)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(129.2688065285507, 209.78158274350687)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(232.76910958890724, 142.1409869818645)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(171.96555221016789, 193.40039172365897)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(163.3921834010011, 212.03841186078415)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(157.38058029718673, 264.09495967258357)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(167.1379438208333, 216.53050087851224)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(187.89416250701373, 207.14853110971984)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(221.31148800921036, 167.38765119928894)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(217.41836682078508, 141.04580141184616)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(146.8622467956435, 222.27030678174964)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(153.37095999302463, 241.72083532524047)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(162.75989361083447, 236.75082276250905)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(177.22526611282575, 191.4774755726479)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(206.21920932944673, 192.77017379102506)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(211.02844794536819, 168.58084308876138)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(186.88017075923764, 178.89641047808718)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(171.757643566133, 215.33149575398397)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(174.38279856743856, 177.0437767797178)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(225.0298168912164, 152.66978469737927)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(177.2054353527058, 219.66066822500795)"><circle r="3.0"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="t75478e72c96b4672b0a231106719a64f" transform="translate(55.0,280.0)translate(0,10.0)"><line x1="2.939189189189168" y1="0" x2="287.06081081081084" y2="0" style=""></line><g><g transform="translate(12.601405248525284,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-2</text></g><g transform="translate(139.23958765146367,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(265.877770054402,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g><g transform="translate(145.0,22)"><text x="-73.014" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">TF population expression</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="td94d52883aa549a5ac5e8ec6b1f101a2" transform="translate(55.0,280.0)rotate(-90.0)translate(0,-10.0)"><line x1="2.632203081730471" y1="0" x2="217.59545475638623" y2="0" style=""></line><g><g transform="translate(18.68483164963098,-6)rotate(90)"><text x="-8.89" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1</text></g><g transform="translate(75.26362373722324,-6)rotate(90)"><text x="-5.56" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(131.8424158248155,-6)rotate(90)"><text x="-5.56" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(188.42120791240777,-6)rotate(90)"><text x="-5.56" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(245.0,-6)rotate(90)"><text x="-5.56" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g><g transform="translate(122.5,-22)"><text x="-58.344" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">anthocyanin module</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g><g class="toyplot-coordinates-Cartesian" id="t1d4cd91695094f47983deb6825ec4922"><clipPath id="t688c83e1d6b44e349a41ff06aad6ac9f"><rect x="425.0" y="25.0" width="310.0" height="265.0"></rect></clipPath><g clip-path="url(#t688c83e1d6b44e349a41ff06aad6ac9f)"><g class="toyplot-mark-Point" id="t6d2245662d4b44b589daf7b9cba24e34"><g class="toyplot-Series"><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(617.6809036983257, 118.6591282083655)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(592.2114417465932, 139.3525698234562)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(666.0033593142434, 165.9186401194516)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(668.4272523992315, 215.9541086541979)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(533.3898640426955, 49.244930616302774)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(490.54240924719534, 48.283546611618036)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(437.93918918918916, 52.837114594611464)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(570.1661531894053, 118.09135342718827)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(722.0608108108108, 277.0717131474103)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(716.3940291930223, 235.74088032866973)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(614.3212335357703, 147.74732476048294)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(562.1173831377016, 132.70471489833596)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(484.4692777094373, 84.62711991761083)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(483.68520241721745, 86.64816348664277)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(601.4547477914039, 150.942057241758)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(517.8328894379536, 94.09522914603431)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(659.5856058911947, 182.0776388223863)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(676.4131476581468, 215.54584257588755)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(623.5173394310982, 132.14166887380827)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(490.1111841103793, 68.87534400025014)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(509.2688065285507, 85.27542382353495)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(612.7691095889072, 142.7282860389009)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(551.965552210168, 66.43855904947739)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(543.3921834010011, 46.870902821085195)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(537.3805802971867, 101.57762954381582)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(547.1379438208332, 74.39325861082264)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(567.8941625070137, 122.4507166087742)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(601.3114880092104, 159.04268423957853)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.4183668207851, 118.33504260815754)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(526.8622467956434, 48.46896965790397)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(533.3709599930246, 62.0210522380504)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(542.7598936108345, 52.662143068145944)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(557.2252661128258, 50.56689250268885)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(586.2192093294467, 93.23804962732942)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(591.0284479453682, 73.3664411192146)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(566.8801707592377, 71.45841460877617)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(551.7576435661331, 37.928286852589636)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(554.3827985674386, 73.49485254006697)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(605.0298168912163, 94.12363611084685)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(557.2054353527058, 52.00992628299663)"><circle r="3.0"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="t7dba97be6f5b455298f4b4f60f59f973" transform="translate(435.0,280.0)translate(0,10.0)"><line x1="2.939189189189168" y1="0" x2="287.06081081081084" y2="0" style=""></line><g><g transform="translate(12.601405248525284,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-2</text></g><g transform="translate(139.23958765146367,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(265.877770054402,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g><g transform="translate(145.0,22)"><text x="-73.014" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">TF population expression</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t2279970463434e6caf43c75079a77938" transform="translate(435.0,280.0)rotate(-90.0)translate(0,-10.0)"><line x1="2.9282868525896277" y1="0" x2="242.07171314741035" y2="0" style=""></line><g><g transform="translate(4.067797408161796,-6)rotate(90)"><text x="-8.89" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-3</text></g><g transform="translate(58.94070709739361,-6)rotate(90)"><text x="-8.89" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-2</text></g><g transform="translate(113.81361678662543,-6)rotate(90)"><text x="-8.89" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1</text></g><g transform="translate(168.68652647585722,-6)rotate(90)"><text x="-5.56" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(223.55943616508907,-6)rotate(90)"><text x="-5.56" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g></g><g transform="translate(122.5,-22)"><text x="-53.675999999999995" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">carotenoid module</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "taef4163b91a14531abee094d2e2a6d06";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t4a53ff40aba343a0ac4a290849429296";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t969c3ea8977549ecb4ab81c3a3661bc4","data","point",["x", "y0"],[[0.6860697970007196, 0.2838299437676151, 1.4492275539900774, 1.4875081584490963, -0.6451407124399838, -1.3218316437606465, -2.1525956212573045, -0.06433185291774723, 2.3345442954796756, 2.2450486708542683, 0.6330104416182244, -0.19144628079375695, -1.4177447628929871, -1.4301276837047385, 0.4298097086287411, -0.8908324036748222, 1.3478718127551217, 1.6136296031411212, 0.7782447733313517, -1.3286419931929208, -1.0260851804740598, 0.6084977090850858, -0.3517744019797134, -0.4871738312274895, -0.5821152302549424, -0.4280169427005538, -0.10021345891178395, 0.4275472032851691, 0.3660630424333006, -0.7482315358108121, -0.6454392645719267, -0.49715959978747715, -0.2687076080182769, 0.18919446648193702, 0.26514689290921134, -0.11622745608918769, -0.35505790842445006, -0.3135987694587184, 0.4862708648452352, -0.2690207957116513], [0.7550597147026609, 0.2840736866142457, 0.8289666638948675, 1.658451096834155, 0.02145814782398553, -0.10602469412119098, -1.283721655687677, 0.8722712843312714, 2.5156392663670246, 1.9113565716462015, 0.822689615965566, -0.08092285820899181, -1.2176717483869157, -1.281411396295599, 0.6250912848494312, -1.0401837786158683, 1.7689414789724176, 1.5892688409286548, 1.8012976533152816, -0.6689167402757339, -0.08917133601790916, 1.1063401492206735, 0.2003574859210152, -0.1290595880290752, -1.0491313303032532, -0.20845486763797355, -0.04263355151182234, 0.6601188128171164, 1.1256969705597157, -0.3099028783051393, -0.653680605361924, -0.5658382817747191, 0.2343440041915735, 0.21149625204487002, 0.6390297820080949, 0.45670762544180094, -0.18726309099714267, 0.4894519388145784, 0.9202492602668292, -0.26377890745928634]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t75478e72c96b4672b0a231106719a64f",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.3809629842735056, "min": -2.199014310051135}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 290.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"td94d52883aa549a5ac5e8ec6b1f101a2",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0, "min": -1.3302444424883466}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 245.0, "min": 0.0}, "scale": "linear"}]);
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t6d2245662d4b44b589daf7b9cba24e34","data","point",["x", "y0"],[[0.6860697970007196, 0.2838299437676151, 1.4492275539900774, 1.4875081584490963, -0.6451407124399838, -1.3218316437606465, -2.1525956212573045, -0.06433185291774723, 2.3345442954796756, 2.2450486708542683, 0.6330104416182244, -0.19144628079375695, -1.4177447628929871, -1.4301276837047385, 0.4298097086287411, -0.8908324036748222, 1.3478718127551217, 1.6136296031411212, 0.7782447733313517, -1.3286419931929208, -1.0260851804740598, 0.6084977090850858, -0.3517744019797134, -0.4871738312274895, -0.5821152302549424, -0.4280169427005538, -0.10021345891178395, 0.4275472032851691, 0.3660630424333006, -0.7482315358108121, -0.6454392645719267, -0.49715959978747715, -0.2687076080182769, 0.18919446648193702, 0.26514689290921134, -0.11622745608918769, -0.35505790842445006, -0.3135987694587184, 0.4862708648452352, -0.2690207957116513], [-0.13386668805835594, -0.5109824949708435, -0.9951206689158759, -1.9069634856740558, 1.131132707548407, 1.1486529012128122, 1.0656690024405, -0.12351960086373151, -3.0207663592476814, -2.2675562041308046, -0.6639679113551709, -0.38983246004887917, 0.48633020843377717, 0.44949885430151093, -0.7221884886740737, 0.3137840598507091, -1.2896011109855579, -1.899523273725709, -0.3795715493788151, 0.7733894514476713, 0.4745155642023019, -0.5725013069777664, 0.8177972469258643, 1.1743968210911855, 0.17742532764282198, 0.6728313683822256, -0.20296432515983368, -0.8698137384320641, -0.1279605751504858, 1.1452737648168005, 0.8983015765931844, 1.0688576710833044, 1.1070413682359315, 0.32940523838050534, 0.6915440172543801, 0.7263157565560572, 1.3373664179130296, 0.6892038566618468, 0.3132663733461398, 1.0807436233472372]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t7dba97be6f5b455298f4b4f60f59f973",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.3809629842735056, "min": -2.199014310051135}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 290.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t2279970463434e6caf43c75079a77938",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.3907313090619358, "min": -3.074131250396588}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 245.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



## Model and assumptions

For species $i$, the two module responses are modeled jointly as

$$Y_i = \alpha + T_i\beta + E_i.$$

Across species, the residual covariance is $C_\lambda \otimes \Sigma$ in tip-major ordering. $C_\lambda$ is the root-height-normalized phylogenetic covariance with Pagel's lambda; $\Sigma$ is the covariance between module residuals. The TF predictor is treated as fixed. Both responses use the same design matrix.

The model is fitted by maximum likelihood. With a fixed lambda and no observation error, GLS coefficients and the residual covariance have analytic solutions. This example first fixes lambda at its generating value, **0.7**, to isolate the regression calculation. In an empirical analysis, fixing lambda is an explicit covariance assumption, not knowledge supplied by the data. The [standard PGLS tutorial](pgls.md) introduces the underlying regression and covariance interpretation.


```python
fit = tree.pcm.pgls_multivariate(
    responses=responses,
    formula="~ tf_flower",
    data=population,
    lambda_=0.7,
)
```


```python
fit
```




    PCMMultivariatePGLSResult(nobs=40, responses=2, lambda_=0.7, converged=True, uncertainty='exact marginal t')




```python
intervals = fit.conf_int()
coefficient_table = fit.params.copy()
coefficient_table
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
      <th>anthocyanin_module</th>
      <th>carotenoid_module</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>Intercept</th>
      <td>0.360810</td>
      <td>0.100199</td>
    </tr>
    <tr>
      <th>tf_flower</th>
      <td>0.903015</td>
      <td>-0.833902</td>
    </tr>
  </tbody>
</table>
</div>




```python
# The returned covariance is the ML process covariance, not sampling error.
fit.sigma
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
      <th>anthocyanin_module</th>
      <th>carotenoid_module</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>anthocyanin_module</th>
      <td>0.153640</td>
      <td>0.017281</td>
    </tr>
    <tr>
      <th>carotenoid_module</th>
      <td>0.017281</td>
      <td>0.206077</td>
    </tr>
  </tbody>
</table>
</div>



The positive and negative slopes describe opposite conditional associations with the TF. The residual covariance describes remaining association between the two module scores after accounting for the TF and phylogeny. Predictor genes need not be independent; adding a highly correlated decoy can make their separate slopes difficult to identify.

`conf_int()` returns marginal intervals. With fixed lambda and no observation error, these use the residual degrees of freedom and a t distribution. They are not simultaneous intervals for all coefficients or all candidate TFs.


```python
# Compare the slope intervals with the known generating coefficients.
slope_intervals = intervals.loc["tf_flower"]
coefficient_canvas = toyplot.Canvas(width=730, height=220)
coefficient_axis = coefficient_canvas.cartesian(
    bounds=(190, 670, 35, 160), xlabel="Effect per unit TF expression", ymin=-0.6, ymax=1.6,
)
coefficient_axis.y.ticks.labels.angle = -90
coefficient_axis.y.ticks.locator = toyplot.locator.Explicit(
    locations=[0, 1], labels=["Anthocyanin", "Carotenoid"],
)
coefficient_axis.plot([0, 0], [-0.5, 1.5], color="gray", style={"stroke-dasharray": "3,3"})
for idx, response in enumerate(responses):
    lower, upper = slope_intervals.loc[response]
    coefficient_axis.plot([lower, upper], [idx, idx], color=colors[idx], stroke_width=3)
    coefficient_axis.scatterplot(fit.params.loc["tf_flower", response], idx, color=colors[idx], size=8)
    coefficient_axis.scatterplot(example.truth["module_coefficients"].loc["driver", response], idx, color="black", marker="d", size=7)
coefficient_canvas
```




<div class="toyplot" id="tbc48b5a0cb7949a18552a511ea0a881f" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="730.0px" height="220.0px" viewBox="0 0 730.0 220.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="ta4f57d67608a4c51ba2c23fe0cf54204"><g class="toyplot-coordinates-Cartesian" id="t16ce934e4bd3494694073b65b066f543"><clipPath id="t8041a15464db4805830aef74f2bd6c58"><rect x="180.0" y="25.0" width="500.0" height="145.0"></rect></clipPath><g clip-path="url(#t8041a15464db4805830aef74f2bd6c58)"><g class="toyplot-mark-Plot" style="fill:none;stroke-dasharray:3,3" id="t1c00c98ba1b644b4aab371065911f208"><g class="toyplot-Series"><path d="M 426.7370151327845 154.31818181818184 L 426.7370151327845 40.68181818181819" style="stroke:rgb(50.2%,50.2%,50.2%);stroke-dasharray:3,3;stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t3eef9c557acb434c8ac346ecaaa2eebe"><g class="toyplot-Series"><path d="M 611.0282977269679 125.90909090909092 L 670.0 125.90909090909092" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:3.0"></path></g></g><g class="toyplot-mark-Point" id="te3881c416ea84edf988ba3376b0a0897"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(640.514148863484, 125.90909090909092)"><circle r="4.0"></circle></g></g></g><g class="toyplot-mark-Point" id="t0afce17c58644a94b232d1decdfee152"><g class="toyplot-Series"><g style="fill:rgb(0%,0%,0%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,0%,0%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(639.8003287522905, 125.90909090909092)"><rect x="-3.5" y="-3.5" width="7.0" height="7.0" transform="rotate(-45)"></rect></g></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t956eea66c2b5484bbca7c88c58f64296"><g class="toyplot-Series"><path d="M 195.17264276361402 69.0909090909091 L 263.4702841098217 69.0909090909091" style="stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0;stroke-width:3.0"></path></g></g><g class="toyplot-mark-Point" id="tca77b59ab68544ae97580bd5fd29f82f"><g class="toyplot-Series"><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(229.32146343671786, 69.0909090909091)"><circle r="4.0"></circle></g></g></g><g class="toyplot-mark-Point" id="td8f129dc476e485a88b0dd0c07022441"><g class="toyplot-Series"><g style="fill:rgb(0%,0%,0%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,0%,0%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(237.3474030265569, 69.0909090909091)"><rect x="-3.5" y="-3.5" width="7.0" height="7.0" transform="rotate(-45)"></rect></g></g></g></g><g class="toyplot-coordinates-Axis" id="t46618f1b05124e4299355c47a6aafe71" transform="translate(190.0,160.0)translate(0,10.0)"><line x1="5.172642763614008" y1="0" x2="480.0" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-8.615" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1.0</text></g><g transform="translate(118.36850756639224,6)"><text x="-8.615" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-0.5</text></g><g transform="translate(236.73701513278448,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.0</text></g><g transform="translate(355.10552269917673,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(473.47403026556896,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.0</text></g></g><g transform="translate(240.0,22)"><text x="-82.686" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Effect per unit TF expression</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="tfd4974e423334fd98dedf947f76282a6" transform="translate(190.0,160.0)rotate(-90.0)translate(0,-10.0)"><line x1="5.68181818181818" y1="0" x2="119.31818181818181" y2="0" style=""></line><g><g transform="translate(34.090909090909086,-6)rotate(90)"><text x="-55.03" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">Anthocyanin</text></g><g transform="translate(90.9090909090909,-6)rotate(90)"><text x="-48.91" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">Carotenoid</text></g></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "tbc48b5a0cb7949a18552a511ea0a881f";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "ta4f57d67608a4c51ba2c23fe0cf54204";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t1c00c98ba1b644b4aab371065911f208","data","plot data",["x", "y0"],[[0.0, 0.0], [-0.5, 1.5]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t3eef9c557acb434c8ac346ecaaa2eebe","data","plot data",["x", "y0"],[[0.7784641640886429, 1.0275663259958343], [0.0, 0.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"te3881c416ea84edf988ba3376b0a0897","data","point",["x", "y0"],[[0.9030152450422386], [0.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t0afce17c58644a94b232d1decdfee152","data","point",["x", "y0"],[[0.9], [0.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t956eea66c2b5484bbca7c88c58f64296","data","plot data",["x", "y0"],[[-0.9781502577418546, -0.6896544291199556], [1.0, 1.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tca77b59ab68544ae97580bd5fd29f82f","data","point",["x", "y0"],[[-0.8339023434309051], [1.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"td8f129dc476e485a88b0dd0c07022441","data","point",["x", "y0"],[[-0.8], [1.0]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t46618f1b05124e4299355c47a6aafe71",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.0275663259958343, "min": -1.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 480.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tfd4974e423334fd98dedf947f76282a6",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.6, "min": -0.6}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 125.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



Circles and lines show fitted slopes and 95% marginal intervals; black diamonds show generating values. Agreement in this single example illustrates the calculation. Reliability is evaluated using independently simulated datasets in the validation study.

## Test the TF across both pathways

The joint null sets the TF slope to zero for **both** responses. The alternative permits either or both slopes to differ from zero. `test_terms()` takes exact design-column names, fits the restricted model, simulates under that null, and refits both models for every bootstrap replicate. Free covariance parameters are refitted when applicable.

The reported plus-one bootstrap p-value is withheld if any replicate fails. It tests an association with the response vector; it does not itself establish opposite signs or molecular regulation. A screen of many TFs also needs multiplicity correction and validation of the complete selection procedure.


```python
joint_test = fit.test_terms("tf_flower", nrep=1999, seed=81032)
```


```python
joint_test
```




    PCMPGLSJointTestResult(statistic=96.8070724438463, pvalue=0.0005, mcse=0.0005, columns=('tf_flower',), complete=True, method='plug-in parametric null bootstrap; covariance refitted')



## Connect pathway expression with pigment abundance

The simulated pigments have their own residual variation. Their generating log concentrations depend on the pathway modules. Here we test the total association between TF expression and both pigment classes, without conditioning on the intervening modules.


```python
pigment_fit = tree.pcm.pgls_multivariate(
    responses=["log_anthocyanin", "log_carotenoid"],
    formula="~ tf_flower",
    data=population,
    lambda_=0.7,
)
```


```python
pigment_fit.params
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
      <th>log_anthocyanin</th>
      <th>log_carotenoid</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>Intercept</th>
      <td>1.713319</td>
      <td>1.292453</td>
    </tr>
    <tr>
      <th>tf_flower</th>
      <td>0.756745</td>
      <td>-0.720327</td>
    </tr>
  </tbody>
</table>
</div>



The generating total TF effects are $0.9 \times 0.8 = 0.72$ on log anthocyanin and $-0.8 \times 0.9 = -0.72$ on log carotenoid. These total associations are a regression target. Decomposing them into jointly estimated indirect associations belongs to the planned structural-equation extension.

Whole-bud measurements cannot distinguish pigments occupying different regions from pigments accumulating in the same cells. The model also does not turn a transcript abundance association into evidence that the TF directly binds a pathway gene.

## Estimate lambda as a sensitivity analysis

Leave `lambda_` unspecified to estimate it. The point estimates still use ML, but coefficient intervals condition on the fitted covariance. Their nominal coverage need not be achieved in small datasets.


```python
estimated_fit = tree.pcm.pgls_multivariate(
    responses=responses,
    formula="~ tf_flower",
    data=population,
)
```


```python
estimated_fit
```




    PCMMultivariatePGLSResult(nobs=40, responses=2, lambda_=1, converged=True, uncertainty='conditional normal approximation')




```python
estimated_intervals = estimated_fit.conf_int()
estimated_intervals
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
      <th>lower</th>
      <th>upper</th>
    </tr>
    <tr>
      <th>predictor</th>
      <th>response</th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th rowspan="2" valign="top">Intercept</th>
      <th>anthocyanin_module</th>
      <td>0.078558</td>
      <td>0.672948</td>
    </tr>
    <tr>
      <th>carotenoid_module</th>
      <td>-0.226959</td>
      <td>0.458027</td>
    </tr>
    <tr>
      <th rowspan="2" valign="top">tf_flower</th>
      <th>anthocyanin_module</th>
      <td>0.805336</td>
      <td>1.052189</td>
    </tr>
    <tr>
      <th>carotenoid_module</th>
      <td>-0.961980</td>
      <td>-0.677501</td>
    </tr>
  </tbody>
</table>
</div>



The fixed-lambda fit is an oracle comparison in this simulation. Choosing whichever lambda assumption gives the smallest p-value is not a valid empirical workflow. The current study found undercoverage for intervals conditional on estimated lambda; see the validation summary below.

## Supply known response uncertainty

`error_cov` adds one covariance block per species to the process covariance. These are covariances of the supplied **population mean estimates**, in squared and cross-response units. They are not standard deviations and not individual-plant covariance matrices. Every tip needs an explicit block, and labeled axes match response names.

For illustration, add known Gaussian observation error to the population module values. This isolates response measurement error; TF expression remains exact.


```python
rng = np.random.default_rng(81033)
error_block = pd.DataFrame(
    [[0.02, 0.005], [0.005, 0.03]], index=responses, columns=responses,
)
error_cov = {name: error_block.copy() for name in tree.get_tip_labels()}
noisy_population = population.copy()
noisy_population[responses] += rng.multivariate_normal(
    np.zeros(2), error_block.to_numpy(), size=tree.ntips,
)
```


```python
error_fit = tree.pcm.pgls_multivariate(
    responses=responses,
    formula="~ tf_flower",
    data=noisy_population,
    lambda_=0.7,
    error_cov=error_cov,
)
```


```python
error_fit
```




    PCMMultivariatePGLSResult(nobs=40, responses=2, lambda_=0.7, converged=True, uncertainty='conditional normal approximation')



Known error generally destroys the simple separable likelihood, so this fit uses dense numerical covariance optimization. Inspect `converged`, `optimizer_records`, and `diagnostics`. Process covariance may reach a zero or reduced-rank boundary. These intervals are conditional approximations even when lambda is fixed.

In real replicated data, uncertainty in the TF mean and in estimated sampling variances also matters. The [hierarchical PGLS model](cookbook-pgls-replicate-uncertainty.md) handles those quantities jointly, with explicit priors on population and specimen variation. Passing response-error blocks alone does not implement that model.

## Validation and scope

The implementation is checked against independent Gaussian likelihood and covariance calculations, finite-difference derivatives with correlated observation errors, reduction to scalar PGLS, and a matched fixed-kernel base-R calculation. A separate generator constructs covariance directly from shared branch incidences rather than using the production simulator.

In 5,000 fixed-lambda null datasets, the joint bootstrap rejected in 4.92% of cases (95% binomial interval 4.34–5.56%), meeting the predeclared criterion for this scenario. A separate 5,000-dataset effect study gave fixed-lambda slope coverage of 94.98% and 94.48%.

In 1,000 independently generated 40-species datasets, intervals conditional on estimated lambda covered the two generating slopes in 92.7% and 92.3% of cases. Both are below nominal 95%; optimizer success does not repair this limitation. Known-response-error and estimated-lambda joint-test studies are exploratory at 100 outer datasets and cannot establish calibration.

The full [multivariate validation record](https://github.com/eaton-lab/toytree/blob/master/validation/pcm_inference/pgls_extensions/README.md) retains study designs, uncertainty, failures, and exact reproduction commands. This example establishes multivariate fixed-predictor regression. For uncertain population predictors, see [hierarchical PGLS](cookbook-pgls-replicate-uncertainty.md). For a step versus a continuous association in a fixed predictor, see [phylogenetic threshold regression](cookbook-pgls-threshold-switches.md). A structural-equation extension remains planned.

## References

- Felsenstein (1985), [Phylogenies and the comparative method](https://doi.org/10.1086/284325), for phylogenetic dependence in comparative inference.
- Pagel (1999), [Inferring the historical patterns of biological evolution](https://doi.org/10.1038/44766), for transformed phylogenetic covariance.
- Ives, Midford, and Garland (2007), [Within-species variation and measurement error](https://doi.org/10.1080/10635150701313830), for the importance of uncertainty in comparative measurements.
