<div class="nb-md-page-hook" aria-hidden="true"></div>

# Mismatch and corrected distances

An aligned set of DNA sequences contains information about evolutionary relationships. `sequence_distance_matrix` summarizes the differences between every pair of sequences as a mismatch fraction or a model-corrected evolutionary distance. The resulting labeled matrix can be passed directly to [Neighbor joining](infer-neighbor-joining.md) or [BIONJ](infer-bionj.md).

Repeated changes at a site can hide earlier substitutions. A correction attempts to account for these unobserved changes under a particular model; it does not reconstruct individual mutations. This tutorial compares distance choices, follows their effect into tree inference, and shows how missing observations limit the comparisons. Sequences must already be aligned: this function does not align them or read alignment files.

For HKY85/GTR with fixed parameters and compatible-state ambiguity sums, see [Likelihood-based distances](infer-sequence-likelihood.md). [Bootstrap branch support](infer-sequence-bootstrap.md) demonstrates uncertainty from resampling alignment columns.

See [Phylogenetic inference](infer.md) for related tools and [Distance trees](infer-distance-trees.md) and [Likelihood trees](infer-likelihood-trees.md) for a combined workflow.


```python
import toytree
```

## Compare distance models

We simulate the same named four-tip history as the [Distance trees](infer-distance-trees.md) and [Likelihood trees](infer-likelihood-trees.md), returning an `Alignment` directly. This gives us known generating relationships while allowing finite-sample differences. For empirical data, use [Read and manage alignments](infer-alignments.md) to read FASTA or PHYLIP before estimating distances.

| Model | What the distance measures | Main assumptions |
| --- | --- | --- |
| `"p"` | Fraction of comparable sites that differ | Describes observed mismatches; makes no correction for repeated substitutions. |
| `"JC69"` | Estimated substitutions per site | Equal base frequencies and equal substitution rates, homogeneous across sites. |
| `"K80"` | Estimated substitutions per site | Equal base frequencies, but separate transition and transversion rates, homogeneous across sites. |
| `"F81"` | Estimated substitutions per site | Unequal equilibrium base frequencies, with one exchangeability for all base pairs. |
| `"TN93"` | Estimated substitutions per site | Unequal equilibrium frequencies and separate A↔G, C↔T, and transversion exchangeabilities. |

**Transitions** exchange A↔G or C↔T. **Transversions** exchange a base from {A, G} with one from {C, T}. K80 distinguishes these two kinds of difference; none of these implementations includes among-site rate variation.


```python
# Specify the generating history in substitutions per site.
reference = toytree.tree("((a:0.08,b:0.15):0.12,c:0.20,d:0.10);")

# Use a fixed JC69 model for this controlled comparison.
model = toytree.infer.NucleotideModel("JC69")

# Simulate aligned DNA directly into an Alignment object.
alignment = reference.pcm.simulate_sequence_alignment(
    nsites=2000, model=model, seed=21, return_type="alignment",
)
```


```python
# Compute the observed mismatch fractions.
p_distances = toytree.infer.sequence_distance_matrix(alignment)

# Apply two different substitution corrections.
jc69_distances = toytree.infer.sequence_distance_matrix(alignment, model="JC69")

# Allow different transition and transversion rates with K80.
k80_distances = toytree.infer.sequence_distance_matrix(alignment, model="K80")
```


```python
# Display one pair after computing the three matrices.
print(f"a–d p-distance: {p_distances.loc['a', 'd']:.4f}")
print(f"a–d JC69:       {jc69_distances.loc['a', 'd']:.4f}")
print(f"a–d K80:        {k80_distances.loc['a', 'd']:.4f}")
```

    a–d p-distance: 0.2530
    a–d JC69:       0.3086
    a–d K80:        0.3086


The corrected distances for `a,d` exceed the observed mismatch fraction because the models allow repeated substitutions. JC69 and K80 nearly agree here: JC69 generated these data, and allowing separate transition and transversion rates changes little in this sample. Choose a model for its assumptions, rather than selecting the largest or smallest number.


```python
# Display the corrected distances used for inference below.
k80_distances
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
      <th>a</th>
      <th>b</th>
      <th>c</th>
      <th>d</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>a</th>
      <td>0.000000</td>
      <td>0.224490</td>
      <td>0.399219</td>
      <td>0.308626</td>
    </tr>
    <tr>
      <th>b</th>
      <td>0.224490</td>
      <td>0.000000</td>
      <td>0.431325</td>
      <td>0.345739</td>
    </tr>
    <tr>
      <th>c</th>
      <td>0.399219</td>
      <td>0.431325</td>
      <td>0.000000</td>
      <td>0.271823</td>
    </tr>
    <tr>
      <th>d</th>
      <td>0.308626</td>
      <td>0.345739</td>
      <td>0.271823</td>
      <td>0.000000</td>
    </tr>
  </tbody>
</table>
</div>



Each off-diagonal value estimates substitutions per site between two sequences. The diagonal is zero. A correction is a model assumption, not evidence that its assumptions hold for this alignment. The [ape distance documentation](https://search.r-project.org/CRAN/refmans/ape/html/dist.dna.html) summarizes these models and their original references.

## Infer relationships

Infer a BIONJ tree from each matrix to see how the choice of distance enters tree estimation. These are unrooted relationships: a displayed root does not identify an ancestor or establish a molecular clock.


```python
# Infer a tree separately from each distance matrix.
p_tree = toytree.infer.matrix_to_bionj(p_distances)

# Infer from the JC69-corrected matrix.
jc69_tree = toytree.infer.matrix_to_bionj(jc69_distances)

# Infer from the K80-corrected matrix.
k80_tree = toytree.infer.matrix_to_bionj(k80_distances)

# Compare the inferred trees with independent distance scales.
toytree.mtree([p_tree, jc69_tree, k80_tree]).draw(
    shape=(1, 3), layout="r", width=680, height=300,
    tip_labels_style={"font-size": 14},
    label=["p-distance", "JC69", "K80"], scale_bar=True,
);
```


<div class="toyplot" id="t55914eed80ff46dca0b77eb84163e42f" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="680.0px" height="300.0px" viewBox="0 0 680.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tfe41e998132a4826b72e6d91d18138bb"><g class="toyplot-coordinates-Cartesian" id="t1678da302c264978aac65a1dd77651ae"><clipPath id="td0bb8b4d1237460e9dfaa6274373eafc"><rect x="30.0" y="65.06639780609774" width="186.66666666666666" height="180.0"></rect></clipPath><g clip-path="url(#td0bb8b4d1237460e9dfaa6274373eafc)"></g><g class="toyplot-coordinates-Axis" id="t280e7e0c8abf4e28be6d44b68ba68e17" transform="translate(30.0,245.06639780609774)"><line x1="0.9908835771186636" y1="0" x2="169.0447931311885" y2="0" style=""></line><g><line x1="8.568911328893751" y1="0" x2="8.568911328893751" y2="-5.0" style=""></line><line x1="62.060871929658674" y1="0" x2="62.060871929658674" y2="-5.0" style=""></line><line x1="115.5528325304236" y1="0" x2="115.5528325304236" y2="-5.0" style=""></line><line x1="169.0447931311885" y1="0" x2="169.0447931311885" y2="-5.0" style=""></line></g><g><g transform="translate(8.568911328893751,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.18</text></g><g transform="translate(62.060871929658674,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.12</text></g><g transform="translate(115.5528325304236,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.06</text></g><g transform="translate(169.0447931311885,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tb50ba4a980c84e688dd2d62b80d60463"><clipPath id="tf89d6565392a4fab8e75ccb9966cfdc1"><rect x="20.0" y="40.0" width="206.66666666666666" height="200.0"></rect></clipPath><g clip-path="url(#tf89d6565392a4fab8e75ccb9966cfdc1)"><g class="toytree-mark-Toytree" id="t0ce48f069c594cf1833245e09e77f350"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 103.1 194.4 L 103.1 221.7 L 199.0 221.7" id="4,0" style=""></path><path d="M 103.1 194.4 L 103.1 167.2 L 180.1 167.2" id="4,1" style=""></path><path d="M 31.0 121.9 L 31.0 112.8 L 156.7 112.8" id="5,2" style=""></path><path d="M 31.0 121.9 L 31.0 58.3 L 108.5 58.3" id="5,3" style=""></path><path d="M 31.0 121.9 L 31.0 194.4 L 103.1 194.4" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(199.045,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(180.1,167.222)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(156.72,112.778)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(108.531,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(123.33333333333333,42.0)"><text x="-35.007" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">p-distance</text></g></g><g class="toyplot-coordinates-Cartesian" id="t33069062034e4beeb293495965be3cb6"><clipPath id="tddb63e13c20c41339b27f434432712a7"><rect x="256.66666666666663" y="65.06639780609774" width="186.66666666666669" height="180.0"></rect></clipPath><g clip-path="url(#tddb63e13c20c41339b27f434432712a7)"></g><g class="toyplot-coordinates-Axis" id="t3f6c4467aa2c45c29e0aab1cf5938a3b" transform="translate(256.66666666666663,245.06639780609774)"><line x1="0.990883577118664" y1="0" x2="169.04479313118856" y2="0" style=""></line><g><line x1="2.7305534469045885" y1="0" x2="2.7305534469045885" y2="-5.0" style=""></line><line x1="35.99340138376137" y1="0" x2="35.99340138376137" y2="-5.0" style=""></line><line x1="69.25624932061818" y1="0" x2="69.25624932061818" y2="-5.0" style=""></line><line x1="102.51909725747498" y1="0" x2="102.51909725747498" y2="-5.0" style=""></line><line x1="135.78194519433177" y1="0" x2="135.78194519433177" y2="-5.0" style=""></line><line x1="169.04479313118856" y1="0" x2="169.04479313118856" y2="-5.0" style=""></line></g><g><g transform="translate(2.7305534469045885,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.25</text></g><g transform="translate(35.99340138376137,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(69.25624932061818,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.15</text></g><g transform="translate(102.51909725747498,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(135.78194519433177,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.05</text></g><g transform="translate(169.04479313118856,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t35d7d3cef36645c08021b105c0eb9b23"><clipPath id="tba968e2c942e46dc9da674192f7de91d"><rect x="246.66666666666663" y="40.0" width="206.66666666666669" height="200.0"></rect></clipPath><g clip-path="url(#tba968e2c942e46dc9da674192f7de91d)"><g class="toytree-mark-Toytree" id="ta3899bd4af8845b8a76a20f432a096b5"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 339.5 194.4 L 339.5 221.7 L 425.7 221.7" id="4,0" style=""></path><path d="M 339.5 194.4 L 339.5 167.2 L 402.7 167.2" id="4,1" style=""></path><path d="M 257.7 121.9 L 257.7 112.8 L 377.5 112.8" id="5,2" style=""></path><path d="M 257.7 121.9 L 257.7 58.3 L 318.7 58.3" id="5,3" style=""></path><path d="M 257.7 121.9 L 257.7 194.4 L 339.5 194.4" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(425.711,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(402.66,167.222)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(377.478,112.778)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(318.656,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(350.0,42.0)"><text x="-16.73" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">JC69</text></g></g><g class="toyplot-coordinates-Cartesian" id="t62a50773131c4fa0b034d7c43bb321a9"><clipPath id="t37e75779b4b44a93a000cf0427d78188"><rect x="483.3333333333333" y="65.06639780609774" width="186.66666666666669" height="180.0"></rect></clipPath><g clip-path="url(#t37e75779b4b44a93a000cf0427d78188)"></g><g class="toyplot-coordinates-Axis" id="t72d50c60c8274e67a39b9fce520f6842" transform="translate(483.3333333333333,245.06639780609774)"><line x1="0.9908835771186174" y1="0" x2="169.04479313118858" y2="0" style=""></line><g><line x1="2.7338010458698054" y1="0" x2="2.7338010458698054" y2="-5.0" style=""></line><line x1="35.99599946293356" y1="0" x2="35.99599946293356" y2="-5.0" style=""></line><line x1="69.25819787999733" y1="0" x2="69.25819787999733" y2="-5.0" style=""></line><line x1="102.5203962970611" y1="0" x2="102.5203962970611" y2="-5.0" style=""></line><line x1="135.78259471412485" y1="0" x2="135.78259471412485" y2="-5.0" style=""></line><line x1="169.04479313118858" y1="0" x2="169.04479313118858" y2="-5.0" style=""></line></g><g><g transform="translate(2.7338010458698054,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.25</text></g><g transform="translate(35.99599946293356,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(69.25819787999733,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.15</text></g><g transform="translate(102.5203962970611,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(135.78259471412485,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.05</text></g><g transform="translate(169.04479313118858,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="te6f009ed303e495a81371ff069a708b4"><clipPath id="t4c00cae67ab24f60adfa3ae9c335872a"><rect x="473.3333333333333" y="40.0" width="206.66666666666669" height="200.0"></rect></clipPath><g clip-path="url(#t4c00cae67ab24f60adfa3ae9c335872a)"><g class="toytree-mark-Toytree" id="tcaf5df79b386465d92ddc01cd637541a"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 566.2 194.4 L 566.2 221.7 L 652.4 221.7" id="4,0" style=""></path><path d="M 566.2 194.4 L 566.2 167.2 L 629.4 167.2" id="4,1" style=""></path><path d="M 484.3 121.9 L 484.3 112.8 L 604.2 112.8" id="5,2" style=""></path><path d="M 484.3 121.9 L 484.3 58.3 L 545.3 58.3" id="5,3" style=""></path><path d="M 484.3 121.9 L 484.3 194.4 L 566.2 194.4" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(652.378,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(629.355,167.222)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(604.168,112.778)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(545.31,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(576.6666666666666,42.0)"><text x="-12.838000000000001" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">K80</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tfe41e998132a4826b72e6d91d18138bb";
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
        })(modules["toyplot.coordinates.Axis"],"t280e7e0c8abf4e28be6d44b68ba68e17",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.019765819017551017, "min": -0.1896114383163266}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 186.66666666666666, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t3f6c4467aa2c45c29e0aab1cf5938a3b",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.026488822558023144, "min": -0.2541045094095491}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 186.66666666666669, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t72d50c60c8274e67a39b9fce520f6842",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.026489339812304665, "min": -0.25410947137587175}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 186.66666666666669, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


All three reconstructions retain the same unrooted split, separating `a,b` from `c,d`, but their branch lengths differ. Read the scale bars as well as branch proportions: each panel has its own scale. In other datasets, changing the distance model can also change the topology. A larger correction is not evidence for a more accurate tree.

The [Fit branch lengths to distances](infer-distance-fit.md) uses this same simulation to fit lengths jointly while holding a BIONJ topology fixed.

## Unequal base composition

F81 and TN93 allow unequal equilibrium base frequencies. F81 treats base-pair exchangeabilities alike; TN93 separates A↔G transitions, C↔T transitions, and transversions. Both still assume a common stationary composition across lineages and no among-site rate variation. Allowing unequal frequencies does not remove those assumptions.

Here we simulate another alignment on the same tree under an F81 model with an A-rich stationary composition. The default estimates frequencies from all usable observations in the alignment, after the deletion and ambiguity policies have been applied.


```python
# Define unequal frequencies without changing the generating tree.
composition_model = toytree.infer.NucleotideModel(
    "F81", base_frequencies=[0.5, 0.2, 0.15, 0.15],
)

# Simulate an alignment under that stationary composition.
composition_alignment = reference.pcm.simulate_sequence_alignment(
    nsites=2000, model=composition_model, seed=21, return_type="alignment",
)

# Fit F81 while retaining the estimated frequencies and distances.
f81 = toytree.infer.sequence_distance_matrix(
    composition_alignment, model="F81", full=True,
)

# Fit TN93 to the same observations for comparison.
tn93 = toytree.infer.sequence_distance_matrix(
    composition_alignment, model="TN93", full=True,
)
```


```python
# Compare a single pair before inspecting the frequency report.
print(f"a–d F81:  {f81['distances'].loc['a', 'd']:.4f}")
print(f"a–d TN93: {tn93['distances'].loc['a', 'd']:.4f}")
```

    a–d F81:  0.2897
    a–d TN93: 0.2898



```python
# Alignment-wide frequencies are repeated for each unordered pair.
tn93["base_frequencies"].head(4)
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
      <th>taxon1</th>
      <th>taxon2</th>
      <th>A</th>
      <th>C</th>
      <th>G</th>
      <th>T</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>a</td>
      <td>b</td>
      <td>0.497</td>
      <td>0.20275</td>
      <td>0.15075</td>
      <td>0.1495</td>
    </tr>
    <tr>
      <th>1</th>
      <td>a</td>
      <td>c</td>
      <td>0.497</td>
      <td>0.20275</td>
      <td>0.15075</td>
      <td>0.1495</td>
    </tr>
    <tr>
      <th>2</th>
      <td>a</td>
      <td>d</td>
      <td>0.497</td>
      <td>0.20275</td>
      <td>0.15075</td>
      <td>0.1495</td>
    </tr>
    <tr>
      <th>3</th>
      <td>b</td>
      <td>c</td>
      <td>0.497</td>
      <td>0.20275</td>
      <td>0.15075</td>
      <td>0.1495</td>
    </tr>
  </tbody>
</table>
</div>



These are finite estimates under different substitution assumptions. The reported A/C/G/T values make the composition correction reproducible. They are estimates of equilibrium composition, not measurements of substitution rates.

Use `base_frequencies="pairwise"` to estimate composition from the two sequences at their comparable sites. This can vary across pairs. Alternatively, supply a mapping with exactly A/C/G/T keys or a four-element vector in that order; proportions must be finite, nonnegative, and sum to one (absolute tolerance 1e-12). Explicit frequency arguments are rejected for p, JC69, and K80.

With alignment-wide frequencies, adding another sequence can change an existing pair's correction. Pairwise and supplied frequencies avoid this dependence under pairwise deletion. Complete deletion can still change the retained sites when rows are added.


```python
# Use a specified composition instead of estimating it from these rows.
specified = toytree.infer.sequence_distance_matrix(
    composition_alignment, model="TN93",
    base_frequencies={"A": 0.5, "C": 0.2, "G": 0.15, "T": 0.15},
)

# Alternatively, estimate a separate composition for each pair.
pair_composition = toytree.infer.sequence_distance_matrix(
    composition_alignment, model="TN93",
    base_frequencies="pairwise", full=True,
)
```

## Missing observations

Lowercase DNA is normalized. Ambiguous IUPAC bases (`N`, `R`, etc.), gaps, `?`, and `.` are treated as missing by default (`ambiguity="missing"`). Pairwise deletion, the default, retains sites observed as A/C/G/T in both sequences. Consequently, different pairs can use different sites. Inspect `n_sites` rather than treating all distances as equally well informed.

Complete deletion retains only sites observed in every sequence. It gives all pairs the same site set but can discard substantial data.


```python
# Mask one observed base without changing the original alignment.
characters = alignment.to_numpy()
characters[0, 0] = b"N"

# Rebuild an alignment from the edited copy with the original names.
incomplete = toytree.Alignment(characters, names=alignment.names)

# Return distances and the amount of data behind each pair.
pairwise = toytree.infer.sequence_distance_matrix(
    incomplete, model="K80", full=True,
)

# Alternatively, use the same complete sites for every pair.
complete = toytree.infer.sequence_distance_matrix(
    incomplete, model="K80", deletion="complete", full=True,
)
```


```python
# Compare how many sites support the same two pairwise distances.
print("Pair       Pairwise  Complete")
for first, second in [("a", "b"), ("b", "c")]:
    print(
        f"{first}, {second}       "
        f"{pairwise['n_sites'].loc[first, second]:>3}       "
        f"{complete['n_sites'].loc[first, second]:>3}"
    )
```

    Pair       Pairwise  Complete
    a, b       1999       1999
    b, c       2000       1999


Masking the first base of `a` leaves 1,999 comparable sites for `a,b` under either policy. Pairwise deletion retains all 2,000 sites for `b,c`; complete deletion drops that site from every comparison and leaves 1,999. Pairwise distances can therefore describe different site sets, while complete deletion can discard observations that were usable for some pairs. The counts describe data coverage, not confidence intervals.

## Partially ambiguous bases

An IUPAC code can describe uncertainty about a base. With `ambiguity="fractional"`, each represented base is assigned equal weight: R means A or G, each with probability one half. Comparing A–R therefore contributes half a match and half an A↔G transition. Comparing R–R also contributes half a mismatch because the two bases are treated as independent draws. The matrix diagonal remains zero, but distinct rows with identical partial codes can have positive distances.

This is an assumption-based expected count, not likelihood marginalization. It does not model a polymorphic genotype or use sequencing quality scores. N, gaps, `?`, and `.` remain missing under both policies.


```python
# Parse a tiny controlled example of A–R and R–R comparisons.
uncertain = toytree.Alignment.from_string(
    """>a
AACGT
>b
RACGT
>c
RACGT
""",
    format="fasta",
)

# Exclude partial codes when counting comparable observations.
missing_codes = toytree.infer.sequence_distance_matrix(
    uncertain, ambiguity="missing", full=True,
)

# Retain partial codes using their fractional base contributions.
fractional_codes = toytree.infer.sequence_distance_matrix(
    uncertain, ambiguity="fractional", full=True,
)
```


```python
# Show the distances and retained-site counts for A–R and R–R.
for pair in [("a", "b"), ("b", "c")]:
    print(f"Pair {pair}:")
    for label, result in [("missing", missing_codes),
                          ("fractional", fractional_codes)]:
        distance = result["distances"].loc[pair]
        sites = result["n_sites"].loc[pair]
        partial = result["n_ambiguous_sites"].loc[pair]
        print(
            f"  {label}: distance={distance:.2f}, "
            f"sites={sites}, partial={partial}"
        )
```

    Pair ('a', 'b'):
      missing: distance=0.00, sites=4, partial=0
      fractional: distance=0.10, sites=5, partial=1
    Pair ('b', 'c'):
      missing: distance=0.00, sites=4, partial=0
      fractional: distance=0.10, sites=5, partial=1


Both pairs have distance zero across four sites when R is missing. Fractional counting retains five sites and produces distance 0.10: half an expected mismatch divided by five. `n_ambiguous_sites` identifies how many retained sites involved a partial code. These are integer coverage counts, not equivalent amounts of statistical information.

The same expected transition and transversion counts can be used with the correction models. Partial bases also contribute fractional weights to estimated frequencies. Under complete deletion, a partial code is usable only when fractional handling is enabled; a fully missing observation still removes the column.

## Undefined distances

A pair with no comparable sites has no distance estimate. JC69 is also undefined when the mismatch fraction is at least 0.75; K80 has separate limits involving transitions and transversions. The default is to raise an explanatory error. `on_invalid="nan"` instead warns once, retains undefined values as NaN, and records the affected pairs. NJ and BIONJ reject these nonfinite matrices; they are not repaired automatically.

F81 additionally requires positive base diversity; TN93 currently requires all four base frequencies to be positive. Empirical frequencies that fail those conditions yield explicit invalid-pair reasons. No pseudocounts are added. Saturation thresholds for these models depend on the frequencies used. Malformed supplied frequencies always raise an error, even with `on_invalid="nan"`.


```python
# Parse a pair at the JC69 saturation boundary.
saturated_alignment = toytree.Alignment.from_string(
    """>first
AAAA
>second
ACGT
""",
    format="fasta",
)

# Retain the undefined correction so we can inspect its reason.
saturated = toytree.infer.sequence_distance_matrix(
    saturated_alignment, model="JC69", on_invalid="nan", full=True,
)
```

    /tmp/ipykernel_1379013/171289388.py:12: UserWarning: 1 invalid sequence-distance pair(s); first: ('first', 'second', 'saturated_JC69').
      saturated = toytree.infer.sequence_distance_matrix(



```python
# Explain which pair lacks a finite estimate.
saturated["invalid_pairs"]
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
      <th>taxon1</th>
      <th>taxon2</th>
      <th>reason</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>first</td>
      <td>second</td>
      <td>saturated_JC69</td>
    </tr>
  </tbody>
</table>
</div>




```python
# Parse sequences with no shared observed sites.
disjoint_alignment = toytree.Alignment.from_string(
    """>first
ACNN
>second
NNGT
""",
    format="fasta",
)

# Record missing information as a separate failure from saturation.
no_overlap = toytree.infer.sequence_distance_matrix(
    disjoint_alignment, on_invalid="nan", full=True,
)
```

    /tmp/ipykernel_1379013/2464597892.py:12: UserWarning: 1 invalid sequence-distance pair(s); first: ('first', 'second', 'no_comparable_sites').
      no_overlap = toytree.infer.sequence_distance_matrix(



```python
# Distinguish missing information from a saturated correction.
no_overlap["invalid_pairs"]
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
      <th>taxon1</th>
      <th>taxon2</th>
      <th>reason</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>first</td>
      <td>second</td>
      <td>no_comparable_sites</td>
    </tr>
  </tbody>
</table>
</div>



## Limitations

Alignment errors, changing base composition across lineages, rate variation, and biased missingness can make these simple distances misleading. Corrections near saturation can be unstable even when finite. The function neither chooses a model nor estimates uncertainty. A finite matrix permits numerical inference; it does not establish that a tree or its evolutionary interpretation is correct.

## Validation

We developed tests for counting, corrections, missing observations, saturation, input preservation, and label handling. Saved numerical results agree with `ape::dist.dna` under matched deletion policies and, for F81/TN93, identical supplied base frequencies. Fractional contributions are independently checked by enumerating the represented bases. See the [test and validation summary](https://github.com/eaton-lab/toytree/blob/master/validation/sequence_distance_fit/README.md) for reference versions, coverage, and limitations.

## References

Jukes and Cantor (1969), *Evolution of protein molecules*, introduces JC69. [Kimura (1980)](https://doi.org/10.1007/BF01731581) introduces the two-parameter correction. F81 is described by [Felsenstein (1981)](https://doi.org/10.1007/BF01734359); TN93 by [Tamura and Nei (1993)](https://doi.org/10.1093/oxfordjournals.molbev.a040023). [ape's `dist.dna`](https://search.r-project.org/CRAN/refmans/ape/html/dist.dna.html) provides the independent numerical reference.
