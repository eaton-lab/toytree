<div class="nb-md-page-hook" aria-hidden="true"></div>

# Generalized split distances

Exact-match RF treats every nonidentical split as a mismatch. Generalized methods instead assign a score to each possible pair of splits, then find an optimal one-to-one matching. A smaller distance means better agreement under the chosen scoring rule; the rules are not interchangeable.


```python
import toytree
import pandas as pd
```


```python
# These trees share one internal split and differ in the other.
first = toytree.tree("(((a:1,b:1):1,c:1):1,(d:1,e:1):1);")
second = toytree.tree("(((a:1,c:1):1,b:1):1,(d:1,e:1):1);")

# Draw the two inputs before comparing their relationships.
toytree.mtree([first, second]).draw(
    shape=(1, 2), layout="r", width=580, height=300,
    tip_labels_style={"font-size": 14}, label=["First", "Second"],
    use_edge_lengths=False,
);
```


<div class="toyplot" id="ta4babdb39b424aa88ee651cead8998ab" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="580.0px" height="300.0px" viewBox="0 0 580.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t45465246aaeb4ad0877df6cf63842a34"><g class="toyplot-coordinates-Cartesian" id="t76e23e23fbf941ed889ef927051f60c3"><clipPath id="t8da143ec147249b2b17671e445b0605c"><rect x="20.0" y="40.0" width="270.0" height="220.0"></rect></clipPath><g clip-path="url(#t8da143ec147249b2b17671e445b0605c)"><g class="toytree-mark-Toytree" id="t329a004c282541e68b492090145ed989"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 185.2 218.7 L 185.2 241.7 L 262.3 241.7" id="5,0" style=""></path><path d="M 185.2 218.7 L 185.2 195.8 L 262.3 195.8" id="5,1" style=""></path><path d="M 108.1 184.4 L 108.1 150.0 L 262.3 150.0" id="6,2" style=""></path><path d="M 185.2 81.3 L 185.2 104.2 L 262.3 104.2" id="7,3" style=""></path><path d="M 185.2 81.3 L 185.2 58.3 L 262.3 58.3" id="7,4" style=""></path><path d="M 108.1 184.4 L 108.1 218.7 L 185.2 218.7" id="6,5" style=""></path><path d="M 31.0 132.8 L 31.0 184.4 L 108.1 184.4" id="8,6" style=""></path><path d="M 31.0 132.8 L 31.0 81.3 L 185.2 81.3" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(262.309,241.654)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(262.309,195.827)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(262.309,150)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(262.309,104.173)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(262.309,58.3457)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(155.0,42.0)"><text x="-15.169000000000002" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">First</text></g></g><g class="toyplot-coordinates-Cartesian" id="t32df6ac2c8d84e16bb6eaf97a77f8d52"><clipPath id="te28f39b03f9047f496e8fb6e89cba961"><rect x="310.0" y="40.0" width="270.0" height="220.0"></rect></clipPath><g clip-path="url(#te28f39b03f9047f496e8fb6e89cba961)"><g class="toytree-mark-Toytree" id="t1089f4bfdf6e48519f43703752b679ba"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 475.2 218.7 L 475.2 241.7 L 552.3 241.7" id="5,0" style=""></path><path d="M 475.2 218.7 L 475.2 195.8 L 552.3 195.8" id="5,1" style=""></path><path d="M 398.1 184.4 L 398.1 150.0 L 552.3 150.0" id="6,2" style=""></path><path d="M 475.2 81.3 L 475.2 104.2 L 552.3 104.2" id="7,3" style=""></path><path d="M 475.2 81.3 L 475.2 58.3 L 552.3 58.3" id="7,4" style=""></path><path d="M 398.1 184.4 L 398.1 218.7 L 475.2 218.7" id="6,5" style=""></path><path d="M 321.0 132.8 L 321.0 184.4 L 398.1 184.4" id="8,6" style=""></path><path d="M 321.0 132.8 L 321.0 81.3 L 475.2 81.3" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(552.309,241.654)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(552.309,195.827)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(552.309,150)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(552.309,104.173)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(552.309,58.3457)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(445.0,42.0)"><text x="-25.284000000000002" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Second</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


## get_treedist_rfg_ms

Matching split distance minimizes the number of tips that must change sides across the matched splits. It does not count actual tree rearrangements. This implementation supports binary unrooted topologies only; unresolved inputs raise an error. [Bogdanowicz and Giaro (2012)](https://doi.org/10.1109/TCBB.2011.48) define the matching approach.


```python
# Compute the raw matching cost; normalization is not supported.
first.distance.get_treedist_rfg_ms(second, normalize=False)
```




    2.0



The score is 2. The shared split costs zero; matching the other split requires two tips to change sides. Do not assume this equals an NNI or SPR distance.

## get_treedist_rfg_msi

Matching split information maximizes information in the portions of paired splits that can agree. The distance subtracts twice the optimally shared score from the information in both trees. MSI defaults to raw output, as do the other RF-family methods. Use `normalize=True` explicitly for a normalized comparison.


```python
# Compute matching split information in bits.
msi = first.distance.get_treedist_rfg_msi(second)

# Compute its normalized form for comparison.
msi_normalized = first.distance.get_treedist_rfg_msi(second, normalize=True)
```


```python
# Display the computed scores together.
pd.Series({
    "MSI (bits)": msi,
    "Normalized MSI": msi_normalized,
})
```




    MSI (bits)        2.947862
    Normalized MSI    0.317394
    dtype: float64



The normalized result is about 0.317, below normalized RF (0.5): partial agreement receives credit even though one split is not identical.

## get_treedist_rfg_spi

Shared phylogenetic information measures how much two compatible splits jointly narrow the set of possible trees. Conflicting splits share zero under this criterion.


```python
# Compute shared phylogenetic information distance in bits.
spi = first.distance.get_treedist_rfg_spi(second, normalize=False)

# Compute its normalized form for comparison.
spi_normalized = first.distance.get_treedist_rfg_spi(second, normalize=True)
```


```python
# Display the computed scores together.
pd.Series({
    "SPI distance (bits)": spi,
    "Normalized SPI": spi_normalized,
})
```




    SPI distance (bits)    4.643856
    Normalized SPI         0.500000
    dtype: float64



For this example the conflicting pair receives no partial credit; normalized SPI is 0.5. This contrasts with MSI above.

## get_treedist_rfg_mci

Mutual clustering information treats the two sides of each split as a binary grouping of tips. It measures shared grouping information using entropy, then optimally matches splits. These bits describe clustering uncertainty, not the split-occurrence probabilities used by RFI and SPI.


```python
# Compute normalized mutual clustering information distance.
mci_normalized = first.distance.get_treedist_rfg_mci(second, normalize=True)
```


```python
# Compare MCI with the normalized scores computed above.
pd.Series({
    "MSI": msi_normalized,
    "SPI": spi_normalized,
    "MCI": mci_normalized,
})
```




    MSI    0.317394
    SPI    0.500000
    MCI    0.489715
    dtype: float64



The different values reflect different definitions of partial agreement. Select a criterion that fits the question rather than treating the smallest result as the best method. [Smith (2020)](https://doi.org/10.1093/bioinformatics/btaa614) develops these information-based comparisons.

## Resolution, normalization, and cost

The information-based methods support unequal numbers of splits: unmatched information remains in the distance. Two empty split sets give distance zero; an empty set versus a resolved tree gives normalized distance one. MS rejects unresolved topology instead of silently dropping unmatched splits.

Split-pair tables require quadratic storage in the number of splits, followed by an assignment optimization. Keep exploratory all-pairs comparisons small. These are topological comparisons: branch lengths, root stems, and support do not supply weights.

The older bound `get_trees_mutual_clust_info_dist` helper delegates to the same MCI calculation. Its `get_trees_mutual_clust_info_dist_from_biparts` companion accepts two explicit split collections. Prefer the public `get_treedist_rfg_mci` entry point for tree inputs.

## Validation

We check small optimal matchings by enumerating every assignment, validate information formulas against exact tree counts, and test symmetry, identical inputs, unresolved cases, and numerical stability. These checks do not establish that one score is universally preferable. See the [test and validation summary](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/distance/README.md) for reproducible checks and their limits.

## References

[Robinson and Foulds (1981)](https://doi.org/10.1016/0025-5564(81)90043-2) define split-based tree comparison. [Smith (2020)](https://doi.org/10.1093/bioinformatics/btaa614) develops information-based generalized comparisons.
