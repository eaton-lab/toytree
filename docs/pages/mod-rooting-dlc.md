<div class="nb-md-page-hook" aria-hidden="true"></div>

# Gene-tree rooting

A rooted species tree can help orient a gene tree when gene copies have known species assignments. `root_on_minimal_dlc` evaluates each possible gene-tree root by reconciling its relationships with that species tree and minimizing a weighted event count.

ToyTree uses deterministic lowest-common-ancestor (LCA) mapping to count duplications, losses, and extra lineages. This is a reconciliation cost criterion, not the full DLCpar optimization of [Wu et al. (2014)](#references) or a probabilistic duplication–loss–coalescence model. The species-tree root and gene-to-species assignments are inputs, not estimated here.

## Trees and species assignments

The species tree below places `A` and `B` together. The gene tree has two copies from species `A`. An `imap` dictionary explicitly connects each gene-copy name to its species.


```python
import toytree
```


```python
species = toytree.tree("((A,B),C);")
genes = toytree.tree("(((a1,a2),b1),c1);").unroot()
imap = {"a1": "A", "a2": "A", "b1": "B", "c1": "C"}

# Compare the supplied species relationships and unrooted gene relationships.
toytree.mtree([species, genes]).draw(
    shape=(1, 2), layout="d",
    tip_labels_style={"font-size": 12},
    width=560,
    label=["Rooted species tree", "Unrooted gene tree"],
);
```


<div class="toyplot" id="t91bc2f7b74b749fa9957d7f88bcb0a97" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="560.0px" height="250.0px" viewBox="0 0 560.0 250.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="te4c2e32837fc4002b4ca64aebc21fc6a"><g class="toyplot-coordinates-Cartesian" id="t669eeffb81314a2e932347034f1ff5ed"><clipPath id="te7caec8027864c868a64b5d1beb69151"><rect x="20.0" y="40.0" width="260.0" height="170.0"></rect></clipPath><g clip-path="url(#te7caec8027864c868a64b5d1beb69151)"><g class="toytree-mark-Toytree" id="t468091a333294a55a64458097d349a7f"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 93.6 116.6 L 37.2 116.6 L 37.2 182.2" id="3,0" style=""></path><path d="M 93.6 116.6 L 150.0 116.6 L 150.0 182.2" id="3,1" style=""></path><path d="M 178.2 51.0 L 262.8 51.0 L 262.8 116.6" id="4,2" style=""></path><path d="M 178.2 51.0 L 93.6 51.0 L 93.6 116.6" id="4,3" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(37.1756,182.249)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">A</text></g><g class="toytree-TipLabel" transform="translate(150,182.249)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">B</text></g><g class="toytree-TipLabel" transform="translate(262.824,116.617)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">C</text></g></g></g></g><g transform="translate(150.0,42.0)"><text x="-66.521" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Rooted species tree</text></g></g><g class="toyplot-coordinates-Cartesian" id="t1cf7c64c798c4062a943986529c7a10e"><clipPath id="t9e1906e574fe4b7b8a3b50a20808e87d"><rect x="300.0" y="40.0" width="260.0" height="170.0"></rect></clipPath><g clip-path="url(#t9e1906e574fe4b7b8a3b50a20808e87d)"><g class="toytree-mark-Toytree" id="t3290ab1d3cee463bb2c6313ec3695386"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 354.8 113.9 L 317.2 113.9 L 317.2 176.7" id="4,0" style=""></path><path d="M 354.8 113.9 L 392.4 113.9 L 392.4 176.7" id="4,1" style=""></path><path d="M 455.1 51.0 L 467.6 51.0 L 467.6 113.9" id="5,2" style=""></path><path d="M 455.1 51.0 L 542.8 51.0 L 542.8 176.7" id="5,3" style=""></path><path d="M 455.1 51.0 L 354.8 51.0 L 354.8 113.9" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(317.199,176.74)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">a1</text></g><g class="toytree-TipLabel" transform="translate(392.4,176.74)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">a2</text></g><g class="toytree-TipLabel" transform="translate(467.6,113.868)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">b1</text></g><g class="toytree-TipLabel" transform="translate(542.801,176.74)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">c1</text></g></g></g></g><g transform="translate(430.0,42.0)"><text x="-64.176" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Unrooted gene tree</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


The gene tree has an extra tip because `A` has two sampled copies. The aim is to find a root that explains the gene relationships with a low reconciliation cost, given the species tree.

## Choose a root

The default score is `3 * duplications + losses`. The extra-lineage component is calculated but has weight zero by default. These weights are relative costs, not evolutionary rates.


```python
# Search gene-tree root edges using the default event costs.
rooted, stats = genes.mod.root_on_minimal_dlc(
    species, imap=imap, return_stats=True,
)
rooted.draw();
```


<div class="toyplot" id="t799046f16c684f3cb8103c61b37f9470" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="275.0px" viewBox="0 0 300.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t0d9fbfa0a67c4aed9e53e487442bf452"><g class="toyplot-coordinates-Cartesian" id="t4f7cc48efe2b4cb1867c97a9bc8d8fe2"><clipPath id="td9f51cb7376749f5ab96f5c6dec7edfb"><rect x="35.0" y="35.0" width="230.0" height="205.0"></rect></clipPath><g clip-path="url(#td9f51cb7376749f5ab96f5c6dec7edfb)"><g class="toytree-mark-Toytree" id="taf0637b9661841859ef9491319343735"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 51.0 157.6 L 51.0 217.8 L 107.9 217.8" id="6,0" style=""></path><path d="M 164.8 137.5 L 164.8 164.3 L 221.7 164.3" id="4,1" style=""></path><path d="M 164.8 137.5 L 164.8 110.7 L 221.7 110.7" id="4,2" style=""></path><path d="M 107.9 97.3 L 107.9 57.2 L 164.8 57.2" id="5,3" style=""></path><path d="M 107.9 97.3 L 107.9 137.5 L 164.8 137.5" id="5,4" style=""></path><path d="M 51.0 157.6 L 51.0 97.3 L 107.9 97.3" id="6,5" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(107.909,217.804)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">c1</text></g><g class="toytree-TipLabel" transform="translate(221.732,164.268)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">a1</text></g><g class="toytree-TipLabel" transform="translate(221.732,110.732)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">a2</text></g><g class="toytree-TipLabel" transform="translate(164.821,57.1963)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">b1</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>



```python
# Summarize the winning reconciliation separately from the fit call.
print(stats["best_counts"])
print("Weighted cost:", stats["best_score"])
```

    {'duplications': 1, 'losses': 0, 'coalescences': 0}
    Weighted cost: 3.0


For this example, the selected rooting requires one duplication and no losses or extra lineages, giving cost three. The duplicated copies `a1` and `a2` can be explained within species `A`. This is a parsimonious explanation under the supplied species tree and costs, not proof of the historical events.

## Compare candidate roots

With `return_stats=True`, `score_table` reports the counts for every candidate. Its `edge_idx` refers to the **unrooted search tree**, so translate those indices into tip sets before comparing them with a rerooted drawing.


```python
# Describe edges by the tips on their two sides.
search = genes.unroot()
all_tips = set(search.get_tip_labels())
table = stats["score_table"].copy()
table["split"] = [
    " + ".join(sorted(search[int(i)].get_leaf_names())) + " | "
    + " + ".join(sorted(all_tips - set(search[int(i)].get_leaf_names())))
    for i in table.edge_idx
]
table[["split", "duplications", "losses", "coalescences", "score"]]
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
      <th>split</th>
      <th>duplications</th>
      <th>losses</th>
      <th>coalescences</th>
      <th>score</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>c1 | a1 + a2 + b1</td>
      <td>1</td>
      <td>0</td>
      <td>0</td>
      <td>3.0</td>
    </tr>
    <tr>
      <th>1</th>
      <td>a1 + a2 | b1 + c1</td>
      <td>2</td>
      <td>3</td>
      <td>1</td>
      <td>9.0</td>
    </tr>
    <tr>
      <th>2</th>
      <td>b1 | a1 + a2 + c1</td>
      <td>2</td>
      <td>3</td>
      <td>1</td>
      <td>9.0</td>
    </tr>
    <tr>
      <th>3</th>
      <td>a1 | a2 + b1 + c1</td>
      <td>2</td>
      <td>5</td>
      <td>3</td>
      <td>11.0</td>
    </tr>
    <tr>
      <th>4</th>
      <td>a2 | a1 + b1 + c1</td>
      <td>2</td>
      <td>5</td>
      <td>3</td>
      <td>11.0</td>
    </tr>
  </tbody>
</table>
</div>



The table shows why the winning split costs less than its alternatives. The column named `coalescences` counts extra lineages across species-tree branches under this mapping; it is not a count of observed coalescent events.

When several candidates share the minimum cost, `n_tied_best` and `tied_best_edge_idxs` retain that information. ToyTree chooses among them using smaller root-to-tip distance variation, then candidate index. That secondary choice is not additional reconciliation support. The selected branch is bisected; event counts do not estimate a position within it.

## Change event costs

To include extra lineages in the objective, set a positive `weight_coalescences`. Comparing costs is useful for checking how an assumed penalty influences the selected rooting.


```python
# Penalize extra lineages as well as duplications and losses.
weighted, weighted_stats = genes.mod.root_on_minimal_dlc(
    species, imap=imap, weight_coalescences=2,
    return_stats=True, store_scores=True,
)
print(weighted_stats["best_counts"])
print("Weighted cost:", weighted_stats["best_score"])
```

    {'duplications': 1, 'losses': 0, 'coalescences': 0}
    Weighted cost: 3.0


The optimum remains the one-duplication explanation in this example: it has no extra lineages to penalize. Other gene trees can have competing explanations whose ranking changes with the costs.

### Saving candidate scores

DLC returns a rooted tree without score fields by default. Set `store_scores=True`
to save edge-owned scores, and use `prefix` to distinguish repeated analyses.
Existing output attributes or metadata declarations are protected; explicit
`overwrite_features=True` replaces the selected pair and its metadata.
The CLI uses `--store-scores --prefix reconciliation` for this workflow.


```python
scored = genes.mod.root_on_minimal_dlc(
    species,
    imap=imap,
    store_scores=True,
    prefix="reconciliation",
)

scored.draw(width=560, edge_labels=("reconciliation_DLC", "{:.0f}"));
```


<div class="toyplot" id="t3fd6eb2d859847dbb138cc4745e2685a" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="560.0px" height="275.0px" viewBox="0 0 560.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t1e55a6b0a3c541ed9a110aae35b9ebb6"><g class="toyplot-coordinates-Cartesian" id="t598944fed72a4a9d81f43865e39252da"><clipPath id="t19458f549cb446f5be83a9fa0125ad29"><rect x="35.0" y="35.0" width="490.0" height="205.0"></rect></clipPath><g clip-path="url(#t19458f549cb446f5be83a9fa0125ad29)"><g class="toytree-mark-Toytree" id="te29e054feb09498f9092f7309c2590e4"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 51.0 157.6 L 51.0 217.8 L 194.6 217.8" id="6,0" style=""></path><path d="M 338.2 137.5 L 338.2 164.3 L 481.8 164.3" id="4,1" style=""></path><path d="M 338.2 137.5 L 338.2 110.7 L 481.8 110.7" id="4,2" style=""></path><path d="M 194.6 97.3 L 194.6 57.2 L 338.2 57.2" id="5,3" style=""></path><path d="M 194.6 97.3 L 194.6 137.5 L 338.2 137.5" id="5,4" style=""></path><path d="M 51.0 157.6 L 51.0 97.3 L 194.6 97.3" id="6,5" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-EdgeLabels"><g class="toytree-EdgeLabel" transform="translate(266.38,137.5)"><text x="-2.5020000000000002" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">9</text></g><g class="toytree-EdgeLabel" transform="translate(122.791,97.3276)"><text x="-2.5020000000000002" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">3</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(194.585,217.845)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">c1</text></g><g class="toytree-TipLabel" transform="translate(481.764,164.282)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">a1</text></g><g class="toytree-TipLabel" transform="translate(481.764,110.718)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">a2</text></g><g class="toytree-TipLabel" transform="translate(338.175,57.1552)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">b1</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


With `store_scores=True`, branches carry `DLC` scores and `DLC_root_prob` values. The latter assigns equal weight to tied minimum-cost candidates and zero to others. Despite its name, it is not a posterior probability. As with MAD, the two basal branches repeat one split's value.

## Command-line reconciliation

```bash
toytree root dlc -i GENE.nwk --species-tree SPECIES.nwk --imap IMAP.tsv \
  --weight-duplications 3 --weight-losses 1 --weight-coalescences 0 \
  --stats --store-scores -o ROOTED.nwk
```

The headerless mapping table's first two columns are gene and species labels.
Without `--imap`, names match exactly unless delimiter parsing is requested.
For labels such as `A|copy1`, use `--delim '\|' --delim-idxs 0` to select `A`.
Do not combine table and delimiter mapping. Invalid, incomplete, or conflicting
assignments are rejected before writing output; literal `NA` names are retained.

`--stats` prints the winning edge, score, candidate count, and tied-best count
to stderr. `--store-scores` independently retains `DLC` and `DLC_root_prob`
features for later inspection or drawing. Neither flag is enabled by default.

## Inputs and validation

The species tree must be rooted and the input trees must meet the reconciliation method's binary-tree requirements. Supply every gene-to-species assignment; if `imap` is omitted, exact tip-name matching is used where possible. Weights must be finite and non-negative. Branch lengths affect the secondary clock-variation tie-break, not the event counts themselves.

Tests check the hand-worked one-duplication example, arithmetic of weighted costs, tied candidates, and rejection of invalid mappings without changing the input gene tree. They do not establish equivalence with DLCpar. See the [validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/rooting).

## References

- Wu, Y.-C., Rasmussen, M. D., Bansal, M. S., and Kellis, M. (2014). [Most parsimonious reconciliation in the presence of gene duplication, loss, and deep coalescence using labeled coalescent trees](https://doi.org/10.1101/gr.161968.113). *Genome Research*, 24, 475–486. Background on DLC reconciliation and the distinct DLCpar algorithm.
