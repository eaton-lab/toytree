<div class="nb-md-page-hook" aria-hidden="true"></div>

# Fetch trees from taxonomy and synthesis

[Overview](otol.md) · [Names](otol-names.md) · [API reference](otol-api.md) · [TimeTree](otol-timetree.md)

Both builders accept the reviewed DataFrame from `resolve_taxonomic_names` and return a `ToyTree`. They answer different questions: taxonomy describes nested classification; synthesis provides a topology assembled from phylogenetic evidence and taxonomy. Neither function estimates ages, substitution lengths, or branch support.

## Which builder should I use?

| Need | Method/options | Consequence |
| --- | --- | --- |
| Represent accepted classification | `fetch_tree_from_taxonomy` | Merge taxonomy ancestor identities; preserve ranks as metadata |
| Follow the synthetic topology directly | `fetch_tree_from_synthesis(..., constrain_by_taxonomy=False)` | Preserve synthesis relationships, including disagreements with classification |
| Keep taxonomy clades and refine compatible polytomies | `fetch_tree_from_synthesis(..., constrain_by_taxonomy=True)` (default) | Start with taxonomy; only compatible synthesis refinements are accepted |
| Get dates for the resulting branching events | A subsequent `get_timetree_node_ages` call | Separate data source and separate validation step |

Choose constraints based on the scientific purpose. A constrained tree is not simply the raw synthetic tree with prettier labels, and extra resolution is not automatically stronger evidence.


```python
import pandas as pd
import toytree

```


```python
otol = toytree.otol

resolved = otol.resolve_taxonomic_names(
    ["Homo sapiens", "Pan troglodytes", "Gorilla gorilla", "Pongo abelii"],
    on_ambiguous="raise", on_unresolved="raise", on_duplicate="raise",
)
taxonomy = otol.fetch_tree_from_taxonomy(resolved)
synthesis = otol.fetch_tree_from_synthesis(resolved, constrain_by_taxonomy=False)
constrained = otol.fetch_tree_from_synthesis(resolved, constrain_by_taxonomy=True)
pd.DataFrame([
    {"builder": label, "tips": tree.ntips, "nodes": tree.nnodes,
     "unary nodes": sum(len(node.children) == 1 for node in tree),
     "polytomies": sum(len(node.children) > 2 for node in tree)}
    for label, tree in [("taxonomy", taxonomy), ("synthesis", synthesis),
                        ("taxonomy-constrained synthesis", constrained)]
])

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
      <th>builder</th>
      <th>tips</th>
      <th>nodes</th>
      <th>unary nodes</th>
      <th>polytomies</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>taxonomy</td>
      <td>4</td>
      <td>41</td>
      <td>35</td>
      <td>1</td>
    </tr>
    <tr>
      <th>1</th>
      <td>synthesis</td>
      <td>4</td>
      <td>24</td>
      <td>17</td>
      <td>0</td>
    </tr>
    <tr>
      <th>2</th>
      <td>taxonomy-constrained synthesis</td>
      <td>4</td>
      <td>42</td>
      <td>35</td>
      <td>0</td>
    </tr>
  </tbody>
</table>
</div>



## Parameters

```python
fetch_tree_from_taxonomy(
    resolved, label_template="{matched_name}_ott{ott_id}", force_as_tips=True,
)
fetch_tree_from_synthesis(
    resolved, label_template="{matched_name}_ott{ott_id}",
    constrain_by_taxonomy=True, force_as_tips=True,
)
```

| Parameter | Contract |
| --- | --- |
| `resolved` | DataFrame with `query`, `status`, `matched_name`, `ott_id`; all rows matched and IDs present/unique. `ncbi_id` may be missing. The input is not mutated. |
| `label_template` | Python template using `key`, `query`, `matched_name`, `ott_id`, `ncbi_id`, `query_id`, or `ncbi_suffix`. Formatted query labels must be unique; whitespace becomes underscores. |
| `force_as_tips` | Represent queried ancestors as terminal placeholders where supported; otherwise retain them internally. This does not infer a new biological lineage. |
| `constrain_by_taxonomy` | Synthesis only: preserve taxonomy clades and refine compatible multifurcations, or use synthesis directly. |

`query_id` is derived from the query string (falling back to the row index), not a stable service identifier. `ncbi_suffix` is `_ncbi<ID>` when present and empty when missing. Use `key` for your own stable sample labels. `taxon_name` is not a template field; copy accepted names into `matched_name` if needed, as shown on the [name-resolution page](otol-names.md).

## How taxonomy is assembled

For each OTT taxon, the builder requests its lineage and merges shared ancestor **identities** into one tree. It does not cluster numeric rank codes or infer metric distances between taxonomic ranks. Nodes retain `ott_id`, `ncbi_id`, and `taxonomic_rank`. NCBI cross-references for queried taxa and internal ancestors are reused from returned taxonomy records and lineages; non-missing values in your resolution table take precedence. Missing mappings remain `<NA>`.

The full ancestry can extend above the MRCA of the sampled taxa and contain unary nodes. If records form disconnected components, an artificial `taxonomy_root` joins them; such a root is a bookkeeping device. Inconsistent reported parentage or missing required records causes an error.


```python
taxonomy.get_node_data().reindex(
    columns=["idx", "name", "ott_id", "ncbi_id", "taxonomic_rank"],
).tail(8)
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
      <th>idx</th>
      <th>name</th>
      <th>ott_id</th>
      <th>ncbi_id</th>
      <th>taxonomic_rank</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>33</th>
      <td>33</td>
      <td>Bilateria_ott117569</td>
      <td>117569</td>
      <td>33213</td>
      <td>no rank</td>
    </tr>
    <tr>
      <th>34</th>
      <td>34</td>
      <td>Eumetazoa_ott641038</td>
      <td>641038</td>
      <td>6072</td>
      <td>no rank</td>
    </tr>
    <tr>
      <th>35</th>
      <td>35</td>
      <td>Metazoa_ott691846</td>
      <td>691846</td>
      <td>33208</td>
      <td>kingdom</td>
    </tr>
    <tr>
      <th>36</th>
      <td>36</td>
      <td>Holozoa_ott5246131</td>
      <td>5246131</td>
      <td>&lt;NA&gt;</td>
      <td>no rank</td>
    </tr>
    <tr>
      <th>37</th>
      <td>37</td>
      <td>Opisthokonta_ott332573</td>
      <td>332573</td>
      <td>33154</td>
      <td>no rank</td>
    </tr>
    <tr>
      <th>38</th>
      <td>38</td>
      <td>Eukaryota_ott304358</td>
      <td>304358</td>
      <td>2759</td>
      <td>domain</td>
    </tr>
    <tr>
      <th>39</th>
      <td>39</td>
      <td>cellular_organisms_ott93302</td>
      <td>93302</td>
      <td>131567</td>
      <td>no rank</td>
    </tr>
    <tr>
      <th>40</th>
      <td>40</td>
      <td>life_ott805080</td>
      <td>805080</td>
      <td>1</td>
      <td>no rank</td>
    </tr>
  </tbody>
</table>
</div>



## How constrained synthesis combines the sources

The constrained builder starts with taxonomy paths and attempts to refine each taxonomy polytomy using the induced synthesis topology. Existing multitip child clades must remain monophyletic in synthesis. A refinement is skipped if required descendants are missing or a taxonomy child is incompatible. Unresolved nodes can therefore remain unresolved even when synthesis contains a different fully resolved grouping.

The direct mode uses the returned synthetic topology. It still fetches taxonomy records, so it is not independent of taxonomy-service availability. Genuine named internal taxa retain their OTT identities and available NCBI cross-references. A named synthesis taxon absent from the already fetched lineage records requires an additional taxonomy lookup; lookup errors propagate rather than being silently reported as missing mappings. Synthetic `mrcaott...ott...` identifiers are not taxonomic identities, and newly inserted refinement nodes are not assigned invented IDs. Never interpret a synthetic MRCA identifier as the last OTT number in its string.

## Compare the resulting topologies

Remove unary nodes for a branching-event comparison. This changes indices and discards metadata attached to removed nodes; do it before retrieving age tables.

For these great apes, taxonomy leaves human, chimpanzee, and gorilla in a polytomy. Synthesis groups human and chimpanzee together. That relationship is compatible with the taxonomy, so **the constrained result also contains the human–chimpanzee clade**, while preserving the larger taxonomy groupings. Matching uses OTT identities rather than display labels; a custom `label_template` does not affect resolution.


```python
simple = {
    "Taxonomy": taxonomy.mod.remove_unary_nodes(),
    "Synthesis": synthesis.mod.remove_unary_nodes(),
    "Constrained": constrained.mod.remove_unary_nodes(),
}
def clades(tree):
    return sorted(
        ", ".join(sorted(node.get_leaf_names()))
        for node in tree[tree.ntips:] if not node.is_root()
    )
# These synthesis relationships are all compatible with the taxonomy.
assert clades(simple["Constrained"]) == clades(simple["Synthesis"])
pd.DataFrame([{"method": label, "non-root clades": clades(tree)}
              for label, tree in simple.items()])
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
      <th>method</th>
      <th>non-root clades</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>Taxonomy</td>
      <td>[Gorilla_gorilla_ott417965, Homo_sapiens_ott77...</td>
    </tr>
    <tr>
      <th>1</th>
      <td>Synthesis</td>
      <td>[Gorilla_gorilla_ott417965, Homo_sapiens_ott77...</td>
    </tr>
    <tr>
      <th>2</th>
      <td>Constrained</td>
      <td>[Gorilla_gorilla_ott417965, Homo_sapiens_ott77...</td>
    </tr>
  </tbody>
</table>
</div>




```python
import toyplot

```


```python
canvas = toyplot.Canvas(width=1000, height=310)
for index, (label, tree) in enumerate(simple.items()):
    tree = tree.mod.ladderize()  # arrange sister tips together for plotting
    axes = canvas.cartesian(grid=(1, 3, index), margin=(40, 30, 30, 20))
    axes.x.show = axes.y.show = False
    tree.draw(
        axes=axes, use_edge_lengths=False,
        fixed_order=[node.name for node in tree.treenode.traverse("preorder")
                     if node.is_leaf()],
        tip_labels=[name.split("_ott")[0].replace("_", " ")
                    for name in tree.get_tip_labels()],
        tip_labels_style={"font-size": "11px"},
        edge_colors="#287d8e", edge_widths=2.5,
    )
    axes.label.text = label
canvas

```




<div class="toyplot" id="td0b65dd7336f46e098633bd2fb5f28c9" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="1000.0px" height="310.0px" viewBox="0 0 1000.0 310.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t78d48d2fa39a41ec9b7e9821c581dc73"><g class="toyplot-coordinates-Cartesian" id="t29edfb6cd0104c85a4c367c982321817"><clipPath id="tb066292ef9e247ae8c8fed110193c26c"><rect x="10.0" y="30.0" width="303.3333333333333" height="260.0"></rect></clipPath><g clip-path="url(#tb066292ef9e247ae8c8fed110193c26c)"><g class="toytree-mark-Toytree" id="t32fa195c64b943b090fd52fc6c60ee5d"><g class="toytree-Edges" style="stroke:rgb(15.7%,49.0%,55.7%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 21.2 197.8 L 21.2 273.4 L 212.1 273.4" id="5,0" style="stroke-width:2.5"></path><path d="M 116.7 122.2 L 116.7 197.8 L 212.1 197.8" id="4,1" style="stroke-width:2.5"></path><path d="M 116.7 122.2 L 116.7 122.2 L 212.1 122.2" id="4,2" style="stroke-width:2.5"></path><path d="M 116.7 122.2 L 116.7 46.6 L 212.1 46.6" id="4,3" style="stroke-width:2.5"></path><path d="M 21.2 197.8 L 21.2 122.2 L 116.7 122.2" id="5,4" style="stroke-width:2.5"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:11px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(212.136,273.4)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">Pongo abelii</text></g><g class="toytree-TipLabel" transform="translate(212.136,197.8)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">Homo sapiens</text></g><g class="toytree-TipLabel" transform="translate(212.136,122.2)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">Pan troglodytes</text></g><g class="toytree-TipLabel" transform="translate(212.136,46.6)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">Gorilla gorilla</text></g></g></g></g><g transform="translate(161.66666666666666,32.0)"><text x="-35.007" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Taxonomy</text></g></g><g class="toyplot-coordinates-Cartesian" id="t9510a82f92374f7ab2a7982c15a106a6"><clipPath id="tc5e0072a7f4d46c388e9d555d709baa2"><rect x="343.3333333333333" y="30.0" width="303.3333333333333" height="260.0"></rect></clipPath><g clip-path="url(#tc5e0072a7f4d46c388e9d555d709baa2)"><g class="toytree-mark-Toytree" id="tf61a65b745fd43059210ab4d955576ee"><g class="toytree-Edges" style="stroke:rgb(15.7%,49.0%,55.7%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 354.6 207.3 L 354.6 273.4 L 545.5 273.4" id="6,0" style="stroke-width:2.5"></path><path d="M 418.2 141.1 L 418.2 197.8 L 545.5 197.8" id="5,1" style="stroke-width:2.5"></path><path d="M 481.8 84.4 L 481.8 122.2 L 545.5 122.2" id="4,2" style="stroke-width:2.5"></path><path d="M 481.8 84.4 L 481.8 46.6 L 545.5 46.6" id="4,3" style="stroke-width:2.5"></path><path d="M 418.2 141.1 L 418.2 84.4 L 481.8 84.4" id="5,4" style="stroke-width:2.5"></path><path d="M 354.6 207.3 L 354.6 141.1 L 418.2 141.1" id="6,5" style="stroke-width:2.5"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:11px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(545.469,273.4)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">Pongo abelii</text></g><g class="toytree-TipLabel" transform="translate(545.469,197.8)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">Gorilla gorilla</text></g><g class="toytree-TipLabel" transform="translate(545.469,122.2)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">Homo sapiens</text></g><g class="toytree-TipLabel" transform="translate(545.469,46.6)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">Pan troglodytes</text></g></g></g></g><g transform="translate(495.0,32.0)"><text x="-33.068000000000005" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Synthesis</text></g></g><g class="toyplot-coordinates-Cartesian" id="t791b9e21fe7643c3afe4095a1656ac47"><clipPath id="td932c119e8574a8eb3d918c250b75254"><rect x="676.6666666666666" y="30.0" width="303.33333333333337" height="260.0"></rect></clipPath><g clip-path="url(#td932c119e8574a8eb3d918c250b75254)"><g class="toytree-mark-Toytree" id="t7e7237309276431d87a96011df8d99ad"><g class="toytree-Edges" style="stroke:rgb(15.7%,49.0%,55.7%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 687.9 207.3 L 687.9 273.4 L 878.8 273.4" id="6,0" style="stroke-width:2.5"></path><path d="M 751.5 141.1 L 751.5 197.8 L 878.8 197.8" id="5,1" style="stroke-width:2.5"></path><path d="M 815.2 84.4 L 815.2 122.2 L 878.8 122.2" id="4,2" style="stroke-width:2.5"></path><path d="M 815.2 84.4 L 815.2 46.6 L 878.8 46.6" id="4,3" style="stroke-width:2.5"></path><path d="M 751.5 141.1 L 751.5 84.4 L 815.2 84.4" id="5,4" style="stroke-width:2.5"></path><path d="M 687.9 207.3 L 687.9 141.1 L 751.5 141.1" id="6,5" style="stroke-width:2.5"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:11px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(878.803,273.4)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">Pongo abelii</text></g><g class="toytree-TipLabel" transform="translate(878.803,197.8)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">Gorilla gorilla</text></g><g class="toytree-TipLabel" transform="translate(878.803,122.2)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">Homo sapiens</text></g><g class="toytree-TipLabel" transform="translate(878.803,46.6)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">Pan troglodytes</text></g></g></g></g><g transform="translate(828.3333333333333,32.0)"><text x="-40.838" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Constrained</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>



The comparison is a cladogram: `use_edge_lengths=False` deliberately hides placeholder distances. Matching results for these four taxa do not imply that the two sources agree for every clade. To examine evidence behind a disagreement, retrieve raw node records and study metadata through the [API page](otol-api.md).

## Ancestor queries and force_as_tips

Requesting both a genus and one of its species mixes taxonomic levels. Compare the explicit behaviors below.


```python
nested = otol.resolve_taxonomic_names(
    ["Pan", "Pan troglodytes"], on_unresolved="raise", on_ambiguous="raise",
)
forced = otol.fetch_tree_from_taxonomy(nested, force_as_tips=True)
natural = otol.fetch_tree_from_taxonomy(nested, force_as_tips=False)
pd.DataFrame([
    {"setting": flag, "tip labels": tree.get_tip_labels(),
     "internal queried taxa": [
         node.name for node in tree[tree.ntips:]
         if getattr(node, "ott_id", None) in set(nested["ott_id"])
     ]}
    for flag, tree in [(True, forced), (False, natural)]
])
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
      <th>setting</th>
      <th>tip labels</th>
      <th>internal queried taxa</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>True</td>
      <td>[Pan_troglodytes_ott417950, Pan_ott417957]</td>
      <td>[Pan_ott417957]</td>
    </tr>
    <tr>
      <th>1</th>
      <td>False</td>
      <td>[Pan_troglodytes_ott417950]</td>
      <td>[Pan_ott417957]</td>
    </tr>
  </tbody>
</table>
</div>



With `True`, an added terminal node represents the genus query; it is not another sampled species or a dated split. For species-level comparative analyses, prefer nonoverlapping terminal taxa. With `False`, the queried ancestor can be internal, so tip count can be smaller than query count. Unary-node removal can then discard that ancestor annotation.

In unconstrained synthesis, taxa supplied by the API's `broken` mapping are still inserted as terminal placeholders, even when `force_as_tips=False`. The flag is not a universal reconstruction of extinct ancestors or nonmonophyletic taxa.

## Missing and broken taxa

A name may resolve successfully in taxonomy but be absent, suppressed, or nonmonophyletic in synthesis. A **broken** taxon is not represented there as the requested intact taxonomic clade. The endpoint may return a `broken` mapping, or fail for an invalid/unknown node before returning Newick.

The unconstrained builder attaches reported broken queries beneath the indicated anchor; if the exact anchor is absent it falls back to the root. This is an approximate placement, not recovery of a missing phylogeny. The constrained builder instead retains the taxonomy scaffold and only accepts supported compatible refinements. Neither option guarantees repair of an API error.

Inspect the raw response, request options, and returned query IDs. Never treat silent sample loss as successful resolution.


```python
ids = [int(value) for value in resolved["ott_id"]]
raw = otol.fetch_json_induced_subtree(ids, label_format="name_and_id")
requested = set(ids)
returned = {
    int(node.ott_id) for node in synthesis[:synthesis.ntips]
    if pd.notna(getattr(node, "ott_id", pd.NA))
}
pd.Series({
    "broken mapping": raw.get("broken", {}),
    "unknown mapping": raw.get("unknown", {}),
    "missing queried tip IDs": sorted(requested - returned),
    "extra tip IDs": sorted(returned - requested),
})
```




    broken mapping             {}
    unknown mapping            {}
    missing queried tip IDs    []
    extra tip IDs              []
    dtype: object



If the endpoint raises, its error includes endpoint and response context. Check the resolved ID against `fetch_json_taxon_info` and `fetch_json_node_info`. Possible choices are to correct a misidentification, retain a taxonomy-only tree, explicitly exclude an unavailable taxon, or curate a placement justified by independent evidence. Document the choice. Changing `label_template` cannot repair missing biological information.

## Branch lengths, labels, and TimeTree preparation

Taxonomy edges are arbitrary unit lengths. Synthesis builder output extends terminal edges to align tips, including in constrained mode, so lengths can differ from one and can differ between builders. An ultrametric placeholder tree is **not dated**. Do not use these lengths directly as elapsed time or substitutions.

For TimeTree, keep genuine sampled branching nodes, verify tip NCBI IDs, then obtain an age table. Topology changes after retrieval invalidate its index mapping. A polytomy remains a polytomy; adding ages does not create a justified binary resolution. See the [TimeTree examples](otol-timetree.md) and the [raw synthesis API](https://github.com/OpenTreeOfLife/germinator/wiki/Synthetic-tree-API-v3).
