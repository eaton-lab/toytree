<div class="nb-md-page-hook" aria-hidden="true"></div>

# Retrieve and apply TimeTree ages

[Overview](otol.md) · [Names](otol-names.md) · [API reference](otol-api.md) · [Tree builders](otol-trees.md)

`get_timetree_node_ages` retrieves divergence estimates for the internal nodes of an existing topology. It returns a DataFrame, leaves the input tree unchanged, and does not fit a clock model. TimeTree estimates and confidence limits are in **Ma**, millions of years before present. This page first uses live data, then uses explicitly synthetic responses to illustrate cases that are difficult to reproduce from a changing service.

## Prepare a tree with NCBI identifiers

You can start with an OpenTree builder or your own topology. The OpenTree builders populate available NCBI cross-references for tips and genuine taxonomic internal nodes, but leave synthetic MRCA nodes unassigned. For your own topology, set verified NCBI taxonomy IDs on tips and internal clades. OTT IDs are not interchangeable with NCBI IDs. A node's own ID is used when that node is a **child** in a query; the method does not simply look up every focal node by its own ID. Adding an internal NCBI mapping can therefore change the representatives used to query its parent; review `query_ncbi_ids` and the returned ages after metadata changes.


```python
import pandas as pd
import toytree

```


```python
otol = toytree.otol
tree = toytree.tree("((human,chimp),gorilla);").set_node_data(
    "ncbi_id", {"human": 9606, "chimp": 9598, "gorilla": 9593},
)
tree.get_node_data()[["idx", "name", "ncbi_id"]]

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
      <th>ncbi_id</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>0</td>
      <td>human</td>
      <td>9606.0</td>
    </tr>
    <tr>
      <th>1</th>
      <td>1</td>
      <td>chimp</td>
      <td>9598.0</td>
    </tr>
    <tr>
      <th>2</th>
      <td>2</td>
      <td>gorilla</td>
      <td>9593.0</td>
    </tr>
    <tr>
      <th>3</th>
      <td>3</td>
      <td></td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>4</th>
      <td>4</td>
      <td></td>
      <td>NaN</td>
    </tr>
  </tbody>
</table>
</div>



When using OpenTree, call `tree.mod.remove_unary_nodes()` before querying if your target is sampled branching events. Unary nodes have no pair of child clades, so they are usually unresolved. Missing IDs within a child clade can be supplemented by descendant IDs; an entirely unrepresented clade cannot supply a comparison.

## Full signature

```python
get_timetree_node_ages(
    tree, endpoint="pairwise", data=None, max_pairs=3,
    age_source="adjusted", on_conflict="warn", impute_missing=False,
    on_error="warn",
)
```

| Parameter | Meaning |
| --- | --- |
| `tree` | Rooted topology carrying an `ncbi_id` feature; missing values allowed |
| `endpoint` | `"pairwise"` or `"mrca"` strategy described below |
| `data` | Optional Series of call-specific ID overrides indexed by current node index |
| `max_pairs` | Positive integer limiting attempted pairs per node; failed attempts count |
| `age_source` | Prefer `"adjusted"` or `"precomputed"`; fall back when the preferred estimate is missing/nonpositive |
| `on_conflict` | Preserve/warn, adjust, or raise on detected parent-child age inversions |
| `impute_missing` | Opt into equal-edge-count interpolation; default preserves missing values |
| `on_error` | Warn, raise, or ignore request failures; not a missing-age validation policy |

## Pairwise queries

For each immediate child clade, use its own NCBI ID when present; otherwise collect descendants breadth-first, up to `max_pairs`. Build distinct pairs across child clades, visit child-clade combinations round-robin, and attempt at most `max_pairs` queries per node. This is deterministic representative selection, not random resampling. Successful positive ages are combined by their median.


```python
pairwise = otol.get_timetree_node_ages(
    tree, endpoint="pairwise", max_pairs=3,
    on_conflict="raise", on_error="raise",
)
pairwise[["age", "precomputed_age", "adjusted_age", "status",
          "n_pairs_attempted", "n_pairs_success", "query_pairs_used"]]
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
      <th>age</th>
      <th>precomputed_age</th>
      <th>adjusted_age</th>
      <th>status</th>
      <th>n_pairs_attempted</th>
      <th>n_pairs_success</th>
      <th>query_pairs_used</th>
    </tr>
    <tr>
      <th>node_idx</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>3</th>
      <td>6.4</td>
      <td>6.4</td>
      <td>0.0</td>
      <td>ok</td>
      <td>1</td>
      <td>1</td>
      <td>((9598, 9606),)</td>
    </tr>
    <tr>
      <th>4</th>
      <td>8.6</td>
      <td>8.6</td>
      <td>0.0</td>
      <td>ok</td>
      <td>2</td>
      <td>2</td>
      <td>((9593, 9606), (9593, 9598))</td>
    </tr>
  </tbody>
</table>
</div>



Larger `max_pairs` can improve coverage and expose disagreement, but it increases requests and does not create independent replicates. The same studies may contribute to several pairs. A multifurcation with many child clades may have combinations that are never visited under a small query budget.

## MRCA queries

The MRCA strategy sends one query per eligible internal node with the first available representative from each child clade. It does not median-combine pairwise ages. `max_pairs` still limits candidate collection internally, but only the first representative per child is used. Inspect which NCBI IDs actually entered each request.


```python
mrca = otol.get_timetree_node_ages(
    tree, endpoint="mrca", on_conflict="warn", on_error="raise",
)
pd.DataFrame({
    "pairwise_Ma": pairwise["age"],
    "mrca_Ma": mrca["age"],
    "mrca_query": mrca["query_ncbi_ids"],
    "mrca_status": mrca["status"],
})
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
      <th>pairwise_Ma</th>
      <th>mrca_Ma</th>
      <th>mrca_query</th>
      <th>mrca_status</th>
    </tr>
    <tr>
      <th>node_idx</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>3</th>
      <td>6.4</td>
      <td>8.6</td>
      <td>(9606, 9598)</td>
      <td>ok</td>
    </tr>
    <tr>
      <th>4</th>
      <td>8.6</td>
      <td>8.6</td>
      <td>(9606, 9593)</td>
      <td>ok</td>
    </tr>
  </tbody>
</table>
</div>



Neither strategy proves that the selected TimeTree ancestor is the same biological clade as the focal node in your topology. Missing child groups can produce an estimate from only a subset of the intended descendants. Topological disagreement must be reviewed, especially when using taxonomy constraints.

## Output columns and provenance

| Fields | Interpretation |
| --- | --- |
| `age`, `age_raw` | Final age and pre-adjustment/pre-imputation aggregated age |
| `precomputed_age`, `adjusted_age` | Source fields; medians across successful pair queries |
| `age_source` | Actual selected source: `adjusted`, `precomputed`, `mixed` across pairs, or `missing` |
| `status`, `reason` | Retrieval outcome: `ok`, `unresolved`, or `error`, with explanation |
| `age_set_method` | Subsequent handling: calibrated, preserved conflict, CI clip, forced clip, interpolation, or unresolved |
| `query_ncbi_ids`, `n_query_ids` | First attempted pair in pairwise mode, or representative set in MRCA mode |
| `query_pairs_used`, `pairwise_ages` | Successful pairs and the chosen age for each, in corresponding order |
| `pairwise_age_sources` | Actual source used for each successful pair, in corresponding order |
| `n_pairs_attempted`, `n_pairs_success` | Attempt and success counts; zero for MRCA strategy |
| `ci_low`, `ci_high` | For pairwise results, minimum lower and maximum upper reported bounds; not a new confidence interval for the median |
| `all_total` | Sum of pairwise study counts where supplied; may count the same study repeatedly |
| `taxon_id`, `mrca_ttid` | Service identifiers when supplied by the MRCA response; can be missing |

Adjusted estimates are preferred by default, but a zero, missing, or nonfinite field falls back to the other finite positive estimate. The returned `age_source` records what was actually used, and `pairwise_age_sources` makes fallback auditable for each successful pair. `ok` means at least one pair succeeded, not that all attempted pairs succeeded.

## Raw TimeTree endpoints

`fetch_json_timetree_pairwise(taxon_a_id, taxon_b_id, endpoint="summaryjson")` takes two positive NCBI taxonomy IDs. `fetch_json_timetree_mrca(ncbi_ids, endpoint="json")` takes at least two distinct NCBI IDs (duplicates are removed). Both return raw dictionaries. Endpoint suffixes must request JSON; arbitrary HTML endpoints are not parsed.


```python
raw_pair = otol.fetch_json_timetree_pairwise(9606, 9598)
raw_mrca = otol.fetch_json_timetree_mrca([9606, 9598, 9593])
pd.DataFrame([
    {"query": "human–chimp pair", "fields": ", ".join(sorted(raw_pair))},
    {"query": "three-species MRCA", "fields": ", ".join(sorted(raw_mrca))},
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
      <th>query</th>
      <th>fields</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>human–chimp pair</td>
      <td>adjusted_age, all_total, precomputed_age, prec...</td>
    </tr>
    <tr>
      <th>1</th>
      <td>three-species MRCA</td>
      <td>adjusted_age, found_ids, missing_ids, mrca_id,...</td>
    </tr>
  </tbody>
</table>
</div>



API responses may provide ages at the top level or within `studies`; the current parser accepts both and recognizes `sum_median_time` as a precomputed median. Keep the raw records if exact field-level provenance is needed.

## Override or supply NCBI identifiers

If a tree has no NCBI feature, first add it. An override Series must have unique, current integer node indices, not tip names. Overrides apply only to this call. Missing Series values are ignored and do not clear an existing ID.


```python
overrides = pd.Series({
    tree.get_nodes("human")[0].idx: 9606,
    tree.get_nodes("chimp")[0].idx: 9598,
}, dtype="Int64")
with_override = otol.get_timetree_node_ages(
    tree, data=overrides, on_conflict="raise", on_error="raise",
)
with_override[["age", "query_pairs_used"]]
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
      <th>age</th>
      <th>query_pairs_used</th>
    </tr>
    <tr>
      <th>node_idx</th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>3</th>
      <td>6.4</td>
      <td>((9598, 9606),)</td>
    </tr>
    <tr>
      <th>4</th>
      <td>8.6</td>
      <td>((9593, 9606), (9593, 9598))</td>
    </tr>
  </tbody>
</table>
</div>



Do not use `data` to assign a convenient clade ID just to obtain an age; it must represent the selected taxon. A child node with its own ID prevents descendant sampling for that child. To clear a suspect feature, explicitly edit a copy of the tree before the call.

## Missing ages and request errors

A successful response can lack a usable age, so `on_error="raise"` does not ensure a complete age table. With pairwise queries, partial success can yield an `ok` row. `on_error="warn"` prints a final count of non-ok rows; it does not necessarily report every failed attempt when other pairs succeeded.

The following example uses **synthetic API responses**, not TimeTree data. Mocking just the endpoint response lets us demonstrate the real aggregation and imputation code without relying on a live missing-data case.


```python
from unittest.mock import patch

```


```python
demo_tree = toytree.tree("(((A,B)X,C)Y,D)R;").set_node_data(
    "ncbi_id", {"A": 1, "B": 2, "C": 3, "D": 4, "X": 11, "Y": 12},
)
demo_payloads = {
    (1, 2): {"precomputed_age": 4.0},
    (3, 11): {},  # no date for Y
    (4, 12): {"precomputed_age": 10.0},
}
def demo_response(a, b, endpoint="summaryjson"):
    return demo_payloads[tuple(sorted((a, b)))]

endpoint_path = "toytree.otol.src.timetree._TimeTreeClient.fetch_json_timetree_pairwise"
with patch(endpoint_path, side_effect=demo_response):
    missing = otol.get_timetree_node_ages(demo_tree, on_error="ignore")
    interpolated = otol.get_timetree_node_ages(
        demo_tree, impute_missing=True, on_conflict="adjust", on_error="ignore",
    )

pd.DataFrame({
    "node": [demo_tree[int(idx)].name for idx in missing.index],
    "retrieved_age": missing["age"], "interpolated_age": interpolated["age"],
    "retrieval_status": interpolated["status"],
    "method": interpolated["age_set_method"],
})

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
      <th>node</th>
      <th>retrieved_age</th>
      <th>interpolated_age</th>
      <th>retrieval_status</th>
      <th>method</th>
    </tr>
    <tr>
      <th>node_idx</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>4</th>
      <td>X</td>
      <td>4.0</td>
      <td>4.0</td>
      <td>ok</td>
      <td>calibrated</td>
    </tr>
    <tr>
      <th>5</th>
      <td>Y</td>
      <td>NaN</td>
      <td>7.0</td>
      <td>unresolved</td>
      <td>imputed_edge_count</td>
    </tr>
    <tr>
      <th>6</th>
      <td>R</td>
      <td>10.0</td>
      <td>10.0</td>
      <td>ok</td>
      <td>calibrated</td>
    </tr>
  </tbody>
</table>
</div>



Imputation assigns equal time increments along paths between known ages and takes the median of path-specific proposals. Extant tips are zero-age anchors. It depends on topology/edge count, not original substitution lengths, and it does not infer new TimeTree evidence. `age_raw` remains missing for an imputed node; its retrieval `status` also remains unresolved. A missing root is never extrapolated.

## Conflicting ages

Independently retrieved estimates can make a child older than its parent. The next **synthetic** example puts X at 20 Ma and its parent at 10 Ma.


```python
conflict_tree = toytree.tree("((A,B)X,C)R;").set_node_data(
    "ncbi_id", {"A": 1, "B": 2, "C": 3, "X": 11},
)
conflict_payloads = {
    (1, 2): {"precomputed_age": 20.0, "precomputed_ci_low": 5.0,
             "precomputed_ci_high": 9.5},
    (3, 11): {"precomputed_age": 10.0},
}
with patch(endpoint_path, side_effect=lambda a, b, endpoint="summaryjson":
           conflict_payloads[tuple(sorted((a, b)))]):
    preserved = otol.get_timetree_node_ages(conflict_tree, on_conflict="warn")
    clipped = otol.get_timetree_node_ages(conflict_tree, on_conflict="adjust")
    try:
        otol.get_timetree_node_ages(conflict_tree, on_conflict="raise")
    except toytree.utils.ToytreeError as error:
        print(type(error).__name__ + ": " + str(error))

pd.DataFrame({
    "age_raw": preserved["age_raw"], "preserved_age": preserved["age"],
    "adjusted_age": clipped["age"], "method": clipped["age_set_method"],
})
```

    ToytreeError: TimeTree ages contain 1 parent-child conflicts.


    WARNING: preserving 1 conflicting TimeTree parent-child age estimates.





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
      <th>age_raw</th>
      <th>preserved_age</th>
      <th>adjusted_age</th>
      <th>method</th>
    </tr>
    <tr>
      <th>node_idx</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>3</th>
      <td>20.0</td>
      <td>20.0</td>
      <td>9.5</td>
      <td>calibrated_ci_clipped</td>
    </tr>
    <tr>
      <th>4</th>
      <td>10.0</td>
      <td>10.0</td>
      <td>10.0</td>
      <td>calibrated</td>
    </tr>
  </tbody>
</table>
</div>



`"warn"` preserves values; `"raise"` rejects detected adjacent conflicts; `"adjust"` clips younger nodes below the parent, using reported bounds when feasible. Without feasible bounds it performs a forced clip. This is an explicit deterministic edit, not a fitted dating model. Keep `age_raw` and `age_set_method` to distinguish source evidence from modified values.

The current conflict check compares adjacent finite ages. Missing intermediate nodes can hide inversions between nonadjacent ancestors. Imputation can also expose new inconsistencies; inspect the complete result before applying it. Equal parent-child ages are permitted and create zero-length edges. None of these options supplies justified resolution for a polytomy.

## Apply ages and validate the result

```python
apply_timetree_node_ages(tree, ages, *, inplace=False)
```

Apply the final `age` column from a reviewed table for the **same indexed topology and tip identities**. Rows may be reordered, but changing the tree's node-index mapping is not supported. The method makes no network requests and returns a copy by default; `inplace=True` modifies and returns the original only after validation succeeds. It preserves topology, node indices, labels, and other metadata; the table remains unchanged.

Every internal node, including the root, needs a finite nonnegative real age in Ma. The root must be positive and every parent at least as old as its children. Duplicate, missing, extra, noninteger, or Boolean indices are rejected, as are Boolean/string ages. Equal ages produce zero-length branches without an artificial minimum. Valid imputed or adjusted ages are accepted even if the original retrieval `status` was unsuccessful. No automatic imputation, adjustment, rerooting, or unit conversion is performed.

All tips are treated as extant at zero, regardless of their original heights. Fossil or heterochronous samples are not supported by this method. Each branch becomes parent age minus child age, and the root's non-biological parent-edge length is set to zero. Unary nodes and polytomies are retained when their ages are complete. Use the intended biological root; the method does not choose one.

Newly retrieved tables store versioned identity metadata in `ages.attrs["toytree_timetree"]`, including a signature of indexed parent relationships and tip identities. Copies and branch-length-only changes remain compatible; a mismatching signature is rejected. This check is not a scientific verification of the topology or the published estimates. Keep the original tree and provenance table alongside the dated tree.


```python
dated = otol.apply_timetree_node_ages(tree, pairwise)
dated.get_node_data()[["idx", "name", "height", "dist"]]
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
      <th>height</th>
      <th>dist</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>0</td>
      <td>human</td>
      <td>0.0</td>
      <td>6.4</td>
    </tr>
    <tr>
      <th>1</th>
      <td>1</td>
      <td>chimp</td>
      <td>0.0</td>
      <td>6.4</td>
    </tr>
    <tr>
      <th>2</th>
      <td>2</td>
      <td>gorilla</td>
      <td>0.0</td>
      <td>8.6</td>
    </tr>
    <tr>
      <th>3</th>
      <td>3</td>
      <td></td>
      <td>6.4</td>
      <td>2.2</td>
    </tr>
    <tr>
      <th>4</th>
      <td>4</td>
      <td></td>
      <td>8.6</td>
      <td>0.0</td>
    </tr>
  </tbody>
</table>
</div>



### Catch invalid tables before modifying the tree

These deliberately edited copies demonstrate validation failures without new service requests. Resolve missing estimates explicitly, review conflicting dates, and retrieve a new table after changing topology or tip identity.


```python
bad_missing = pairwise.copy()
bad_missing.loc[tree.treenode.idx, "age"] = float("nan")
bad_conflict = pairwise.copy()
child_idx = next(n.idx for n in tree[tree.ntips:] if not n.is_root())
bad_conflict.loc[child_idx, "age"] = pairwise.loc[tree.treenode.idx, "age"] + 1
changed_tree = tree.copy()
changed_tree[0].name = "different_taxon"

failures = []
for case, target, table in [
    ("missing root age", tree, bad_missing),
    ("child older than parent", tree, bad_conflict),
    ("changed tip identity", changed_tree, pairwise),
]:
    try:
        otol.apply_timetree_node_ages(target, table)
    except toytree.utils.ToytreeError as exc:
        failures.append({"case": case, "error": str(exc)})
pd.DataFrame(failures)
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
      <th>case</th>
      <th>error</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>missing root age</td>
      <td>Invalid or missing ages at nodes [4]. Resolve ...</td>
    </tr>
    <tr>
      <th>1</th>
      <td>child older than parent</td>
      <td>Parent ages are younger than child ages at edg...</td>
    </tr>
    <tr>
      <th>2</th>
      <td>changed tip identity</td>
      <td>Age table does not match this tree's indexed t...</td>
    </tr>
  </tbody>
</table>
</div>



### Older tables and CSV exports

CSV preserves age values and indices but not DataFrame attributes. Tables without tree-identity metadata remain usable, with a warning that correspondence cannot be verified. You must retain and use the original indexed tree. Do not remove metadata to bypass a detected mismatch. The example below round-trips a table in memory; it makes no network request and changes no files.


```python
from io import StringIO
import warnings

```


```python
restored = pd.read_csv(StringIO(pairwise.to_csv()), index_col=0)
with warnings.catch_warnings(record=True) as captured:
    warnings.simplefilter("always", UserWarning)
    restored_tree = otol.apply_timetree_node_ages(tree, restored)
print(str(captured[0].message))
restored_tree.get_node_data()[["idx", "name", "height", "dist"]]

```

    Age table lacks tree-identity metadata; original topology correspondence cannot be verified. Confirm that these indices refer to the original tree.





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
      <th>height</th>
      <th>dist</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>0</td>
      <td>human</td>
      <td>0.0</td>
      <td>6.4</td>
    </tr>
    <tr>
      <th>1</th>
      <td>1</td>
      <td>chimp</td>
      <td>0.0</td>
      <td>6.4</td>
    </tr>
    <tr>
      <th>2</th>
      <td>2</td>
      <td>gorilla</td>
      <td>0.0</td>
      <td>8.6</td>
    </tr>
    <tr>
      <th>3</th>
      <td>3</td>
      <td></td>
      <td>6.4</td>
      <td>2.2</td>
    </tr>
    <tr>
      <th>4</th>
      <td>4</td>
      <td></td>
      <td>8.6</td>
      <td>0.0</td>
    </tr>
  </tbody>
</table>
</div>




```python
import toyplot

```


```python
canvas = toyplot.Canvas(width=680, height=350)
axes = canvas.cartesian(margin=(40, 110, 95, 45))
_, axes, mark = dated.draw(
    axes=axes,
    edge_colors="#287d8e", edge_widths=3,
    tip_labels_style={"font-size": "16px"},
    node_sizes=7, node_colors="#e9b44c",
)
dated.annotate.add_axes_scale_bar_to_tree(
    axes, label="Divergence time (Ma)", padding=30,
)
canvas

```




<div class="toyplot" id="tbadedd8061c24553ae2fe20bc59a513e" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="680.0px" height="350.0px" viewBox="0 0 680.0 350.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="te7e51fe133e84e0ebec3684ef271ccae"><g class="toyplot-coordinates-Cartesian" id="tfb77b7ea08094ebf93e22cf2660996e6"><clipPath id="ted447e6a170948c2972b253e1ca72b66"><rect x="45.0" y="70.00055603099639" width="525.0" height="215.0"></rect></clipPath><g clip-path="url(#ted447e6a170948c2972b253e1ca72b66)"></g><g class="toyplot-coordinates-Axis" id="td2a8ac57a66346e3aec59d033ae28506" transform="translate(45.0,285.0005560309964)"><line x1="64.56602044488244" y1="0" x2="461.1858603205888" y2="0" style=""></line><g><line x1="92.23717206411776" y1="0" x2="92.23717206411776" y2="-5.0" style=""></line><line x1="184.47434412823551" y1="0" x2="184.47434412823551" y2="-5.0" style=""></line><line x1="276.71151619235326" y1="0" x2="276.71151619235326" y2="-5.0" style=""></line><line x1="368.94868825647103" y1="0" x2="368.94868825647103" y2="-5.0" style=""></line><line x1="461.1858603205888" y1="0" x2="461.1858603205888" y2="-5.0" style=""></line></g><g><g transform="translate(92.23717206411776,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">8</text></g><g transform="translate(184.47434412823551,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">6</text></g><g transform="translate(276.71151619235326,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(368.94868825647103,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(461.1858603205888,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g><g transform="translate(262.8759403827357,22)"><text x="-60.34799999999999" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Divergence time (Ma)</text></g></g></g><g class="toyplot-coordinates-Cartesian" id="t75b05f5e67b0469e9504fb0abfce3d7d"><clipPath id="t27562b6ab68b436887d310c9d9274abe"><rect x="35.0" y="30.0" width="545.0" height="235.0"></rect></clipPath><g clip-path="url(#t27562b6ab68b436887d310c9d9274abe)"><g class="toytree-mark-Toytree" id="ta022920b6e1f40d5980c6f9ef4b3b6d7"><g class="toytree-Edges" style="stroke:rgb(15.7%,49.0%,55.7%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 211.0 196.5 L 211.0 245.4 L 506.2 245.4" id="3,0" style="stroke-width:3"></path><path d="M 211.0 196.5 L 211.0 147.5 L 506.2 147.5" id="3,1" style="stroke-width:3"></path><path d="M 109.6 123.0 L 109.6 49.6 L 506.2 49.6" id="4,2" style="stroke-width:3"></path><path d="M 109.6 123.0 L 109.6 196.5 L 211.0 196.5" id="4,3" style="stroke-width:3"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(91.4%,70.6%,29.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-3" transform="translate(211.027,196.45)"><circle r="3.5"></circle></g><g id="Node-4" transform="translate(109.566,123.025)"><circle r="3.5"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:16px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(506.186,245.401)"><text x="15.0" y="4.087999999999999" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:16.0px;font-weight:300;vertical-align:baseline;white-space:pre">human</text></g><g class="toytree-TipLabel" transform="translate(506.186,147.5)"><text x="15.0" y="4.087999999999999" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:16.0px;font-weight:300;vertical-align:baseline;white-space:pre">chimp</text></g><g class="toytree-TipLabel" transform="translate(506.186,49.5994)"><text x="15.0" y="4.087999999999999" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:16.0px;font-weight:300;vertical-align:baseline;white-space:pre">gorilla</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "te7e51fe133e84e0ebec3684ef271ccae";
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
        })(modules["toyplot.coordinates.Axis"],"td2a8ac57a66346e3aec59d033ae28506",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.3836967949332053, "min": -10.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 525.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



The branch from a parent at 10 Ma to a child at 4 Ma has length 6 million years. Converting to years means multiplying **all** node ages and edge lengths by one million; relabeling the axis alone does not convert tree data. Downstream rates then have trait units per million years, or per year after conversion.

For uncertain chronologies, retain multiple scientifically justified alternatives instead of treating an imputed/clipped tree as uniquely established. The returned CI envelope is not a joint uncertainty distribution over trees.

## TimeTree client configuration

**Configuration is optional.** TimeTree requests automatically create their own client with a 20-second request timeout, up to four retries, and the cache defaults below. The examples above need no setup call. Use `otol.configure_timetree_client(...)` only when you want different settings; it does not change the OpenTree client.

```python
configure_timetree_client(
    base_url="https://timetree.org/api/", timeout=20.0, max_retries=4,
    backoff_factor=0.5, cache=True, cache_dir=None,
    cache_ttl=604800, session=None,
)
```

Timeout and retry settings apply per HTTP request. Disk cache lifetime defaults to seven days under the system temporary directory's `toytree_timetree_cache`; `cache=False` disables it, `cache_ttl=0` expires entries immediately, and `None` retains them indefinitely. A supplied session stays caller-owned and needs its own retry configuration. `reset_timetree_client()` closes internally owned sessions and restores lazy defaults without deleting the disk cache.


```python
otol.configure_timetree_client(timeout=30, max_retries=2, cache_ttl=86400)
otol.reset_timetree_client()
print("TimeTree client reset; existing disk caches are retained.")
```

    TimeTree client reset; existing disk caches are retained.


Record retrieval dates and retain raw responses locally when auditing studies, fallback choices, or service changes. Cite the [TimeTree resource](https://pmc.ncbi.nlm.nih.gov/articles/PMC9400175/) and the underlying studies appropriate to the analysis, and consult the [TimeTree site](https://timetree.org/) for current data-use terms.
