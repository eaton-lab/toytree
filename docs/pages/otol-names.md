<div class="nb-md-page-hook" aria-hidden="true"></div>

# Check and resolve taxonomic names

[Overview](otol.md) · [API reference](otol-api.md) · [Tree builders](otol-trees.md) · [TimeTree](otol-timetree.md)

Name resolution connects your labels to the OpenTree taxonomy. A string that looks like a species name is not yet a verified identifier. The two main tools are `resolve_taxonomic_names`, which returns a reviewable DataFrame, and `fetch_json_match_names`, which preserves raw candidate details.

## Keep sample keys separate from taxon names


```python
import pandas as pd
import toytree

```


```python
otol = toytree.otol

queries = {"human": "Homo sapiens", "chimp": "Pan troglodytes", "gorilla": "Gorilla gorilla"}
reviewed = otol.resolve_taxonomic_names(
    queries, on_ambiguous="raise", on_unresolved="raise", on_duplicate="raise",
)
reviewed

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
      <th>key</th>
      <th>query</th>
      <th>status</th>
      <th>matched_name</th>
      <th>rank</th>
      <th>taxon_name</th>
      <th>ott_id</th>
      <th>ncbi_id</th>
      <th>is_synonym</th>
      <th>reason</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>human</td>
      <td>Homo sapiens</td>
      <td>matched</td>
      <td>Homo sapiens</td>
      <td>species</td>
      <td>Homo sapiens</td>
      <td>770315</td>
      <td>9606</td>
      <td>False</td>
      <td>ok</td>
    </tr>
    <tr>
      <th>1</th>
      <td>chimp</td>
      <td>Pan troglodytes</td>
      <td>matched</td>
      <td>Pan troglodytes</td>
      <td>species</td>
      <td>Pan troglodytes</td>
      <td>417950</td>
      <td>9598</td>
      <td>False</td>
      <td>ok</td>
    </tr>
    <tr>
      <th>2</th>
      <td>gorilla</td>
      <td>Gorilla gorilla</td>
      <td>matched</td>
      <td>Gorilla gorilla</td>
      <td>species</td>
      <td>Gorilla gorilla</td>
      <td>417965</td>
      <td>9593</td>
      <td>False</td>
      <td>ok</td>
    </tr>
  </tbody>
</table>
</div>



Mapping keys survive in `key`; values are queried. A sequence is also accepted but has missing `key` values. Rows preserve input order. The returned columns mean:

| Column | Meaning |
| --- | --- |
| `key`, `query` | Your stable identifier and submitted name |
| `status` | `matched`, `ambiguous`, or `unmatched` |
| `matched_name` | The matched name, which may be a synonym |
| `taxon_name`, `rank` | Accepted taxon name and taxonomic rank |
| `ott_id` | OpenTree taxonomy identifier |
| `ncbi_id` | NCBI cross-reference, if present; separate from OTT |
| `is_synonym`, `reason` | Synonym flag and resolution explanation |

A matched OTT taxon does not guarantee synthesis membership or TimeTree coverage. The nullable ID columns allow missing cross-references without inventing an ID.

## Parameters and review policies

```python
resolve_taxonomic_names(
    query, approximate=False, context=None, include_synonyms=True,
    on_unresolved="ignore", on_ambiguous="first", on_duplicate="warn",
    return_unresolved=False,
)
```

| Parameter | Effect |
| --- | --- |
| `approximate` | Permit fuzzy matching; default exact matching is easier to audit |
| `context` | Restrict candidates to a TNRS context such as `"Animals"` |
| `include_synonyms` | Include synonym matches, or filter them before assigning status |
| `on_ambiguous` | `"ignore"` retains ambiguity without choosing; `"first"` chooses the first candidate; `"raise"` rejects it |
| `on_unresolved` | `"ignore"`, `"warn"`, or `"raise"` for unmatched and retained ambiguous rows |
| `on_duplicate` | Keep silently, warn, or raise when multiple rows resolve to one OTT ID; **never deduplicates** |
| `return_unresolved` | Return only nonmatched rows after applying the other policies |

The default `on_ambiguous="first"` is convenient but does not validate a biological identification. For a review pass use `on_ambiguous="ignore"` and `on_unresolved="ignore"`. For an accepted final list use both `"raise"`. Warning policies print messages to stderr.

## Unmatched names and misspellings

Keep problematic rows so that failed requests do not silently change sample membership.


```python
candidate_queries = {
    "valid": "Homo sapiens",
    "typo": "Hommo sapiens",
    "placeholder": "not_a_real_species_12345",
}
audit = otol.resolve_taxonomic_names(
    candidate_queries, on_ambiguous="ignore", on_unresolved="ignore",
)
audit[["key", "query", "status", "taxon_name", "reason"]]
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
      <th>key</th>
      <th>query</th>
      <th>status</th>
      <th>taxon_name</th>
      <th>reason</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>valid</td>
      <td>Homo sapiens</td>
      <td>matched</td>
      <td>Homo sapiens</td>
      <td>ok</td>
    </tr>
    <tr>
      <th>1</th>
      <td>typo</td>
      <td>Hommo sapiens</td>
      <td>unmatched</td>
      <td>&lt;NA&gt;</td>
      <td>no_match</td>
    </tr>
    <tr>
      <th>2</th>
      <td>placeholder</td>
      <td>not_a_real_species_12345</td>
      <td>unmatched</td>
      <td>&lt;NA&gt;</td>
      <td>no_match</td>
    </tr>
  </tbody>
</table>
</div>



Try approximate matching separately, then inspect the actual candidates. Do not automatically replace every unresolved name by a fuzzy hit. Placeholders, accession numbers, cultivar names, or infraspecific labels may need a curated mapping to a recognized taxon.


```python
raw = otol.fetch_json_match_names("Hommo sapiens", approximate=True, context="Animals")
candidates = [
    {"submitted": result.get("name", result.get("id")),
     "candidate": hit.get("taxon", {}).get("name"),
     "ott_id": hit.get("taxon", {}).get("ott_id"),
     "score": hit.get("score"),
     "approximate": hit.get("is_approximate_match"),
     "synonym": hit.get("is_synonym")}
    for result in raw for hit in result.get("matches", [])
]
pd.DataFrame(candidates)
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
      <th>submitted</th>
      <th>candidate</th>
      <th>ott_id</th>
      <th>score</th>
      <th>approximate</th>
      <th>synonym</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>Hommo sapiens</td>
      <td>Homo sapiens</td>
      <td>770315</td>
      <td>0.916667</td>
      <td>True</td>
      <td>False</td>
    </tr>
  </tbody>
</table>
</div>



Once a candidate has been reviewed, correct the input mapping and rerun exact resolution. Preserve the original name-to-correction mapping with your analysis.

## Ambiguous names and taxonomic context

A genus name can occur in different groups. For example, inspect `Aotus` without a context, then restrict it to animals. The exact candidate list depends on the current taxonomy; this example deliberately prints it rather than assuming a fixed number of hits.


```python
ambiguous = otol.resolve_taxonomic_names(
    ["Aotus"], on_ambiguous="ignore", on_unresolved="ignore",
)
animal = otol.resolve_taxonomic_names(
    ["Aotus"], context="Animals",
    on_ambiguous="ignore", on_unresolved="ignore",
)
pd.concat({"unrestricted": ambiguous, "Animals": animal})[
    ["query", "status", "taxon_name", "rank", "ott_id", "reason"]
]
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
      <th>query</th>
      <th>status</th>
      <th>taxon_name</th>
      <th>rank</th>
      <th>ott_id</th>
      <th>reason</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>unrestricted</th>
      <th>0</th>
      <td>Aotus</td>
      <td>ambiguous</td>
      <td>&lt;NA&gt;</td>
      <td>&lt;NA&gt;</td>
      <td>&lt;NA&gt;</td>
      <td>2_matches</td>
    </tr>
    <tr>
      <th>Animals</th>
      <th>0</th>
      <td>Aotus</td>
      <td>ambiguous</td>
      <td>&lt;NA&gt;</td>
      <td>&lt;NA&gt;</td>
      <td>&lt;NA&gt;</td>
      <td>2_matches</td>
    </tr>
  </tbody>
</table>
</div>



Use `fetch_json_match_names("Aotus")` to inspect all candidate taxon records and their source identifiers. A context narrows a search; it is not evidence that the intended name has been chosen. Raw tree endpoints resolve ambiguous names strictly, so passing a reviewed OTT ID is often preferable.

## Synonyms and accepted names


```python
synonyms = otol.resolve_taxonomic_names(
    ["Felis leo", "Panthera leo"], include_synonyms=True,
    on_ambiguous="ignore", on_unresolved="ignore", on_duplicate="ignore",
)
synonyms[["query", "matched_name", "taxon_name", "is_synonym", "ott_id", "status"]]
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
      <th>matched_name</th>
      <th>taxon_name</th>
      <th>is_synonym</th>
      <th>ott_id</th>
      <th>status</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>Felis leo</td>
      <td>Felis leo</td>
      <td>Panthera leo</td>
      <td>True</td>
      <td>563151</td>
      <td>matched</td>
    </tr>
    <tr>
      <th>1</th>
      <td>Panthera leo</td>
      <td>Panthera leo</td>
      <td>Panthera leo</td>
      <td>False</td>
      <td>563151</td>
      <td>matched</td>
    </tr>
  </tbody>
</table>
</div>



`matched_name` can retain the synonym while `taxon_name` identifies the accepted taxon. If accepted-name labels are desired in a tree, explicitly substitute them in a copy of the reviewed table:


```python
accepted_labels = reviewed.copy()
accepted_labels["matched_name"] = accepted_labels["taxon_name"]
accepted_tree = otol.fetch_tree_from_taxonomy(
    accepted_labels, label_template="{key}_ott{ott_id}",
).mod.remove_unary_nodes()
accepted_tree.get_tip_labels()
```




    ['human_ott770315', 'chimp_ott417950', 'gorilla_ott417965']



Setting `include_synonyms=False` excludes synonym hits; this can turn a previously matched input into an unmatched row. It does not silently rewrite a synonym into the accepted spelling.

## Multiple samples resolving to one species

Two specimens of the same species have different sample keys but the same OTT ID. Synonyms can produce the same collision. The tree builders reject duplicate OTT IDs, even when formatted labels differ.


```python
samples = otol.resolve_taxonomic_names(
    {"specimen_01": "Homo sapiens", "specimen_02": "Homo sapiens",
     "specimen_03": "Pan troglodytes"},
    on_unresolved="raise", on_ambiguous="raise", on_duplicate="ignore",
)
duplicates = samples.loc[samples["ott_id"].duplicated(keep=False)]
duplicates[["key", "query", "ott_id"]]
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
      <th>key</th>
      <th>query</th>
      <th>ott_id</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>specimen_01</td>
      <td>Homo sapiens</td>
      <td>770315</td>
    </tr>
    <tr>
      <th>1</th>
      <td>specimen_02</td>
      <td>Homo sapiens</td>
      <td>770315</td>
    </tr>
  </tbody>
</table>
</div>



For a **species-level** tree, keep a sample-to-species crosswalk, then deliberately choose one row per species. This discards specimen multiplicity in the tree. Neither builder infers within-species genealogies or replicates a species as several independent taxa.


```python
sample_to_species = samples[["key", "ott_id"]].copy()
species = samples.drop_duplicates("ott_id").copy()
species_tree = otol.fetch_tree_from_taxonomy(species).mod.remove_unary_nodes()
pd.DataFrame({"retained_species": species_tree.get_tip_labels()})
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
      <th>retained_species</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>Homo_sapiens_ott770315</td>
    </tr>
    <tr>
      <th>1</th>
      <td>Pan_troglodytes_ott417950</td>
    </tr>
  </tbody>
</table>
</div>



## Missing NCBI IDs and incomplete coverage

Audit cross-references before TimeTree queries. A missing NCBI ID is distinct from an unresolved OTT match. Use a verified NCBI taxonomy ID to fill a missing value; an OTT integer must never be copied into `ncbi_id`.


```python
reviewed.assign(has_ncbi=reviewed["ncbi_id"].notna())[
    ["key", "ott_id", "ncbi_id", "has_ncbi"]
]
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
      <th>key</th>
      <th>ott_id</th>
      <th>ncbi_id</th>
      <th>has_ncbi</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>human</td>
      <td>770315</td>
      <td>9606</td>
      <td>True</td>
    </tr>
    <tr>
      <th>1</th>
      <td>chimp</td>
      <td>417950</td>
      <td>9598</td>
      <td>True</td>
    </tr>
    <tr>
      <th>2</th>
      <td>gorilla</td>
      <td>417965</td>
      <td>9593</td>
      <td>True</td>
    </tr>
  </tbody>
</table>
</div>



A curated correction can be made in the resolution table before building, or supplied later using the `data` Series described on the [TimeTree page](otol-timetree.md#override-or-supply-ncbi-identifiers). Missing IDs for an entire child clade can leave a branching event without a query. Even valid NCBI IDs may have no date in TimeTree.

## Final checks before tree construction

Do not pass retained ambiguous/unmatched rows to either builder. Filtering is a deliberate decision to exclude taxa, and should be recorded.


```python
excluded = audit.loc[audit["status"] != "matched"].copy()
matched = audit.loc[audit["status"] == "matched"].copy()
pd.DataFrame({
    "check": ["all accepted rows matched", "OTT IDs present", "OTT IDs unique"],
    "passed": [
        reviewed["status"].eq("matched").all(),
        reviewed["ott_id"].notna().all(),
        reviewed["ott_id"].is_unique,
    ],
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
      <th>check</th>
      <th>passed</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>all accepted rows matched</td>
      <td>True</td>
    </tr>
    <tr>
      <th>1</th>
      <td>OTT IDs present</td>
      <td>True</td>
    </tr>
    <tr>
      <th>2</th>
      <td>OTT IDs unique</td>
      <td>True</td>
    </tr>
  </tbody>
</table>
</div>



The raw resolver follows the [OpenTree TNRS API](https://github.com/OpenTreeOfLife/germinator/wiki/TNRS-API-v3). For tree-specific failures after successful resolution, continue to [missing and broken taxa](otol-trees.md#missing-and-broken-taxa).
