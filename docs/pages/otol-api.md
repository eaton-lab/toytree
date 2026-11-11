<div class="nb-md-page-hook" aria-hidden="true"></div>

# OpenTree API reference

[Overview](otol.md) · [Name resolution](otol-names.md) · [Tree builders](otol-trees.md) · [TimeTree](otol-timetree.md)

Use `help(toytree.otol.function_name)` for the complete Python signature and docstring. This page demonstrates the OpenTree-facing public functions; TimeTree's six public functions are covered on the [TimeTree page](otol-timetree.md).

The `fetch_json_` prefix means a decoded Python dictionary or list, not a JSON string. Some wrappers return a list extracted from a response envelope. Remote fields may change and may be absent, so inspect records before relying on optional keys.

## Query and identifier conventions

| Input | Meaning | Example |
| --- | --- | --- |
| Taxon-name string | Resolve a scientific name using TNRS | `"Homo sapiens"` |
| Integer | OTT ID in OpenTree calls | `770315` |
| OTT-prefixed string | OpenTree taxonomy-backed node identifier | `"ott770315"` |
| Synthetic node string | Synthesis node, possibly without one taxonomic identity | An `"mrcaott...ott..."` value returned by the service |
| Source-ID dictionary | Supported by `fetch_json_taxon_info` | `{"ncbi": 9606}` |

The integer `9606` is an NCBI identifier only when explicitly supplied as such; passing it as an OpenTree integer requests OTT 9606. Name queries to raw topology endpoints must resolve unambiguously. Prefer reviewed IDs from [name resolution](otol-names.md).


```python
import pandas as pd
import toytree

```


```python
otol = toytree.otol

resolved = otol.resolve_taxonomic_names(
    ["Homo sapiens", "Pan troglodytes"], on_ambiguous="raise", on_unresolved="raise",
)
ott_ids = [int(value) for value in resolved["ott_id"]]
resolved[["query", "ott_id", "ncbi_id"]]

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
      <th>ott_id</th>
      <th>ncbi_id</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>Homo sapiens</td>
      <td>770315</td>
      <td>9606</td>
    </tr>
    <tr>
      <th>1</th>
      <td>Pan troglodytes</td>
      <td>417950</td>
      <td>9598</td>
    </tr>
  </tbody>
</table>
</div>



## Name candidates: fetch_json_match_names

`fetch_json_match_names(query, approximate=False, context=None)` accepts one name or a sequence. It returns the raw TNRS `results` list; each result contains a `matches` list, possibly empty. `approximate` enables fuzzy matching and `context` restricts taxonomic context. Use `resolve_taxonomic_names` for standardized statuses, policies, and cross-references.


```python
raw_matches = otol.fetch_json_match_names(["Homo sapiens", "Pan troglodytes"])
pd.DataFrame([
    {"query": item.get("name", item.get("id")), "candidates": len(item.get("matches", []))}
    for item in raw_matches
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
      <th>candidates</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>Homo sapiens</td>
      <td>1</td>
    </tr>
    <tr>
      <th>1</th>
      <td>Pan troglodytes</td>
      <td>1</td>
    </tr>
  </tbody>
</table>
</div>



## Taxonomy version: fetch_json_taxonomy_about

`fetch_json_taxonomy_about()` takes no arguments and returns taxonomy metadata as a dictionary. Record this alongside results: an OTT ID and the active synthesis release describe different components of OpenTree.


```python
taxonomy_about = otol.fetch_json_taxonomy_about()
pd.Series({key: value for key, value in taxonomy_about.items()
           if isinstance(value, (str, int, float))}, name="taxonomy metadata")
```




    author                             open tree of life project
    name                                                     ott
    source                                          ott3.7draft3
    version                                                  3.7
    weburl     https://tree.opentreeoflife.org/about/taxonomy...
    Name: taxonomy metadata, dtype: object



## Taxonomy records: fetch_json_taxon_info

```python
fetch_json_taxon_info(query, include_lineage=False,
                     include_children=False, include_terminal_descendants=False)
```

Returns one dictionary per query in input order, including for a single query. `include_lineage` adds ancestors from immediate parent toward root; `include_children` adds immediate children; `include_terminal_descendants` requests terminal descendant IDs where supported. Full descendant queries for large clades can be expensive.

Taxonomy describes classification and cross-references, not branch lengths or ages.


```python
taxon = otol.fetch_json_taxon_info({"ncbi": 9606}, include_lineage=True)[0]
pd.DataFrame(taxon.get("lineage", [])).reindex(columns=["name", "rank", "ott_id"]).head(8)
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
      <th>rank</th>
      <th>ott_id</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>Homo</td>
      <td>genus</td>
      <td>770309</td>
    </tr>
    <tr>
      <th>1</th>
      <td>Homininae</td>
      <td>subfamily</td>
      <td>312031</td>
    </tr>
    <tr>
      <th>2</th>
      <td>Hominidae</td>
      <td>family</td>
      <td>770311</td>
    </tr>
    <tr>
      <th>3</th>
      <td>Hominoidea</td>
      <td>superfamily</td>
      <td>386191</td>
    </tr>
    <tr>
      <th>4</th>
      <td>Catarrhini</td>
      <td>parvorder</td>
      <td>842867</td>
    </tr>
    <tr>
      <th>5</th>
      <td>Simiiformes</td>
      <td>infraorder</td>
      <td>386195</td>
    </tr>
    <tr>
      <th>6</th>
      <td>Haplorrhini</td>
      <td>suborder</td>
      <td>702152</td>
    </tr>
    <tr>
      <th>7</th>
      <td>Primates</td>
      <td>no rank</td>
      <td>913935</td>
    </tr>
  </tbody>
</table>
</div>




```python
genus = otol.fetch_json_taxon_info(
    "Pan", include_children=True, include_terminal_descendants=True,
)[0]
pd.Series({
    "name": genus.get("name"), "ott_id": genus.get("ott_id"),
    "returned fields": ", ".join(sorted(genus)),
    "immediate children": len(genus.get("children", [])),
})
```




    name                                                                Pan
    ott_id                                                           417957
    returned fields       children, flags, is_suppressed, is_suppressed_...
    immediate children                                                    2
    dtype: object



## Synthesis node information: fetch_json_node_info

`fetch_json_node_info(query, include_lineage=False)` accepts one query or a mixed sequence of names, OTT IDs, and node IDs. It always returns a list of records. `include_lineage=True` requests **synthesis** ancestry, which differs from taxonomy ancestry. Optional support/source fields are evidence metadata and should be interpreted using the raw API schema, not as generic numeric bootstrap support.


```python
node_records = otol.fetch_json_node_info(ott_ids, include_lineage=True)
pd.DataFrame([
    {"node_id": record.get("node_id"),
     "fields": ", ".join(sorted(record))}
    for record in node_records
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
      <th>node_id</th>
      <th>fields</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>ott770315</td>
      <td>lineage, node_id, num_tips, query, source_id_m...</td>
    </tr>
    <tr>
      <th>1</th>
      <td>ott417950</td>
      <td>lineage, node_id, num_tips, query, source_id_m...</td>
    </tr>
  </tbody>
</table>
</div>



## Shared ancestor: fetch_json_mrca

`fetch_json_mrca(query)` takes a sequence of at least two queries and returns the raw synthesis MRCA payload. Inspect `mrca`, `nearest_taxon`, and service/version fields where supplied. A synthetic MRCA need not be a named taxon. This is a topology query, not a divergence-time query.


```python
mrca = otol.fetch_json_mrca(ott_ids)
pd.Series({
    "returned fields": ", ".join(sorted(mrca)),
    "mrca node_id": mrca.get("mrca", {}).get("node_id"),
    "nearest named taxon": mrca.get("nearest_taxon", {}).get("name"),
    "synthesis release": mrca.get("synth_id"),
})
```




    returned fields        mrca, nearest_taxon, source_id_map, synth_id
    mrca node_id                                   mrcaott83926ott84217
    nearest named taxon                                       Homininae
    synthesis release                                      opentree16.1
    dtype: object



## Complete clade: fetch_json_subtree

`fetch_json_subtree(query, extra_params=None)` returns a dictionary containing `newick` for the clade below one taxon/node. Extra endpoint options override request keys; this wrapper expects `format="newick"`. Set `height_limit` for a bounded request rather than retrieving all descendants of a large clade. The service's size limits still apply.


```python
subtree_payload = otol.fetch_json_subtree(
    "Pan", extra_params={"height_limit": 2, "label_format": "name_and_id"},
)
subtree = toytree.tree(subtree_payload["newick"])
pd.Series({"tips in bounded subtree": subtree.ntips,
           "returned fields": ", ".join(sorted(subtree_payload))})
```




    tips in bounded subtree                             6
    returned fields            newick, supporting_studies
    dtype: object



## Selected taxa: fetch_json_induced_subtree

`fetch_json_induced_subtree(query, label_format="name_and_id")` takes a sequence and returns their induced synthetic subtree plus service metadata. Label formats are `"name"`, `"id"`, and `"name_and_id"`. Retain IDs when matching nodes back to your data.

Unlike `subtree`, an induced tree relates selected nodes rather than all descendants of one clade. Unlike the high-level builders, this raw wrapper does not join taxonomy records or attach NCBI features.


```python
induced_payload = otol.fetch_json_induced_subtree(ott_ids, label_format="name_and_id")
pd.Series({
    "newick": induced_payload["newick"],
    "broken": induced_payload.get("broken", {}),
    "unknown": induced_payload.get("unknown", {}),
    "synth_id": induced_payload.get("synth_id"),
})
```




    newick      ((((((((((Homo_sapiens_ott770315)mrcaott83926o...
    broken                                                     {}
    unknown                                                    {}
    synth_id                                                 None
    dtype: object



An HTTP failure can carry diagnostic information in the exception instead of returning a dictionary. The [tree-builder guide](otol-trees.md#missing-and-broken-taxa) explains incomplete coverage and broken taxa.

## Study discovery

These functions search the curated study index and return deduplicated `matched_studies` records. One string or a sequence is accepted. The union is deduplicated by study ID when available. An empty list is a valid search result; it is not evidence that the literature contains no relevant study. `verbose=True` requests detailed records, while `False` requests abbreviated metadata.

| Function | Searched property | Interpretation |
| --- | --- | --- |
| `fetch_json_studies_by_author(query, verbose=True)` | `ot:studyPublicationReference` | Publication-reference text search, not unique author identity |
| `fetch_json_studies_by_taxa(query, verbose=True)` | `ot:focalCladeOTTTaxonName` | Annotated focal clade, not every sampled tip |
| `fetch_json_studies_by_doi(query, verbose=True)` | `ot:studyPublication` | DOI; accepts bare DOI, DOI URL, or `doi:` prefix |

Each search below displays a small selection of records.


```python
def study_summary(records):
    columns = ["ot:studyId", "ot:studyPublicationReference", "ot:studyPublication"]
    return pd.DataFrame(records).reindex(columns=columns).head(3)

by_author = otol.fetch_json_studies_by_author("Smith", verbose=True)
study_summary(by_author)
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
      <th>ot:studyId</th>
      <th>ot:studyPublicationReference</th>
      <th>ot:studyPublication</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>pg_1881</td>
      <td>Smith P., &amp; Brown B. 2008. Utility of DNA Sequ...</td>
      <td>http://dx.doi.org/10.1603/0013-8746(2008)101[7...</td>
    </tr>
    <tr>
      <th>1</th>
      <td>ot_1974</td>
      <td>Smith, S. A., &amp; Brown, J. W. (2018). Construct...</td>
      <td>http://dx.doi.org/10.1002/ajb2.1019</td>
    </tr>
    <tr>
      <th>2</th>
      <td>ot_1474</td>
      <td>Gryganskyi A.P., Humber R., Smith M.E., Miadli...</td>
      <td>http://dx.doi.org/10.1016/j.ympev.2012.07.026</td>
    </tr>
  </tbody>
</table>
</div>




```python
by_taxa = otol.fetch_json_studies_by_taxa("Primates", verbose=True)
study_summary(by_taxa)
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
      <th>ot:studyId</th>
      <th>ot:studyPublicationReference</th>
      <th>ot:studyPublication</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>pg_2816</td>
      <td>Pozzi, Luca, Jason A. Hodgson, Andrew S. Burre...</td>
      <td>http://dx.doi.org/10.1016/j.ympev.2014.02.023</td>
    </tr>
    <tr>
      <th>1</th>
      <td>pg_2402</td>
      <td>Ranwez V., Berry V., Criscuolo A., Fabre P., G...</td>
      <td>http://dx.doi.org/10.1080/10635150701639754</td>
    </tr>
    <tr>
      <th>2</th>
      <td>pg_2656</td>
      <td>Springer, Mark S., Robert W. Meredith, John Ga...</td>
      <td>http://dx.doi.org/10.1371/journal.pone.0049521</td>
    </tr>
  </tbody>
</table>
</div>




```python
by_doi = otol.fetch_json_studies_by_doi("https://doi.org/10.1002/ajb2.1019")
study_summary(by_doi)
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
      <th>ot:studyId</th>
      <th>ot:studyPublicationReference</th>
      <th>ot:studyPublication</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>ot_1974</td>
      <td>Smith, S. A., &amp; Brown, J. W. (2018). Construct...</td>
      <td>http://dx.doi.org/10.1002/ajb2.1019</td>
    </tr>
  </tbody>
</table>
</div>



Study records identify publications and curated study resources; these wrappers do **not** download the original study tree or establish that a study contributed to a particular synthetic branch. To retrieve a study or one of its trees, use the external [OpenTree study API](https://github.com/OpenTreeOfLife/germinator/wiki/Studies-API-v3) with its study/tree identifiers. ToyTree does not currently expose a dedicated study-tree download wrapper.

## ToyTree builders and Newick compatibility

Use [`fetch_tree_from_taxonomy` or `fetch_tree_from_synthesis`](otol-trees.md) for a `ToyTree` with OTT/NCBI features. Their input is a reviewed resolution DataFrame. To export, call `tree.write` explicitly and choose which features to serialize.


```python
tree = otol.fetch_tree_from_taxonomy(resolved).mod.remove_unary_nodes()
newick = tree.write(
    internal_labels="name", features=["ott_id", "ncbi_id"],
)
roundtrip = toytree.tree(newick)
pd.Series({"exported tips": tree.ntips, "parsed tips": roundtrip.ntips,
           "newick characters": len(newick)})
```




    exported tips          2
    parsed tips            2
    newick characters    163
    dtype: int64



The deprecated `fetch_newick_subtree_from_taxonomy(resolved, label_template="{matched_name}_ott{ott_id}")` and `fetch_newick_induced_tree_otol(resolved, label_template="{matched_name}", constrain_by_taxonomy=True, force_as_tips=True)` return **strings** and emit `DeprecationWarning`. The latter has a different historical label-template default. Migrate to the ToyTree builders; calling `toytree.tree(...)` on a returned Newick remains supported.

## Configuration, errors, and reproducibility

**Configuration is optional.** The first OpenTree request automatically creates a client with a 20-second request timeout, up to four retries, and the cache settings below. None of the earlier examples requires setup. Call `otol.configure_client(...)` only to override these settings; TimeTree has an independent [configuration function](otol-timetree.md#timetree-client-configuration).

```python
configure_client(base_url="https://api.opentreeoflife.org/v3/",
                 timeout=20.0, max_retries=4, backoff_factor=0.5,
                 cache=True, cache_dir=None, cache_ttl=604800, session=None)
```

| Option | Meaning |
| --- | --- |
| `base_url` | HTTP(S) API base; included in cache identity |
| `timeout` | Positive timeout in seconds for each request, not the whole workflow |
| `max_retries`, `backoff_factor` | Retry budget and delay scale on internally created sessions; transient statuses include 429 and common 5xx responses |
| `cache`, `cache_dir` | Enable selected response caches; default directory is `toytree_opentree_cache` under the system temporary directory |
| `cache_ttl` | Lifetime in seconds (seven days by default); `None` retains indefinitely; `0` expires immediately |
| `session` | Optional caller-owned `requests.Session`; configure its own adapters/retries if supplied |

Only taxonomy-about and induced-subtree requests currently opt into the OpenTree disk cache. Name resolution, taxonomy-info, node/MRCA, full-subtree, and study requests still reach the service. TimeTree separately caches its JSON queries. Cache writes are atomic; unreadable or expired cache entries are misses. A cache neither pins a remote release nor replaces a saved analysis record.


```python
otol.configure_client(timeout=30, max_retries=2, cache=True, cache_ttl=86400)
# Reset closes an internally owned session and lazily restores defaults.
otol.reset_client()
print("OpenTree configuration reset; no endpoint request is made by reset_client().")
```

    OpenTree configuration reset; no endpoint request is made by reset_client().


`configure_client` replaces the default client; configuration validation can immediately raise `ValueError` or `TypeError`. Request failures are reported as `ToytreeError` with endpoint/status context. `reset_client()` has no arguments, returns `None`, preserves disk caches, and does not close a caller-owned session.

Save the reviewed IDs, retrieval date, request options, topology, and service release metadata with the analysis. For remote schemas, consult the [OpenTree API index](https://github.com/OpenTreeOfLife/germinator/wiki/Open-Tree-of-Life-Web-APIs).
