<div class="nb-md-page-hook" aria-hidden="true"></div>

# Read and manage alignments

`Alignment` holds named DNA sequences that have already been aligned: each column represents a putatively homologous site. It provides compact storage, a readable preview, file I/O, and explicit selection of taxa and sites. The same object can be passed to ToyTree's distance, likelihood, fitting, and bootstrap methods.

Reading sequences does not align them. Unequal-length records raise an error, and this first implementation supports DNA rather than protein or RNA sequences.

See [Phylogenetic inference](infer.md) for related tools and [Distance trees](infer-distance-trees.md) and [Likelihood trees](infer-likelihood-trees.md) for a combined workflow.
The first preview row is a **consensus**, the most frequent exact symbol at each displayed column across all sequences. It is a visual reference, not an inferred ancestor. Ties follow `ACGTRYSWKMBDHVN-?.` order; gaps, missing observations, and ambiguity codes are counted as separate symbols.

Tip rows show `.` for a consensus match and the original character for a difference. In HTML, consensus bases and differences have colored backgrounds, while match dots have no background. Hover to see the original symbol: a literal missing-data `.` can otherwise look like a match dot. `...` marks omitted columns. The original sequences remain available through `get_sequence`, `.to_dict()`, and file export.



```python
import toytree
```

## Read or construct an alignment

Use `read_alignment` for a file path or an open text handle. FASTA uses the first header token as the taxon name and keeps the rest as a description. Wrapped sequence lines are joined, lowercase bases become uppercase, and rows retain their input order.

Here we use a small literal FASTA example so the tutorial runs without downloading data. `from_string` distinguishes file contents from a file path.


```python
# Parse two aligned sequences, retaining their descriptions.
alignment = toytree.Alignment.from_string(
    ">a sample one\nacgtacgtrn--\n"
    ">b sample two\nacgtacgtan--\n",
    format="fasta",
)

# Preview the object without expanding its entire contents.
alignment
```




<div class="tt-alignment-preview" style="overflow-x:auto"><style>.tt-alignment-preview [role=cell]>span{display:inline-block;width:1ch;font:inherit;color:black;text-align:center;border-right:1px solid #ddd;border-bottom:1px solid #ddd}.tt-alignment-preview [role=cell]{border-left:1px solid #ddd}.tt-alignment-preview [role=row]:first-child [role=cell]{border-top:1px solid #ddd}.tt-alignment-preview .tt-spacer,.tt-alignment-preview [role=cell]>.tt-spacer{background:#c7c7c7;color:white}.tt-alignment-preview .tt-A{background:#d8efd8}.tt-alignment-preview .tt-C{background:#dceafb}.tt-alignment-preview .tt-G{background:#fff0bf}.tt-alignment-preview .tt-T{background:#f7dada}.tt-alignment-preview .tt-missing{background:#eeeeee}.tt-alignment-preview .tt-ambiguity{background:#e9dff5}</style><p><strong>DNA Alignment</strong> · 2 sequences × 12 sites · 24 bytes</p><div>Sites (0-based): 0–11</div><div>. = consensus match; hover for original symbols; ... = omitted sites</div><div role="table" aria-label="Sites (0-based): 0–11" style="display:table;font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;font-size:14px;line-height:1.15;color:black"><div role="row" style="display:table-row"><span role="rowheader" style="display:table-cell;padding:0 12px 0 0;font-style:italic;color:#666;border-bottom:1px solid #ddd">consensus</span><span role="cell" style="display:table-cell;padding:0;white-space:pre;"><span class="tt-A" title="Consensus: A">A</span><span class="tt-C" title="Consensus: C">C</span><span class="tt-G" title="Consensus: G">G</span><span class="tt-T" title="Consensus: T">T</span><span class="tt-A" title="Consensus: A">A</span><span class="tt-C" title="Consensus: C">C</span><span class="tt-G" title="Consensus: G">G</span><span class="tt-T" title="Consensus: T">T</span><span class="tt-A" title="Consensus: A">A</span><span class="tt-missing" title="Consensus: N">N</span><span class="tt-missing" title="Consensus: -">-</span><span class="tt-missing" title="Consensus: -">-</span></span></div><div role="row" style="display:table-row"><span role="rowheader" title="sample one" style="display:table-cell;padding:0 12px 0 0;font-weight:bold;white-space:nowrap">a</span><span role="cell" style="display:table-cell;padding:0;white-space:pre"><span title="Observed: A">.</span><span title="Observed: C">.</span><span title="Observed: G">.</span><span title="Observed: T">.</span><span title="Observed: A">.</span><span title="Observed: C">.</span><span title="Observed: G">.</span><span title="Observed: T">.</span><span class="tt-ambiguity" title="Observed: R">R</span><span title="Observed: N">.</span><span title="Observed: -">.</span><span title="Observed: -">.</span></span></div><div role="row" style="display:table-row"><span role="rowheader" title="sample two" style="display:table-cell;padding:0 12px 0 0;font-weight:bold;white-space:nowrap">b</span><span role="cell" style="display:table-cell;padding:0;white-space:pre"><span title="Observed: A">.</span><span title="Observed: C">.</span><span title="Observed: G">.</span><span title="Observed: T">.</span><span title="Observed: A">.</span><span title="Observed: C">.</span><span title="Observed: G">.</span><span title="Observed: T">.</span><span title="Observed: A">.</span><span title="Observed: N">.</span><span title="Observed: -">.</span><span title="Observed: -">.</span></span></div></div></div>




```python
# Write a FASTA file, then read it through the file interface.
alignment.write("example.fasta")

# Parse the saved file into a new alignment.
loaded = toytree.io.read_alignment("example.fasta")
```


```python
# Inspect names and descriptions separately from parsing.
print(loaded.names)
print(loaded.descriptions)
print("Shape:", loaded.shape)
print("Sequence-buffer bytes:", loaded.nbytes)
```

    ('a', 'b')
    ('sample one', 'sample two')
    Shape: (2, 12)
    Sequence-buffer bytes: 24


Names must be unique and nonempty. Duplicate FASTA identifiers are rejected even if their descriptions differ. `Alignment` also accepts a dictionary of sequence strings, a two-dimensional character array, or a DataFrame with taxa as rows. Only unnamed arrays accept `names=`; otherwise they receive `"0"`, `"1"`, and so on.

The object stores one byte per character, excluding names and other metadata. It preserves partial IUPAC bases, N, gaps, `?`, and `.` distinctly. Which observations contribute to an analysis remains a choice of the inference method; reading does not turn every uncertain observation into N.


```python
# Copy the parsed alignment into a character array for another library.
characters = alignment.to_numpy()

# Construct an independently owned Alignment with the same taxon names.
constructed = toytree.Alignment(characters, names=alignment.names)
```

## Select taxa and sites

Selections return new alignments. Requested taxon order is preserved, and duplicate taxa are rejected. Site selection accepts a slice, a Boolean mask, or an integer vector. Site selection and preview labels both use zero-based indices. `slice(0, 5)` selects indices 0 through 4, the first five columns. A selected alignment labels its own columns from zero; it does not retain the source alignment's coordinates. Repeated site indices are retained, which is useful for resampling.


```python
# Reverse the taxon order and retain the first six columns.
selected = alignment.select_taxa(["b", "a"])

# Retain the first six columns of the selected taxa.
selected = selected.select_sites(slice(0, 6))

# Retain repeated columns explicitly, as in a bootstrap draw.
repeated = alignment.select_sites([0, 0, 4, 7])
```


```python
# Retrieve one sequence without converting every row.
repeated_sequence = repeated.get_sequence("a")

# Display the selected alignment and the resampled sequence.
print(selected)
print("Repeated columns for a:", repeated_sequence)
```

    Alignment(DNA, 2 sequences × 6 sites, 12 bytes)
    Sites (0-based): 0–5
    . = consensus match; original missing '.' may also appear; ... = omitted sites
    consensus            ACGTAC
    b                    ......
    a                    ......
    Repeated columns for a: AAAT


Data and metadata are immutable. Use selections or construct a new alignment to change them. `to_dict()`, `to_numpy()`, and `to_dataframe()` return independent data, so editing those results leaves the alignment unchanged. `to_numpy()` uses one-byte `S1` characters; the DataFrame conversion uses character strings and can require much more memory. `iter_sequences()` yields one `(name, sequence)` pair at a time.


```python
# Convert only the small selection needed for another library.
characters = selected.to_numpy()

# Show the returned character array.
characters
```




    array([[b'A', b'C', b'G', b'T', b'A', b'C'],
           [b'A', b'C', b'G', b'T', b'A', b'C']], dtype='|S1')



## Simulate data and infer a tree

The sequence simulator can return an `Alignment` directly with `return_type="alignment"`. Its default remains a dictionary for compatibility. Here, known branches generate homologous sites under JC69; a distance estimate then supplies BIONJ with evidence about the underlying tree.


```python
# Specify a known history in expected substitutions per site.
reference = toytree.tree("((a:0.08,b:0.15):0.12,c:0.20,d:0.10);")

# Generate reproducible DNA data in the compact representation.
simulated = toytree.pcm.simulate_sequence_alignment(
    reference, nsites=2000, seed=21, return_type="alignment",
)

# Large alignments show only a bounded excerpt.
simulated
```




<div class="tt-alignment-preview" style="overflow-x:auto"><style>.tt-alignment-preview [role=cell]>span{display:inline-block;width:1ch;font:inherit;color:black;text-align:center;border-right:1px solid #ddd;border-bottom:1px solid #ddd}.tt-alignment-preview [role=cell]{border-left:1px solid #ddd}.tt-alignment-preview [role=row]:first-child [role=cell]{border-top:1px solid #ddd}.tt-alignment-preview .tt-spacer,.tt-alignment-preview [role=cell]>.tt-spacer{background:#c7c7c7;color:white}.tt-alignment-preview .tt-A{background:#d8efd8}.tt-alignment-preview .tt-C{background:#dceafb}.tt-alignment-preview .tt-G{background:#fff0bf}.tt-alignment-preview .tt-T{background:#f7dada}.tt-alignment-preview .tt-missing{background:#eeeeee}.tt-alignment-preview .tt-ambiguity{background:#e9dff5}</style><p><strong>DNA Alignment</strong> · 4 sequences × 2000 sites · 8,000 bytes</p><div>Sites (0-based): 0–29 ... 1970–1999</div><div>. = consensus match; hover for original symbols; ... = omitted sites</div><div role="table" aria-label="Sites (0-based): 0–29 ... 1970–1999" style="display:table;font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;font-size:14px;line-height:1.15;color:black"><div role="row" style="display:table-row"><span role="rowheader" style="display:table-cell;padding:0 12px 0 0;font-style:italic;color:#666;border-bottom:1px solid #ddd">consensus</span><span role="cell" style="display:table-cell;padding:0;white-space:pre;"><span class="tt-T" title="Consensus: T">T</span><span class="tt-G" title="Consensus: G">G</span><span class="tt-G" title="Consensus: G">G</span><span class="tt-A" title="Consensus: A">A</span><span class="tt-T" title="Consensus: T">T</span><span class="tt-T" title="Consensus: T">T</span><span class="tt-C" title="Consensus: C">C</span><span class="tt-A" title="Consensus: A">A</span><span class="tt-G" title="Consensus: G">G</span><span class="tt-G" title="Consensus: G">G</span><span class="tt-A" title="Consensus: A">A</span><span class="tt-G" title="Consensus: G">G</span><span class="tt-T" title="Consensus: T">T</span><span class="tt-A" title="Consensus: A">A</span><span class="tt-T" title="Consensus: T">T</span><span class="tt-G" title="Consensus: G">G</span><span class="tt-A" title="Consensus: A">A</span><span class="tt-A" title="Consensus: A">A</span><span class="tt-T" title="Consensus: T">T</span><span class="tt-A" title="Consensus: A">A</span><span class="tt-C" title="Consensus: C">C</span><span class="tt-G" title="Consensus: G">G</span><span class="tt-G" title="Consensus: G">G</span><span class="tt-A" title="Consensus: A">A</span><span class="tt-C" title="Consensus: C">C</span><span class="tt-C" title="Consensus: C">C</span><span class="tt-T" title="Consensus: T">T</span><span class="tt-G" title="Consensus: G">G</span><span class="tt-C" title="Consensus: C">C</span><span class="tt-A" title="Consensus: A">A</span><span class="tt-spacer" style="width:3ch">...</span><span class="tt-G" title="Consensus: G">G</span><span class="tt-C" title="Consensus: C">C</span><span class="tt-T" title="Consensus: T">T</span><span class="tt-T" title="Consensus: T">T</span><span class="tt-T" title="Consensus: T">T</span><span class="tt-A" title="Consensus: A">A</span><span class="tt-A" title="Consensus: A">A</span><span class="tt-C" title="Consensus: C">C</span><span class="tt-G" title="Consensus: G">G</span><span class="tt-A" title="Consensus: A">A</span><span class="tt-A" title="Consensus: A">A</span><span class="tt-T" title="Consensus: T">T</span><span class="tt-G" title="Consensus: G">G</span><span class="tt-T" title="Consensus: T">T</span><span class="tt-T" title="Consensus: T">T</span><span class="tt-G" title="Consensus: G">G</span><span class="tt-C" title="Consensus: C">C</span><span class="tt-C" title="Consensus: C">C</span><span class="tt-G" title="Consensus: G">G</span><span class="tt-A" title="Consensus: A">A</span><span class="tt-T" title="Consensus: T">T</span><span class="tt-G" title="Consensus: G">G</span><span class="tt-T" title="Consensus: T">T</span><span class="tt-T" title="Consensus: T">T</span><span class="tt-G" title="Consensus: G">G</span><span class="tt-C" title="Consensus: C">C</span><span class="tt-A" title="Consensus: A">A</span><span class="tt-C" title="Consensus: C">C</span><span class="tt-T" title="Consensus: T">T</span><span class="tt-C" title="Consensus: C">C</span></span></div><div role="row" style="display:table-row"><span role="rowheader" title="" style="display:table-cell;padding:0 12px 0 0;font-weight:bold;white-space:nowrap">a</span><span role="cell" style="display:table-cell;padding:0;white-space:pre"><span class="tt-C" title="Observed: C">C</span><span title="Observed: G">.</span><span title="Observed: G">.</span><span title="Observed: A">.</span><span title="Observed: T">.</span><span title="Observed: T">.</span><span title="Observed: C">.</span><span title="Observed: A">.</span><span title="Observed: G">.</span><span title="Observed: G">.</span><span title="Observed: A">.</span><span title="Observed: G">.</span><span title="Observed: T">.</span><span class="tt-T" title="Observed: T">T</span><span title="Observed: T">.</span><span title="Observed: G">.</span><span title="Observed: A">.</span><span title="Observed: A">.</span><span title="Observed: T">.</span><span class="tt-C" title="Observed: C">C</span><span title="Observed: C">.</span><span title="Observed: G">.</span><span title="Observed: G">.</span><span class="tt-G" title="Observed: G">G</span><span title="Observed: C">.</span><span title="Observed: C">.</span><span title="Observed: T">.</span><span title="Observed: G">.</span><span title="Observed: C">.</span><span title="Observed: A">.</span><span class="tt-spacer" style="width:3ch">...</span><span title="Observed: G">.</span><span title="Observed: C">.</span><span title="Observed: T">.</span><span title="Observed: T">.</span><span title="Observed: T">.</span><span title="Observed: A">.</span><span title="Observed: A">.</span><span title="Observed: C">.</span><span title="Observed: G">.</span><span title="Observed: A">.</span><span title="Observed: A">.</span><span title="Observed: T">.</span><span title="Observed: G">.</span><span title="Observed: T">.</span><span title="Observed: T">.</span><span title="Observed: G">.</span><span title="Observed: C">.</span><span title="Observed: C">.</span><span title="Observed: G">.</span><span title="Observed: A">.</span><span title="Observed: T">.</span><span title="Observed: G">.</span><span title="Observed: T">.</span><span title="Observed: T">.</span><span title="Observed: G">.</span><span title="Observed: C">.</span><span title="Observed: A">.</span><span title="Observed: C">.</span><span title="Observed: T">.</span><span title="Observed: C">.</span></span></div><div role="row" style="display:table-row"><span role="rowheader" title="" style="display:table-cell;padding:0 12px 0 0;font-weight:bold;white-space:nowrap">b</span><span role="cell" style="display:table-cell;padding:0;white-space:pre"><span title="Observed: T">.</span><span title="Observed: G">.</span><span title="Observed: G">.</span><span title="Observed: A">.</span><span class="tt-C" title="Observed: C">C</span><span title="Observed: T">.</span><span title="Observed: C">.</span><span class="tt-T" title="Observed: T">T</span><span title="Observed: G">.</span><span title="Observed: G">.</span><span title="Observed: A">.</span><span title="Observed: G">.</span><span class="tt-C" title="Observed: C">C</span><span class="tt-T" title="Observed: T">T</span><span title="Observed: T">.</span><span title="Observed: G">.</span><span title="Observed: A">.</span><span title="Observed: A">.</span><span title="Observed: T">.</span><span class="tt-C" title="Observed: C">C</span><span title="Observed: C">.</span><span title="Observed: G">.</span><span title="Observed: G">.</span><span class="tt-G" title="Observed: G">G</span><span title="Observed: C">.</span><span title="Observed: C">.</span><span title="Observed: T">.</span><span title="Observed: G">.</span><span title="Observed: C">.</span><span title="Observed: A">.</span><span class="tt-spacer" style="width:3ch">...</span><span title="Observed: G">.</span><span title="Observed: C">.</span><span title="Observed: T">.</span><span title="Observed: T">.</span><span title="Observed: T">.</span><span title="Observed: A">.</span><span title="Observed: A">.</span><span title="Observed: C">.</span><span title="Observed: G">.</span><span title="Observed: A">.</span><span title="Observed: A">.</span><span title="Observed: T">.</span><span title="Observed: G">.</span><span title="Observed: T">.</span><span title="Observed: T">.</span><span title="Observed: G">.</span><span title="Observed: C">.</span><span title="Observed: C">.</span><span title="Observed: G">.</span><span title="Observed: A">.</span><span title="Observed: T">.</span><span title="Observed: G">.</span><span title="Observed: T">.</span><span title="Observed: T">.</span><span title="Observed: G">.</span><span title="Observed: C">.</span><span title="Observed: A">.</span><span title="Observed: C">.</span><span title="Observed: T">.</span><span title="Observed: C">.</span></span></div><div role="row" style="display:table-row"><span role="rowheader" title="" style="display:table-cell;padding:0 12px 0 0;font-weight:bold;white-space:nowrap">c</span><span role="cell" style="display:table-cell;padding:0;white-space:pre"><span title="Observed: T">.</span><span title="Observed: G">.</span><span class="tt-C" title="Observed: C">C</span><span class="tt-C" title="Observed: C">C</span><span title="Observed: T">.</span><span title="Observed: T">.</span><span title="Observed: C">.</span><span title="Observed: A">.</span><span class="tt-T" title="Observed: T">T</span><span title="Observed: G">.</span><span class="tt-T" title="Observed: T">T</span><span title="Observed: G">.</span><span title="Observed: T">.</span><span title="Observed: A">.</span><span title="Observed: T">.</span><span class="tt-C" title="Observed: C">C</span><span title="Observed: A">.</span><span title="Observed: A">.</span><span title="Observed: T">.</span><span title="Observed: A">.</span><span class="tt-A" title="Observed: A">A</span><span title="Observed: G">.</span><span class="tt-A" title="Observed: A">A</span><span title="Observed: A">.</span><span title="Observed: C">.</span><span title="Observed: C">.</span><span title="Observed: T">.</span><span title="Observed: G">.</span><span title="Observed: C">.</span><span title="Observed: A">.</span><span class="tt-spacer" style="width:3ch">...</span><span title="Observed: G">.</span><span class="tt-T" title="Observed: T">T</span><span title="Observed: T">.</span><span class="tt-G" title="Observed: G">G</span><span title="Observed: T">.</span><span title="Observed: A">.</span><span class="tt-T" title="Observed: T">T</span><span title="Observed: C">.</span><span title="Observed: G">.</span><span title="Observed: A">.</span><span title="Observed: A">.</span><span class="tt-C" title="Observed: C">C</span><span class="tt-C" title="Observed: C">C</span><span title="Observed: T">.</span><span title="Observed: T">.</span><span title="Observed: G">.</span><span title="Observed: C">.</span><span title="Observed: C">.</span><span title="Observed: G">.</span><span title="Observed: A">.</span><span title="Observed: T">.</span><span title="Observed: G">.</span><span title="Observed: T">.</span><span title="Observed: T">.</span><span title="Observed: G">.</span><span title="Observed: C">.</span><span title="Observed: A">.</span><span title="Observed: C">.</span><span class="tt-C" title="Observed: C">C</span><span class="tt-G" title="Observed: G">G</span></span></div><div role="row" style="display:table-row"><span role="rowheader" title="" style="display:table-cell;padding:0 12px 0 0;font-weight:bold;white-space:nowrap">d</span><span role="cell" style="display:table-cell;padding:0;white-space:pre"><span class="tt-G" title="Observed: G">G</span><span title="Observed: G">.</span><span title="Observed: G">.</span><span class="tt-C" title="Observed: C">C</span><span class="tt-G" title="Observed: G">G</span><span title="Observed: T">.</span><span title="Observed: C">.</span><span title="Observed: A">.</span><span class="tt-T" title="Observed: T">T</span><span title="Observed: G">.</span><span title="Observed: A">.</span><span title="Observed: G">.</span><span title="Observed: T">.</span><span title="Observed: A">.</span><span title="Observed: T">.</span><span title="Observed: G">.</span><span title="Observed: A">.</span><span title="Observed: A">.</span><span title="Observed: T">.</span><span title="Observed: A">.</span><span title="Observed: C">.</span><span title="Observed: G">.</span><span class="tt-C" title="Observed: C">C</span><span title="Observed: A">.</span><span title="Observed: C">.</span><span title="Observed: C">.</span><span title="Observed: T">.</span><span title="Observed: G">.</span><span title="Observed: C">.</span><span title="Observed: A">.</span><span class="tt-spacer" style="width:3ch">...</span><span title="Observed: G">.</span><span title="Observed: C">.</span><span title="Observed: T">.</span><span title="Observed: T">.</span><span class="tt-A" title="Observed: A">A</span><span title="Observed: A">.</span><span class="tt-C" title="Observed: C">C</span><span title="Observed: C">.</span><span class="tt-C" title="Observed: C">C</span><span title="Observed: A">.</span><span title="Observed: A">.</span><span class="tt-G" title="Observed: G">G</span><span class="tt-T" title="Observed: T">T</span><span title="Observed: T">.</span><span title="Observed: T">.</span><span title="Observed: G">.</span><span title="Observed: C">.</span><span title="Observed: C">.</span><span title="Observed: G">.</span><span title="Observed: A">.</span><span title="Observed: T">.</span><span title="Observed: G">.</span><span class="tt-G" title="Observed: G">G</span><span title="Observed: T">.</span><span title="Observed: G">.</span><span title="Observed: C">.</span><span title="Observed: A">.</span><span class="tt-G" title="Observed: G">G</span><span title="Observed: T">.</span><span class="tt-G" title="Observed: G">G</span></span></div></div></div>




```python
# Estimate corrected distances from the alignment object.
distances = toytree.infer.sequence_distance_matrix(simulated, model="JC69")

# Infer the unrooted relationships and lengths from those distances.

# Infer relationships from the distance matrix.
inferred = toytree.infer.matrix_to_bionj(distances)

# Compare the known and inferred histories on independent scales.
toytree.mtree([reference, inferred]).draw(
    shape=(1, 2), layout="r", width=580, height=300,
    label=["Generating history", "BIONJ estimate"],
    tip_labels_style={"font-size": 14}, scale_bar=True,
);
```


<div class="toyplot" id="t194b7f72e2bf48e0867d7579a1087751" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="580.0px" height="300.0px" viewBox="0 0 580.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tc2ae51dbfe304d128f8caebd7c1423a7"><g class="toyplot-coordinates-Cartesian" id="te0e558dff853499298ca3a2523f20d2b"><clipPath id="td84906198ac2407992741c06bff6a9a9"><rect x="30.0" y="65.06639780609774" width="250.0" height="180.0"></rect></clipPath><g clip-path="url(#td84906198ac2407992741c06bff6a9a9)"></g><g class="toyplot-coordinates-Axis" id="t0f936f85544e420daa7d115f423177b5" transform="translate(30.0,245.06639780609774)"><line x1="0.9947765400113097" y1="0" x2="232.3088940124383" y2="0" style=""></line><g><line x1="18.12915561204295" y1="0" x2="18.12915561204295" y2="-5.0" style=""></line><line x1="60.965103292122016" y1="0" x2="60.965103292122016" y2="-5.0" style=""></line><line x1="103.80105097220108" y1="0" x2="103.80105097220108" y2="-5.0" style=""></line><line x1="146.63699865228017" y1="0" x2="146.63699865228017" y2="-5.0" style=""></line><line x1="189.47294633235921" y1="0" x2="189.47294633235921" y2="-5.0" style=""></line><line x1="232.3088940124383" y1="0" x2="232.3088940124383" y2="-5.0" style=""></line></g><g><g transform="translate(18.12915561204295,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.25</text></g><g transform="translate(60.965103292122016,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(103.80105097220108,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.15</text></g><g transform="translate(146.63699865228017,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(189.47294633235921,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.05</text></g><g transform="translate(232.3088940124383,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t2c492bfda4704d83b79488977fad5af8"><clipPath id="tb0cc075b2d914b4091a7a0c17fed2c02"><rect x="20.0" y="40.0" width="270.0" height="200.0"></rect></clipPath><g clip-path="url(#tb0cc075b2d914b4091a7a0c17fed2c02)"><g class="toytree-mark-Toytree" id="t92800572fab940589e483a342e7f88c7"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 133.8 194.4 L 133.8 221.7 L 202.3 221.7" id="4,0" style=""></path><path d="M 133.8 194.4 L 133.8 167.2 L 262.3 167.2" id="4,1" style=""></path><path d="M 31.0 121.9 L 31.0 112.8 L 202.3 112.8" id="5,2" style=""></path><path d="M 31.0 121.9 L 31.0 58.3 L 116.7 58.3" id="5,3" style=""></path><path d="M 31.0 121.9 L 31.0 194.4 L 133.8 194.4" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(202.339,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(262.309,167.222)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(202.339,112.778)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(116.667,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(155.0,42.0)"><text x="-62.237" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Generating history</text></g></g><g class="toyplot-coordinates-Cartesian" id="t1225d4490aff4b45ab0b5072b7396e58"><clipPath id="t679e5407e9a64e639827484f4da23101"><rect x="320.0" y="65.06639780609774" width="250.0" height="180.0"></rect></clipPath><g clip-path="url(#t679e5407e9a64e639827484f4da23101)"></g><g class="toyplot-coordinates-Axis" id="te1daf976172b4063959925f134acc749" transform="translate(320.0,245.06639780609774)"><line x1="0.9947765400113091" y1="0" x2="232.30889401243832" y2="0" style=""></line><g><line x1="3.389306971886987" y1="0" x2="3.389306971886987" y2="-5.0" style=""></line><line x1="49.173224379997244" y1="0" x2="49.173224379997244" y2="-5.0" style=""></line><line x1="94.95714178810752" y1="0" x2="94.95714178810752" y2="-5.0" style=""></line><line x1="140.7410591962178" y1="0" x2="140.7410591962178" y2="-5.0" style=""></line><line x1="186.52497660432803" y1="0" x2="186.52497660432803" y2="-5.0" style=""></line><line x1="232.30889401243832" y1="0" x2="232.30889401243832" y2="-5.0" style=""></line></g><g><g transform="translate(3.389306971886987,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.25</text></g><g transform="translate(49.173224379997244,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(94.95714178810752,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.15</text></g><g transform="translate(140.7410591962178,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(186.52497660432803,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.05</text></g><g transform="translate(232.30889401243832,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t4f1608d7c804475db39fe5080302d105"><clipPath id="t2412fc9153794b2dbccb86b3817e8bba"><rect x="310.0" y="40.0" width="270.0" height="200.0"></rect></clipPath><g clip-path="url(#t2412fc9153794b2dbccb86b3817e8bba)"><g class="toytree-mark-Toytree" id="tcb4c25290f064fa3af000a25064a3e54"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 433.7 194.4 L 433.7 221.7 L 552.3 221.7" id="4,0" style=""></path><path d="M 433.7 194.4 L 433.7 167.2 L 520.6 167.2" id="4,1" style=""></path><path d="M 321.0 121.9 L 321.0 112.8 L 485.9 112.8" id="5,2" style=""></path><path d="M 321.0 121.9 L 321.0 58.3 L 405.0 58.3" id="5,3" style=""></path><path d="M 321.0 121.9 L 321.0 194.4 L 433.7 194.4" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(552.309,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(520.581,167.222)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(485.92,112.778)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(404.955,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(445.0,42.0)"><text x="-51.737" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">BIONJ estimate</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tc2ae51dbfe304d128f8caebd7c1423a7";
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
        })(modules["toyplot.coordinates.Axis"],"t0f936f85544e420daa7d115f423177b5",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.020649836113919996, "min": -0.27116114688}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"te1daf976172b4063959925f134acc749",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.0193202187461004, "min": -0.25370141652763706}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


Branch lengths need not be recovered exactly because the alignment is a finite random sample. The simulator supplies a known history for this comparison; it does not make empirical data obey the same assumptions. The displayed root is a drawing choice, not an inferred ancestor.

Continue with [Mismatch and corrected distances](infer-sequence-distances.md), [Likelihood-based distances](infer-sequence-likelihood.md), [Tree likelihood and fitting](infer-sequence-tree.md), or [Bootstrap branch support](infer-sequence-bootstrap.md). Each accepts this object directly, as well as its existing mapping/array/DataFrame inputs. Bootstrap resampling reuses the compact representation rather than rebuilding sequence strings at each draw.

## PHYLIP and format choices

FASTA can be recognized automatically from its header. PHYLIP requires an explicit dialect because layouts and label conventions differ. Use the same format name for reading and writing:

| Format | Names | Layout |
| --- | --- | --- |
| `fasta` | Identifier plus optional description | Wrapped records |
| `phylip-sequential` | Ten-character fields | One complete sequence at a time |
| `phylip-interleaved` | Ten-character fields | Successive blocks across taxa |
| `phylip-relaxed-sequential` | Whitespace-delimited identifiers | Sequential |
| `phylip-relaxed-interleaved` | Whitespace-delimited identifiers | Interleaved |

Strict PHYLIP rejects names longer than ten characters rather than truncating them. Relaxed names and FASTA identifiers cannot contain whitespace. PHYLIP continuation lines contain sequence segments without repeated labels. Descriptions are preserved in FASTA only; PHYLIP exports names and sequences. Period shorthand is rejected in PHYLIP rather than silently assigning it a different meaning. See the [PHYLIP sequence-format documentation](https://phylipweb.github.io/phylip/doc/sequence.html).


```python
# Export long-name-friendly PHYLIP and read the explicit dialect.
simulated.write("example.phy", format="phylip-relaxed-interleaved")

# Read the same explicitly named PHYLIP dialect.
restored = toytree.io.read_alignment(
    "example.phy", format="phylip-relaxed-interleaved",
)

# Without a path, write returns the text instead of creating a file.
short_fasta = selected.write(format="fasta")
```

Paths ending in `.gz` are read and written as gzip files. Open text handles are also supported and remain open after use. Malformed dimensions, incomplete PHYLIP blocks, duplicate identifiers, trailing datasets, and invalid DNA symbols raise errors.

## Larger data and limitations

Text and HTML previews show at most eight rows and sixty sites, with omitted rows and site ranges labeled. Only displayed columns are inspected; the consensus counts every sequence, including rows hidden from the preview, one column at a time. File writing streams sequence segments, but reading still materializes one in-memory alignment; this is not disk-backed storage. Selections and public conversions allocate new data.

Compact storage does not remove the cost of inference. Pairwise distances still require quadratic work in the number of taxa, and bootstrap replicates repeat inference. Gaps are preserved observations, not a model of insertion or deletion events. No sequence alignment algorithm, protein model, or unaligned sequence collection is included here.

## Validation

We tested file dialects and malformed inputs, immutable ownership, bounded safe previews, and numerical equivalence with the existing sequence inputs. Seeded bootstrap and simulation checks verify compatibility. The [validation record](https://github.com/eaton-lab/toytree/tree/master/validation/alignment) includes a reproducible 100-million-character memory/runtime benchmark and its limits.

## References

- [NCBI FASTA format](https://www.ncbi.nlm.nih.gov/genbank/fastaformat/): sequence identifiers and definition lines. This tutorial uses aligned FASTA, which can include gaps.
- [PHYLIP sequence formats](https://phylipweb.github.io/phylip/doc/sequence.html): sequential and interleaved layouts.
