# Clade-keyed starting guesses (not adopted)

The private experiment stores fitted trial lengths by the four named taxon
partitions and proposed split. It maps pendant lengths by partition, so rebuilding
or reindexing a tree cannot transfer them to the wrong branch. Every reused guess
is evaluated under the current model and messages and compared with the fresh
start; only a nonworse starting likelihood is accepted. No score is reused.

A focused test checks materialization, changed models, current likelihoods, and
input ownership. Complete-search paired results are in `summary.json` and
`complete.json`: frequent reuse does not yield a reliable speed benefit. The
extra start comparisons and model changes consume the apparent unchanged-scan
benefit. Not adopted. These two cases alone would not establish search-quality
preservation for a heuristic starting-point change, even if timing improved.
