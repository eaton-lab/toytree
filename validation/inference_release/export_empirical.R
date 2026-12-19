# Reproduce the public empirical input; ordinary tests do not require R.
library(ape)
data(woodmouse)
write.dna(woodmouse, "validation/inference_release/woodmouse.fasta", format="fasta")
cat("ape", as.character(packageVersion("ape")), "\n")
