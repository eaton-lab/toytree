# Independent nucleotide corrections using ape 5.8.1 (version saved at runtime).
args <- commandArgs(trailingOnly=TRUE)
alignment <- read.csv(args[1], stringsAsFactors=FALSE, check.names=FALSE)
chars <- do.call(rbind, strsplit(alignment$sequence, ""))
rownames(chars) <- alignment$taxon
dna <- ape::as.DNAbin(chars)
for (model in c("raw", "JC69", "K80")) {
  for (deletion in c("pairwise", "complete")) {
    distances <- as.matrix(ape::dist.dna(dna, model=model,
      pairwise.deletion=(deletion == "pairwise")))
    write.csv(distances, file.path(args[2], paste0(model, "-", deletion, ".csv")))
  }
}
writeLines(as.character(packageVersion("ape")), file.path(args[2], "ape-version.txt"))
# Fix the same composition in both implementations, avoiding estimation conventions.
for (model in c("F81", "TN93")) {
  for (deletion in c("pairwise", "complete")) {
    distances <- as.matrix(ape::dist.dna(dna, model=model,
      base.freq=c(0.4, 0.1, 0.2, 0.3),
      pairwise.deletion=(deletion == "pairwise")))
    write.csv(distances, file.path(args[2], paste0(model, "-", deletion, ".csv")))
  }
}
