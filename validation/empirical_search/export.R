# Export deterministic subsets without selecting sites or taxa by fit quality.
library(ape)
library(phangorn)
out <- 'validation/empirical_search'
data(woodmouse)
data(yeast)
data(Laurasiatherian)
inputs <- list(woodmouse=woodmouse, yeast=as.DNAbin(yeast), laurasiatherian=as.DNAbin(Laurasiatherian))
manifest <- list()
for (name in names(inputs)) {
  x <- inputs[[name]]
  original <- dim(x)
  rows <- seq_len(nrow(x)); cols <- seq_len(ncol(x))
  if (name == 'yeast') cols <- seq_len(min(2000,ncol(x)))
  if (name == 'laurasiatherian') rows <- unique(round(seq(1,nrow(x),length.out=20)))
  x <- x[rows,cols,drop=FALSE]
  write.dna(x, file.path(out,paste0(name,'.fasta')),format='fasta')
  manifest[[name]] <- list(original_dimensions=original,dimensions=dim(x),rows=rows,columns=range(cols),taxa=rownames(x))
}
dput(list(ape=as.character(packageVersion('ape')),phangorn=as.character(packageVersion('phangorn')),datasets=manifest),file.path(out,'data_manifest.R'))
