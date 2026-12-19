# Independent likelihood evaluation: phangorn::pml on a two-tip tree.
# R's optimize fits their total path length, keeping Q and frequencies fixed.
args <- commandArgs(trailingOnly=TRUE)
library(phangorn)
input <- read.csv(args[1], stringsAsFactors=FALSE)
chars <- do.call(rbind, strsplit(input$sequence, ""))
rownames(chars) <- input$taxon
rows <- list()
models <- c("JC69", "K80", "F81", "HKY85", "TN93", "GTR")
for (model in models) {
  bf <- if (model %in% c("JC69", "K80")) rep(.25,4) else c(.4,.1,.2,.3)
  Q <- switch(model, JC69=rep(1,6), K80=c(1,3,1,1,3,1),
              F81=rep(1,6), HKY85=c(1,3,1,1,3,1),
              TN93=c(1,2,1,1,4,1), GTR=c(1,2,3,4,5,6))
  for (ambiguity in c("missing", "likelihood")) {
    usable <- if(ambiguity == "missing") c("A","C","G","T") else strsplit("ACGTRYSWKMBDHV", "")[[1]]
    valid <- matrix(chars %in% usable, nrow=nrow(chars))
    for (deletion in c("pairwise", "complete")) {
      for (i in seq_len(nrow(chars)-1)) {
        for (j in (i+1):nrow(chars)) {
          keep <- if(deletion == "complete") colSums(valid)==nrow(chars) else valid[i,] & valid[j,]
          data <- phyDat(chars[c(i,j), keep, drop=FALSE], type="DNA")
          tree <- ape::read.tree(text="(a:0.05,b:0.05);")
          tree$tip.label <- rownames(chars)[c(i,j)]
          objective <- function(d) {
            tree$edge.length <- c(d/2,d/2)
            -pml(tree, data, bf=bf, Q=Q)$logLik
          }
          fitted <- optimize(objective, interval=c(1e-9,3), tol=1e-10)
          rows[[length(rows)+1]] <- data.frame(model=model,ambiguity=ambiguity,
             deletion=deletion,taxon1=rownames(chars)[i],taxon2=rownames(chars)[j],
             distance=fitted$minimum,log_likelihood=-fitted$objective,n_sites=sum(keep))
        }
      }
    }
  }
}
write.csv(do.call(rbind,rows),args[2],row.names=FALSE)
writeLines(c(as.character(packageVersion("phangorn")),as.character(packageVersion("ape"))),args[3])
