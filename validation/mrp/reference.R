# Independent fixed-tree scores over the complete six-taxon unrooted space.
library(phangorn)
args <- commandArgs(trailingOnly=TRUE)
x <- as.matrix(read.csv(args[1], row.names=1, check.names=FALSE, colClasses='character'))
dat <- phyDat(x, type='USER', levels=c('0','1'))
trees <- allTrees(nrow(x), rooted=FALSE, tip.label=rownames(x))
write.tree(trees, file=args[2])
write.table(data.frame(score=parsimony(trees, dat)), file=args[3], row.names=FALSE, sep=',')
cat(as.character(packageVersion('phangorn')))
