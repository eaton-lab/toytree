args <- commandArgs(trailingOnly=TRUE)
suppressPackageStartupMessages(library(phangorn))
input <- read.csv(args[1], stringsAsFactors=FALSE)
chars <- do.call(rbind, strsplit(input$sequence, "")); rownames(chars) <- input$taxon
data <- phyDat(chars, type="DNA")
tree <- ape::read.tree(text="((a:.15,b:.25):.15,c:.3,d:.2);")
rows <- list()
for (alpha in c(.1,.5,1,10,100)) {
 for (k in c(1,2,4,8)) {
  rows[[length(rows)+1]] <- data.frame(alpha=alpha,k=k,category=seq_len(k),rate=discrete.gamma(alpha,k))
 }
}
write.csv(do.call(rbind,rows),args[2],row.names=FALSE)
p <- pml(tree,data,k=4,shape=.5,model="JC")
f <- optim.pml(p,optGamma=TRUE,optEdge=TRUE,optNni=FALSE,control=pml.control(epsilon=1e-12,maxit=2000,trace=0))
write.csv(data.frame(initial_log_likelihood=p$logLik,log_likelihood=f$logLik,alpha=f$shape,newick=ape::write.tree(f$tree,digits=15)),args[3],row.names=FALSE)
writeLines(c(R.version.string,paste("phangorn",packageVersion("phangorn")),paste("ape",packageVersion("ape"))),args[4])
