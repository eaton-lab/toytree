args <- commandArgs(trailingOnly=TRUE)
suppressPackageStartupMessages(library(phangorn))
input <- read.csv(args[1], stringsAsFactors=FALSE)
chars <- do.call(rbind, strsplit(input$sequence,"")); rownames(chars)<-input$taxon
data <- phyDat(chars,type="DNA")
tree <- ape::read.tree(text="((a:.15,b:.25):.15,c:.3,d:.2);")
rows <- list()
for (alpha in c(.1,.2,.5,1,2,10)) {
 p <- pml(tree,data,k=4,shape=alpha,model="JC")
 f <- optim.pml(p,optGamma=FALSE,optEdge=TRUE,optNni=FALSE,control=pml.control(epsilon=1e-12,maxit=2000,trace=0))
 rows[[length(rows)+1]] <- data.frame(alpha=alpha,log_likelihood=f$logLik,newick=ape::write.tree(f$tree,digits=15))
}
write.csv(do.call(rbind,rows),args[2],row.names=FALSE)
writeLines(c(R.version.string,paste("phangorn",packageVersion("phangorn")),paste("ape",packageVersion("ape"))),args[3])
