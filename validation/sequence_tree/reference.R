# Fixed parameters; only edge lengths are optimized by phangorn.
args <- commandArgs(trailingOnly=TRUE)
suppressPackageStartupMessages(library(phangorn))
input <- read.csv(args[1],stringsAsFactors=FALSE)
chars <- do.call(rbind,strsplit(input$sequence,""));rownames(chars)<-input$taxon
chars[chars %in% c("?",".","-")] <- "n"
data <- phyDat(chars,type="DNA")
tree <- ape::read.tree(text="((a:0.1,b:0.2):0.15,c:0.3,d:0.2);")
rows <- list()
for (model in c("JC69","K80","F81","HKY85","TN93","GTR")) {
 bf <- if(model %in% c("JC69","K80")) rep(.25,4) else c(.4,.1,.2,.3)
 Q <- switch(model,JC69=rep(1,6),K80=c(1,3,1,1,3,1),F81=rep(1,6),HKY85=c(1,3,1,1,3,1),TN93=c(1,2,1,1,4,1),GTR=c(1,2,3,4,5,6))
 p <- pml(tree,data,bf=bf,Q=Q)
 f <- optim.pml(p,optEdge=TRUE,optBf=FALSE,optQ=FALSE,optNni=FALSE,control=pml.control(epsilon=1e-10,maxit=1000,trace=0))
 rows[[length(rows)+1]] <- data.frame(model=model,log_likelihood=p$logLik,fitted_log_likelihood=f$logLik,fitted_newick=ape::write.tree(f$tree,digits=15))
}
write.csv(do.call(rbind,rows),args[2],row.names=FALSE)
writeLines(c(as.character(packageVersion("phangorn")),as.character(packageVersion("ape"))),args[3])
