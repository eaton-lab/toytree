args <- commandArgs(trailingOnly=TRUE)
suppressPackageStartupMessages(library(phangorn))
input <- read.csv(args[1], stringsAsFactors=FALSE)
chars <- do.call(rbind, strsplit(input$sequence, "")); rownames(chars) <- input$taxon
data <- phyDat(chars, type="DNA")
tree <- ape::read.tree(args[2])
p <- pml(tree,data,k=4,shape=1,bf=rep(.25,4),Q=rep(1,6))
f <- optim.pml(p,model="GTR",optBf=TRUE,optQ=TRUE,optGamma=TRUE,
 optEdge=TRUE,optNni=FALSE,control=pml.control(epsilon=1e-10,maxit=2000,trace=0,statefreq="estimated"))
write.csv(data.frame(log_likelihood=f$logLik,alpha=f$shape,
 bf=paste(f$bf,collapse=";"),rates=paste(f$Q,collapse=";"),
 newick=ape::write.tree(f$tree,digits=15)),args[3],row.names=FALSE)
writeLines(c(R.version.string,paste("phangorn",packageVersion("phangorn")),
 paste("ape",packageVersion("ape"))),args[4])
