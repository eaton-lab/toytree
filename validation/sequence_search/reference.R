args <- commandArgs(trailingOnly=TRUE)
suppressPackageStartupMessages(library(phangorn))
input <- read.csv(args[1],stringsAsFactors=FALSE)
chars <- do.call(rbind,strsplit(input$sequence,"")); rownames(chars) <- input$taxon
data <- phyDat(chars,type="DNA")
trees <- ape::read.tree(args[2])
result <- lapply(seq_along(trees),function(i) {
  fit <- pml(trees[[i]],data,bf=c(.3,.2,.2,.3),Q=c(1,3,1,1,3,1))
  fit <- optim.pml(fit,optEdge=TRUE,optNni=FALSE,optQ=FALSE,optBf=FALSE,
                   control=pml.control(epsilon=1e-12,maxit=1000,trace=0))
  data.frame(index=i-1,log_likelihood=as.numeric(logLik(fit)),tree=ape::write.tree(fit$tree))
})
write.csv(do.call(rbind,result),args[3],row.names=FALSE)
writeLines(c(R.version.string,paste("phangorn",packageVersion("phangorn")),
             paste("ape",packageVersion("ape"))),args[4])
