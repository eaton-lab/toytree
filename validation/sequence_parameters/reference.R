# Fixed topology; common transition exchangeability, optional base frequencies.
args <- commandArgs(trailingOnly=TRUE)
suppressPackageStartupMessages(library(phangorn))
input <- read.csv(args[1], stringsAsFactors=FALSE)
chars <- do.call(rbind, strsplit(input$sequence, "")); rownames(chars) <- input$taxon
data <- phyDat(chars, type="DNA")
tree <- ape::read.tree(text="((a:.1,b:.2):.15,c:.3,d:.2);")
rows <- list()
for (mode in c("K80", "HKY85_kappa", "HKY85_frequencies", "HKY85_joint")) {
 bf <- if (mode=="HKY85_kappa") c(.35,.15,.2,.3) else rep(.25,4)
 p <- pml(tree,data,bf=bf,Q=c(1,2,1,1,2,1))
 f <- optim.pml(p,optEdge=TRUE,optBf=mode %in% c("HKY85_frequencies","HKY85_joint"),
                optQ=mode!="HKY85_frequencies",subs=c(0,1,0,0,1,0),optNni=FALSE,
                control=pml.control(epsilon=1e-12,maxit=2000,trace=0,statefreq="estimated"))
 rows[[length(rows)+1]] <- data.frame(mode=mode,log_likelihood=f$logLik,
     kappa=f$Q[2]/f$Q[1],A=f$bf[1],C=f$bf[2],G=f$bf[3],T=f$bf[4],
     newick=ape::write.tree(f$tree,digits=15))
}
write.csv(do.call(rbind,rows),args[2],row.names=FALSE)
writeLines(c(R.version.string,paste("phangorn",packageVersion("phangorn")),paste("ape",packageVersion("ape"))),args[3])
