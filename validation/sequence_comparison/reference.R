args <- commandArgs(trailingOnly=TRUE)
suppressPackageStartupMessages(library(phangorn))
input <- read.csv(args[1],stringsAsFactors=FALSE)
chars <- do.call(rbind,strsplit(input$sequence,"")); rownames(chars) <- input$taxon
data <- phyDat(chars,type="DNA")
tree <- ape::read.tree(text="((a:.1,b:.15):.08,c:.2,d:.18);")
res <- modelTest(data,tree=tree,model=c("JC","K80","F81","HKY","TrN","GTR"),
                 G=TRUE,I=FALSE,k=4,
                 control=pml.control(epsilon=1e-12,maxit=1000,trace=0,statefreq="estimated"))
write.csv(as.data.frame(res),args[2],row.names=FALSE)
writeLines(c(R.version.string,paste("phangorn",packageVersion("phangorn")),
             paste("ape",packageVersion("ape"))),args[3])
