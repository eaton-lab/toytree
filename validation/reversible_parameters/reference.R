args <- commandArgs(trailingOnly=TRUE)
suppressPackageStartupMessages(library(phangorn))
input <- read.csv(args[1], stringsAsFactors=FALSE)
chars <- do.call(rbind,strsplit(input$sequence,"")); rownames(chars)<-input$taxon
data <- phyDat(chars,type="DNA")
tree <- ape::read.tree(text="(((a:.1,b:.15):.08,c:.2):.12,d:.25,(e:.12,f:.18):.1);")
rows <- list()
for (mode in c("F81","TN93","GTR","GTR_gamma")) {
 isgamma <- mode=="GTR_gamma"
 Q <- if(mode=="TN93") c(1,2,1,1,2,1) else rep(1,6)
 p <- pml(tree,data,bf=rep(.25,4),Q=Q,k=if(isgamma) 4 else 1,shape=1)
 subs <- if(mode=="F81") rep(0,6) else if(mode=="TN93") c(0,1,0,0,2,0) else 0:5
 f <- optim.pml(p,optEdge=TRUE,optBf=TRUE,optQ=mode!="F81",subs=subs,optGamma=isgamma,optNni=FALSE,
                control=pml.control(epsilon=1e-12,maxit=3000,trace=0,statefreq="estimated"))
 # Independently polish the same phangorn likelihood jointly. optim.pml's
 # alternating updates stop slightly short on this alignment; retain that score.
 native_score <- f$logLik
 nr <- if(mode=="F81") 0 else if(mode=="TN93") 2 else 5
 rstart <- if(nr==0) numeric(0) else if(nr==2) log(f$Q[c(2,5)]/f$Q[1]) else log(f$Q[1:5]/f$Q[6])
 ne <- length(f$tree$edge.length)
 start <- c(log(f$tree$edge.length),rstart,log(f$bf[1:3]/f$bf[4]),if(isgamma) log(f$shape) else numeric(0))
 evaluate <- function(v, full=FALSE) {
  tt <- f$tree; tt$edge.length <- exp(v[seq_len(ne)])
  offset <- ne
  rates <- if(nr==0) rep(1,6) else if(nr==2) c(1,exp(v[offset+1]),1,1,exp(v[offset+2]),1) else c(exp(v[offset+seq_len(5)]),1)
  offset <- offset+nr
  pi <- exp(c(v[offset+1:3],0)); pi <- pi/sum(pi)
  shape <- if(isgamma) exp(v[length(v)]) else 1
  obj <- pml(tt,data,bf=pi,Q=rates,k=if(isgamma) 4 else 1,shape=shape)
  if(full) obj else -obj$logLik/ncol(chars)
 }
 polished <- optim(start,evaluate,method="BFGS",control=list(reltol=1e-14,ndeps=rep(1e-5,length(start)),maxit=2000))
 stopifnot(polished$convergence==0)
 f <- evaluate(polished$par,TRUE)
 row <- data.frame(mode=mode,native_log_likelihood=native_score,polish_convergence=polished$convergence,log_likelihood=f$logLik,alpha=if(isgamma) f$shape else NA,
     A=f$bf[1],C=f$bf[2],G=f$bf[3],T=f$bf[4],newick=ape::write.tree(f$tree,digits=15))
 for(i in seq_len(6)) row[[paste0("r_",c("AC","AG","AT","CG","CT","GT")[i])]] <- f$Q[i]/f$Q[6]
 rows[[length(rows)+1]]<-row
}
write.csv(do.call(rbind,rows),args[2],row.names=FALSE)
writeLines(c(R.version.string,paste("phangorn",packageVersion("phangorn")),paste("ape",packageVersion("ape"))),args[3])
