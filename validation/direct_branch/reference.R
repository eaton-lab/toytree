library(phangorn)
base <- 'validation/direct_branch'
rows <- list()
for (size in c(30,100,300)) {
 dat <- read.phyDat(file.path(base,'inputs',paste0(size,'.fasta')),format='fasta')
 tree <- read.tree(file.path(base,'inputs',paste0(size,'.nwk')))
 initial <- pml(tree,dat,bf=c(.3,.2,.2,.3),Q=c(1,3,1,1,3,1),k=1,inv=0,rate=1)
 for (rep in 0:3) {
  begin <- proc.time()[['elapsed']]
  fitted <- optim.pml(initial,optEdge=TRUE,optNni=FALSE,optBf=FALSE,optQ=FALSE,
                      control=pml.control(epsilon=1e-8,maxit=100,trace=0))
  elapsed <- proc.time()[['elapsed']]-begin
  stopifnot(max(abs(fitted$bf-c(.3,.2,.2,.3))) < 1e-14)
  stopifnot(max(abs(fitted$Q-c(1,3,1,1,3,1))) < 1e-14)
  if(rep>0) rows[[length(rows)+1]] <- data.frame(size=size,rep=rep,seconds=elapsed,
           score=as.numeric(logLik(fitted)),tree=write.tree(fitted$tree,digits=17))
 }
}
write.table(do.call(rbind,rows),file.path(base,'phangorn.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
writeLines(capture.output(sessionInfo()),file.path(base,'R-session.txt'))
