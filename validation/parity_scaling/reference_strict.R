library(phangorn)
base <- 'validation/parity_scaling'
inputs <- read.delim(file.path(base,'inputs.tsv'),check.names=FALSE)
rows <- list()
for(epsilon in c(1e-10,1e-12)) {
for(name in inputs$dataset) {
  dat <- read.phyDat(file.path(base,paste0(name,'.fasta')),format='fasta')
  tree <- read.tree(text=inputs$start[inputs$dataset==name][1])
  for(rep in 0:3) {
    setTimeLimit(elapsed=300,transient=TRUE)
    begin <- proc.time()[['elapsed']]
    initial <- pml(tree,dat,bf=c(.3,.2,.2,.3),Q=c(1,2,1,1,2,1),k=1,inv=0,rate=1)
    fit <- optim.pml(initial,model='HKY',optNni=TRUE,control=pml.control(epsilon=epsilon,maxit=100,trace=0,statefreq='estimated'))
    elapsed <- proc.time()[['elapsed']]-begin
    setTimeLimit(cpu=Inf,elapsed=Inf,transient=FALSE)
    if(rep>0) rows[[length(rows)+1]] <- data.frame(dataset=name,epsilon=epsilon,rep=rep,seconds=elapsed,
       score=as.numeric(logLik(fit)),tree=write.tree(fit$tree,digits=17),
       A=fit$bf[1],C=fit$bf[2],G=fit$bf[3],T=fit$bf[4],
       AC=fit$Q[1],AG=fit$Q[2],AT=fit$Q[3],CG=fit$Q[4],CT=fit$Q[5],GT=fit$Q[6])
    write.table(do.call(rbind,rows),file.path(base,'phangorn-strict.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
    print(c(name,rep,elapsed,as.numeric(logLik(fit))))
  }
}
}
writeLines(c(capture.output(sessionInfo()),capture.output(phangorn:::optimQuartet)),file.path(base,'R-session-strict.txt'))
