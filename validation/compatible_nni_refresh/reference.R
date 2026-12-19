library(phangorn)
base <- 'validation/empirical_search'
out <- 'validation/compatible_nni_refresh'
inputs <- read.delim('validation/compiled_likelihood/results/reference-inputs.tsv',check.names=FALSE)
rows <- list()
for(name in c('woodmouse','laurasiatherian')) {
  dat <- read.phyDat(file.path(base,paste0(name,'.fasta')),format='fasta')
  tree <- read.tree(text=inputs$start_tree[inputs$dataset==name][1])
  for(rep in 0:3) {
    begin <- proc.time()[['elapsed']]
    initial <- pml(tree,dat,bf=c(.3,.2,.2,.3),Q=c(1,2,1,1,2,1),k=1,inv=0,rate=1)
    fit <- optim.pml(initial,model='HKY',optNni=TRUE,control=pml.control(epsilon=1e-8,maxit=100,trace=0,statefreq='estimated'))
    elapsed <- proc.time()[['elapsed']]-begin
    if(rep>0) rows[[length(rows)+1]] <- data.frame(dataset=name,rep=rep,seconds=elapsed,
       score=as.numeric(logLik(fit)),tree=write.tree(fit$tree,digits=17),
       A=fit$bf[1],C=fit$bf[2],G=fit$bf[3],T=fit$bf[4],
       AC=fit$Q[1],AG=fit$Q[2],AT=fit$Q[3],CG=fit$Q[4],CT=fit$Q[5],GT=fit$Q[6])
  }
}
write.table(do.call(rbind,rows),file.path(out,'phangorn.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
# Separate diagnostic run: these counters are NOT used for reported timings.
ns <- asNamespace('phangorn')
functions <- c('pml.fit','pml.fit4','pml.quartet','optimQuartet','optimEdge','optimQ','optimBf')
work <- new.env()
for(n in functions) {
  tracer <- substitute({work[[NAME]] <- work[[NAME]] + 1L},list(NAME=n))
  invisible(capture.output(trace(n,tracer=tracer,where=ns,print=FALSE)))
}
workrows <- list()
for(name in c('woodmouse','laurasiatherian')) {
  for(n in functions) work[[n]] <- 0L
  dat <- read.phyDat(file.path(base,paste0(name,'.fasta')),format='fasta')
  tree <- read.tree(text=inputs$start_tree[inputs$dataset==name][1])
  initial <- pml(tree,dat,bf=c(.3,.2,.2,.3),Q=c(1,2,1,1,2,1),k=1,inv=0,rate=1)
  fit <- optim.pml(initial,model='HKY',optNni=TRUE,control=pml.control(epsilon=1e-8,maxit=100,trace=0,statefreq='estimated'))
  for(n in functions) workrows[[length(workrows)+1]] <- data.frame(dataset=name,routine=n,calls=work[[n]])
}
for(n in functions) invisible(capture.output(untrace(n,where=ns)))
write.table(do.call(rbind,workrows),file.path(out,'phangorn-work.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
writeLines(c(capture.output(sessionInfo()),capture.output(phangorn:::optimQuartet),capture.output(phangorn:::pml.nni)),file.path(out,'R-session-and-strategy.txt'))
