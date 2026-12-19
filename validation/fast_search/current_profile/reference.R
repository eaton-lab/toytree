library(phangorn)
timings <- new.env()
ns <- asNamespace('phangorn')
wrap <- function(name, original) {
 force(name); force(original)
 function(...) {
   begin <- proc.time()[['elapsed']]
   on.exit({
     elapsed <- proc.time()[['elapsed']] - begin
     previous <- timings[[name]]
     if(is.null(previous)) previous <- c(0,0)
     timings[[name]] <- previous + c(1, elapsed)
   })
   original(...)
 }
}
for(name in c('optimQuartet','pml.quartet','pml.nni','pml.fit','optEdge','optBf','optQ','optGamma')) {
 if(exists(name, ns, inherits=FALSE)) {
  original <- get(name,ns)
  if(is.function(original)) {
   unlockBinding(name,ns); assign(name,wrap(name,original),ns); lockBinding(name,ns)
  }
 }
}
args <- commandArgs(trailingOnly=TRUE)
case <- read.delim(args[1],check.names=FALSE)
dat <- read.phyDat(case$fasta,format='fasta')
tree <- read.tree(text=case$start)
bf <- c(.3,.2,.15,.35)
Q <- if(case$model=='HKY85') c(1,3,1,1,3,1) else c(1,3,2,.7,4,1)
alpha <- if(case$model=='HKY85') 1 else .7
k <- if(case$model=='HKY85') 1 else 4
cat('READY\n'); flush.console()
begin <- proc.time()[['elapsed']]
fit <- pml(tree,dat,bf=bf,Q=Q,k=k,shape=alpha,inv=0,rate=1)
fit <- optim.pml(fit,model=if(case$model=='HKY85') 'HKY' else 'GTR',optNni=TRUE,optGamma=k>1,
    control=pml.control(epsilon=1e-8,maxit=100,trace=0,statefreq='estimated'))
elapsed <- proc.time()[['elapsed']]-begin
row <- data.frame(dataset=case$dataset,mode='phangorn',seconds=elapsed,score=as.numeric(logLik(fit)),
    tree=write.tree(fit$tree,digits=17),A=fit$bf[1],C=fit$bf[2],G=fit$bf[3],T=fit$bf[4],
    AC=fit$Q[1],AG=fit$Q[2],AT=fit$Q[3],CG=fit$Q[4],CT=fit$Q[5],GT=fit$Q[6],
    alpha=if(k>1) fit$shape else NA,phangorn=as.character(packageVersion('phangorn')))
write.table(row,args[2],sep='\t',row.names=FALSE,quote=FALSE)

phases <- do.call(rbind, lapply(ls(timings), function(name) {
 values <- timings[[name]]
 data.frame(phase=name,calls=values[1],inclusive_seconds=values[2])
}))
write.csv(phases,paste0(args[2],'.phases.csv'),row.names=FALSE)
