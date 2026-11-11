# Fixed-tree evaluation first; independent HKY NNI searches second.
library(phangorn)
set.seed(20261011)
base <- 'validation/empirical_search'
inputs <- read.delim(file.path(base,'reference_inputs.tsv'),check.names=FALSE)
results <- list()
for (i in seq_len(nrow(inputs))) {
  row <- inputs[i,]
  dat <- read.phyDat(file.path(base,paste0(row$dataset,'.fasta')),format='fasta')
  tree <- read.tree(text=row$tree)
  bf <- as.numeric(row[c('A','C','G','T')])
  Q <- as.numeric(row[c('AC','AG','AT','CG','CT','GT')])
  fit <- pml(tree,dat,bf=bf,Q=Q,k=1,inv=0,rate=1)
  results[[i]] <- data.frame(id=row$id,log_likelihood=as.numeric(logLik(fit)))
}
write.table(do.call(rbind,results),file.path(base,'fixed_reference.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
searches <- list()
for (name in unique(inputs$dataset)) {
  row <- inputs[inputs$dataset==name & inputs$start=='distance' & inputs$budget=='large',][1,]
  dat <- read.phyDat(file.path(base,paste0(name,'.fasta')),format='fasta')
  tree <- read.tree(text=row$start_tree)
  fit <- pml(tree,dat,bf=c(.3,.2,.2,.3),Q=c(1,2,1,1,2,1),k=1,inv=0,rate=1)
  begin <- proc.time()[['elapsed']]
  fit <- optim.pml(fit,model='HKY',optNni=TRUE,control=pml.control(epsilon=1e-8,maxit=100,trace=0))
  searches[[name]] <- data.frame(dataset=name,log_likelihood=as.numeric(logLik(fit)),seconds=proc.time()[['elapsed']]-begin,
     tree=write.tree(fit$tree,digits=17), A=fit$bf[1],C=fit$bf[2],G=fit$bf[3],T=fit$bf[4],
     AC=fit$Q[1],AG=fit$Q[2],AT=fit$Q[3],CG=fit$Q[4],CT=fit$Q[5],GT=fit$Q[6])
}
write.table(do.call(rbind,searches),file.path(base,'search_reference.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
writeLines(c(capture.output(sessionInfo()),capture.output(pml.control(epsilon=1e-8,maxit=100,trace=0))),file.path(base,'R_session.txt'))
