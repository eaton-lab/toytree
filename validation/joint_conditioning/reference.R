# Independent R timing. Public pml includes setup; ToyTree kernel timings do not.
library(phangorn)
base <- 'validation/empirical_search'
out <- 'validation/joint_conditioning'
inputs <- read.delim('validation/compiled_likelihood/results/reference-inputs.tsv', check.names=FALSE)
rows <- list()
for (name in c('woodmouse', 'laurasiatherian')) {
  row <- inputs[inputs$dataset==name,][1,]
  dat <- read.phyDat(file.path(base,paste0(name,'.fasta')),format='fasta')
  tree <- read.tree(text=row$start_tree)
  fit <- pml(tree,dat,bf=c(.3,.2,.2,.3),Q=c(1,2,1,1,2,1),k=1,inv=0,rate=1)
  for (rep in 0:3) {
    begin <- proc.time()[['elapsed']]
    for (i in 1:100) {
      evaluated <- pml(tree,dat,bf=c(.3,.2,.2,.3),Q=c(1,2,1,1,2,1),k=1,inv=0,rate=1)
    }
    fixed <- (proc.time()[['elapsed']]-begin)/100
    begin <- proc.time()[['elapsed']]
    searched <- optim.pml(fit,model='HKY',optNni=TRUE,control=pml.control(epsilon=1e-8,maxit=100,trace=0,statefreq="estimated"))
    elapsed <- proc.time()[['elapsed']]-begin
    if(rep>0) rows[[length(rows)+1]] <- data.frame(dataset=name,rep=rep,pml_seconds=fixed,
       search_seconds=elapsed,initial_score=as.numeric(logLik(evaluated)),final_score=as.numeric(logLik(searched)), tree=write.tree(searched$tree,digits=17),
       A=searched$bf[1], C=searched$bf[2], G=searched$bf[3], T=searched$bf[4],
       AC=searched$Q[1], AG=searched$Q[2], AT=searched$Q[3], CG=searched$Q[4],
       CT=searched$Q[5], GT=searched$Q[6])
  }
}
write.table(do.call(rbind,rows),file.path(out,'phangorn-estimated.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
writeLines(c(capture.output(sessionInfo()), capture.output(phangorn:::pml.fit)),file.path(out,'R-session-and-evaluator.txt'))
