# Run from repository root: Rscript validation/pcm_inference/generate_r_references.R
# Store numeric reference values and exact external versions without jsonlite.
suppressPackageStartupMessages(library(ape))
suppressPackageStartupMessages(library(phytools))
suppressPackageStartupMessages(library(geiger))
set.seed(20260912)
options(digits=17)
out <- 'validation/pcm_inference/fixtures'
versions <- data.frame(package=c('R','ape','phytools','geiger'),
                      version=c(as.character(getRversion()),sapply(c('ape','phytools','geiger'),function(p) as.character(packageVersion(p)))))
write.csv(versions,file.path(out,'r_versions.csv'),row.names=FALSE)
trees <- c(balanced='((a:1,b:1):1,(c:1,d:1):1);',
           asymmetric='((a:1,b:2):1,(c:1,d:3):2);')
y <- c(a=.2,b=.3,c=2,d=-1)
se <- c(a=.1,b=.2,c=.3,d=.4)
rows <- list()
add <- function(tree,method,stat,value) {
 rows[[length(rows)+1]] <<- data.frame(tree=tree,method=method,stat=stat,value=as.numeric(value))
}
for (name in names(trees)) {
 t <- read.tree(text=trees[[name]])
 contrasts <- pic(y,t,var.contrasts=TRUE)
 # Compare sorted squared contrasts: R and ToyTree number/order nodes differently.
 for (i in seq_len(nrow(contrasts))) add(name,'ape_pic',paste0('squared_',i),sort(contrasts[,1]^2)[i])
 add(name,'phytools_K','K',phylosig(t,y,method='K'))
 Kse <- phylosig(t,y,method='K',se=se)
 add(name,'phytools_K_se','K',Kse$K)
 add(name,'phytools_K_se','sig2',Kse$sig2)
 add(name,'phytools_K_se','logL',Kse$logL)
 lam <- phylosig(t,y,method='lambda',niter=25)
 lame <- phylosig(t,y,method='lambda',se=se,niter=25)
 # Fixed parameter likelihood avoids conflating optimizer bounds/tolerances.
 for (v in c(0,.7,1)) {
  add(name,'phytools_lambda',paste0('logL_',v),lam$lik(v))
  add(name,'phytools_lambda_se',paste0('logL_',v),lame$lik(v,sig2=.7))
 }
 for (model in c('BM','OU','EB')) {
  fit <- suppressWarnings(fitContinuous(t,y,model=model,control=list(niter=2)))
  pars <- switch(model,BM=c(sigsq=.7,z0=.3),OU=c(alpha=.4,sigsq=.7,z0=.3),EB=c(a=-.2,sigsq=.7,z0=.3))
  add(name,paste0('geiger_',model),'fixed_root_logL',fit$lik(pars,root='given'))
 }
}
write.csv(do.call(rbind,rows),file.path(out,'r_reference_values.csv'),row.names=FALSE)
write.csv(data.frame(name=names(trees),newick=unname(trees)),file.path(out,'r_trees.csv'),row.names=FALSE)
write.csv(data.frame(tip=names(y),y=y,se=se),file.path(out,'r_traits.csv'),row.names=FALSE)
