# Pagel-model fitted-Q likelihoods and separately computed phytools joint ASR.
# Run from repository root. No equality of optimizer solutions is presumed:
# Python reevaluates the stored R Q exactly under the same joint root prior.
suppressPackageStartupMessages(library(phytools))
options(digits=17)
trees <- c(
 balanced='(((a:.2,b:.2):.3,(c:.2,d:.2):.3):.5,((e:.2,f:.2):.3,(g:.2,h:.2):.3):.5);',
 asymmetric='(((a:.1,b:.3):.2,c:.6):.3,(d:.2,e:.5):.1,(f:.1,(g:.3,h:.4):.2):.4);',
 polytomy='(a:.3,b:.6,c:.8,(d:.2,e:.4,f:.7,g:.1,h:.5):.2);')
cases <- list(); rates <- list(); posteriors <- list(); traits <- list()
for (shape in names(trees)) for (units in c(1,10)) for (root in c('uniform','nonuniform')) {
 tree <- ape::read.tree(text=trees[[shape]])
 tree$edge.length <- tree$edge.length * units
 x <- setNames(c(0,0,1,1,0,1,0,1),letters[1:8])
 y <- setNames(c(0,1,0,1,1,0,0,1),letters[1:8])
 prior <- if(root=='uniform')rep(.25,4) else c(.1,.2,.3,.4)
 fitted <- fitPagel(tree,x,y,method='fitMk',model='ARD',dep.var='xy',
                    pi=prior,min.q=.001/units,max.q=3/units,
                    logscale=TRUE,opt.method='optim',lik.func='pruning')
 for (model in c('independent','dependent')) {
  id <- paste(shape,units,root,model,sep='_')
  q <- fitted[[paste0(model,'.Q')]]
  joint <- setNames(factor(paste(x,y,sep='|'),levels=c('0|0','0|1','1|0','1|1')),names(x))
  fixed <- fitMk(tree,joint,fixedQ=q,pi=prior,lik.func='pruning')
  anc <- ancr(fixed,type='marginal',tips=FALSE,lik.func='pruning')$ace
  ll <- as.numeric(fitted[[paste0(model,'.logL')]])
  stopifnot(abs(as.numeric(logLik(fixed))-ll)<1e-8)
  cases[[length(cases)+1]] <- data.frame(case=id,newick=trees[[shape]],units=units,
      model=model,log_likelihood=ll,min_rate=.001/units,max_rate=3/units)
  for(i in 1:4)for(j in 1:4) rates[[length(rates)+1]] <- data.frame(
      case=id,from=i-1,to=j-1,rate=q[i,j],root_prior=prior[i])
  for(i in seq_along(x))traits[[length(traits)+1]] <- data.frame(
      case=id,tip=names(x)[i],X1=x[i],X2=y[i])
  descendant_tips <- function(node) {
    if(node<=length(tree$tip.label))return(tree$tip.label[node])
    unlist(lapply(tree$edge[tree$edge[,1]==node,2],descendant_tips))
  }
  for(i in seq_len(tree$Nnode))for(j in 1:4) posteriors[[length(posteriors)+1]] <- data.frame(
      case=id,node=paste(sort(descendant_tips(length(x)+i)),collapse='|'),
      compound_state=j-1,probability=anc[i,j])
 }
}
out <- 'validation/pcm_inference/fixtures'
write.csv(do.call(rbind,cases),file.path(out,'r_correlated_cases.csv'),row.names=FALSE)
write.csv(do.call(rbind,rates),file.path(out,'r_correlated_rates.csv'),row.names=FALSE)
write.csv(do.call(rbind,traits),file.path(out,'r_correlated_traits.csv'),row.names=FALSE)
write.csv(do.call(rbind,posteriors),file.path(out,'r_correlated_posteriors.csv'),row.names=FALSE)
packages <- c('phytools','ape','expm')
write.csv(data.frame(package=c('R',packages),version=c(as.character(getRversion()),
  sapply(packages,function(p)as.character(packageVersion(p))))),
  file.path(out,'r_correlated_versions.csv'),row.names=FALSE)
