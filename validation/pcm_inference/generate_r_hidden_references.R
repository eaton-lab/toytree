# Fixed-parameter corHMM likelihoods and compound-state node marginals.
# Run from repository root with corHMM and dependencies on R_LIBS.
suppressPackageStartupMessages(library(corHMM))
options(digits=17)
out <- 'validation/pcm_inference/fixtures'
# corHMM 2.8 ancRECON drops matrix dimensions on a root-only star.
# Use a polytomy with two internal nodes; star checks remain independently analytic.
trees <- c(balanced='((a:0.3,b:0.3):0.4,(c:0.3,d:0.3):0.4);',
           asymmetric='((a:0.1,b:0.6):0.2,(c:0.4,d:0.2):0.5);',
           polytomy='(a:0.2,b:0.4,(c:0.7,d:0.9):0.2);')
case_rows <- list(); rate_rows <- list(); prob_rows <- list(); tip_rows <- list()
append_row <- function(rows, row) { rows[[length(rows)+1]] <- row; rows }
for (shape in names(trees)) for (k in c(2,3)) for (model in c('ER','SYM','ARD')) {
 for (root_kind in c('uniform','nonuniform')) {
  id <- paste(shape,k,model,root_kind,sep='_')
  tree <- read.tree(text=trees[[shape]])
  # Independent R construction in corHMM's hidden-major order.
  q <- matrix(0,2*k,2*k)
  for(h in 1:2) for(i in 1:k) for(j in 1:k) if(i!=j) {
   rate <- switch(model,ER=.2*h,SYM=.1*(i+j)*h,ARD=(.1*i+.25*j)*h)
   q[(h-1)*k+i,(h-1)*k+j] <- rate
  }
  for(i in 1:k) {q[i,k+i] <- .3; q[k+i,i] <- if(model=='ARD') .1 else .3}
  index <- matrix(0,2*k,2*k)
  # Each positive entry gets an explicit parameter; all are held fixed.
  index[q>0] <- seq_len(sum(q>0)); p <- q[q>0]
  prior <- if(root_kind=='uniform') rep(1/(2*k),2*k) else seq_len(2*k)/sum(seq_len(2*k))
  x <- if(k==2) c(1,2,1,2) else c(1,2,3,1)
  data <- data.frame(species=c('a','b','c','d'),state=x)
  fit <- corHMM(tree,data,rate.cat=2,rate.mat=index,p=p,root.p=prior,
                node.states='marginal',get.tip.states=TRUE,collapse=FALSE)
  # Reorder to ToyTree observed-major order, preserving matrix direction.
  order <- as.vector(rbind(seq_len(k),k+seq_len(k)))
  case_rows <- append_row(case_rows,data.frame(case=id,newick=trees[[shape]],
      nstates=k,model=model,hidden_model=if(model=='ARD') 'ARD' else 'SYM',
      log_likelihood=fit$loglik))
  for(i in seq_len(2*k)) for(j in seq_len(2*k)) {
   rate_rows <- append_row(rate_rows,data.frame(case=id,from=i-1,to=j-1,
      rate=q[order[i],order[j]],root_prior=prior[order[i]]))
  }
  for(i in seq_along(x)) tip_rows <- append_row(tip_rows,
      data.frame(case=id,tip=data$species[i],state=x[i]-1))
  desc_tips <- function(node) {
   if(node<=length(tree$tip.label)) return(tree$tip.label[node])
   children <- tree$edge[tree$edge[,1]==node,2]
   unlist(lapply(children,desc_tips))
  }
  # CorHMM returns internal nodes in ape's Ntip+1..Ntip+Nnode order.
  for(i in seq_len(tree$Nnode)) {
   node_key <- paste(sort(desc_tips(length(x)+i)),collapse='|')
   for(j in seq_len(2*k)) prob_rows <- append_row(prob_rows,
      data.frame(case=id,node=node_key,compound_state=j-1,probability=fit$states[i,order[j]]))
  }
 }
}
write.csv(do.call(rbind,case_rows),file.path(out,'r_hidden_cases.csv'),row.names=FALSE)
write.csv(do.call(rbind,rate_rows),file.path(out,'r_hidden_rates.csv'),row.names=FALSE)
write.csv(do.call(rbind,prob_rows),file.path(out,'r_hidden_posteriors.csv'),row.names=FALSE)
write.csv(do.call(rbind,tip_rows),file.path(out,'r_hidden_traits.csv'),row.names=FALSE)
packages <- c('corHMM','ape','nloptr','GenSA','Rmpfr')
write.csv(data.frame(package=c('R',packages),version=c(as.character(getRversion()),
  sapply(packages,function(p) as.character(packageVersion(p))))),
  file.path(out,'r_hidden_versions.csv'),row.names=FALSE)
