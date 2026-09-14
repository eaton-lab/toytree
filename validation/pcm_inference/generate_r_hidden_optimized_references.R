# Optimized-objective diagnostics, separate from fixed-Q/posterior fixtures.
# Six intentionally small, weakly identified binary hidden-ER examples.
# Equal bounds/root/data/constraints; optimizer starts and algorithms differ.
suppressPackageStartupMessages(library(corHMM))
options(digits=17)
folder <- 'validation/pcm_inference/fixtures'
cases <- read.csv(file.path(folder, 'r_hidden_cases.csv'))
rates <- read.csv(file.path(folder, 'r_hidden_rates.csv'))
traits <- read.csv(file.path(folder, 'r_hidden_traits.csv'))
cases <- cases[cases$nstates == 2 & cases$model == 'ER', ]
# Hidden-major order: (0,H1),(1,H1),(0,H2),(1,H2).
index <- matrix(0,4,4)
index[1,2] <- index[2,1] <- 1
index[3,4] <- index[4,3] <- 2
index[1,3] <- index[3,1] <- index[2,4] <- index[4,2] <- 3
order <- c(1,3,2,4)
results <- list()
for(i in seq_len(nrow(cases))) {
  row <- cases[i, ]
  tree <- read.tree(text=row$newick)
  tip <- traits[traits$case == row$case, ]
  rr <- rates[rates$case == row$case, ]
  joint <- rr$root_prior[rr$to == 0]
  joint <- joint[order] # observed-major to hidden-major (self-inverse here).
  set.seed(9500+i)
  begin <- proc.time()[['elapsed']]
  fit <- corHMM(tree,data.frame(species=tip$tip,state=tip$state+1),
      rate.cat=2,rate.mat=index,root.p=joint,node.states='none',
      collapse=FALSE,nstarts=10,n.cores=1,lower.bound=1e-5,upper.bound=10,
      opts=list(algorithm='NLOPT_LN_SBPLX',maxeval=100000,ftol_rel=1e-11))
  results[[i]] <- data.frame(case=row$case,log_likelihood=fit$loglik,
      observed_H1=fit$solution[1,2],observed_H2=fit$solution[3,4],
      hidden_rate=fit$solution[1,3],lower_bound=1e-5,upper_bound=10,
      nstarts=10,seed=9500+i,seconds=proc.time()[['elapsed']]-begin)
}
write.csv(do.call(rbind,results),file.path(folder,'r_hidden_optimized_cases.csv'),row.names=FALSE)
# corHMM 2.8 drops per-start nloptr status when selecting its best restart.
# Its finite returned objective must not be relabeled as verified convergence.

packages <- c('corHMM','ape','nloptr')
write.csv(data.frame(package=c('R',packages),version=c(as.character(getRversion()),
    sapply(packages,function(p) as.character(packageVersion(p))))),
    file.path(folder,'r_hidden_optimized_versions.csv'),row.names=FALSE)
