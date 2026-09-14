# Fixed-R/A mvMORPH references, with explicit deterministic-root conventions.
# No optimized-covariance or statistical-superiority claim follows from these.
# OU root=FALSE profiles the common optimum/root; root=TRUE below fixes BOTH
# root and optimum via llik(root.mle=FALSE). It does not profile a second root.
# Known error is diagonal VARIANCE, in R's trait-major vector order.
suppressPackageStartupMessages(library(mvMORPH))
options(digits=17)
trees <- c(
 balanced='((a:0.4,b:0.4):0.6,((c:0.2,d:0.2):0.3,(e:0.3,f:0.3):0.2):0.5);',
 asymmetric='((a:0.2,b:0.4):0.5,(c:0.3,d:0.7):0.2,e:1.1,f:0.8);',
 polytomy='(a:0.7,b:0.4,(c:0.3,d:0.5,e:0.7,f:0.6):0.2);')
rows <- list()
ancestors <- list()
y <- matrix(c(.1,-.3,1.2,.7,-.4,1.4, -.5,.2,.7,1.1,-.2,.4),6,2,
            dimnames=list(letters[1:6],c('length','mass')))
root_known <- c(.3,-.2)
optimum_known <- c(.6,.1)
for (shape in names(trees)) for (units in c(1,10)) for (noisy in c(FALSE,TRUE)) {
 for (process in c('BM','OU_scalar','OU_diagonal')) for (fixed_root in c(FALSE,TRUE)) {
  phy <- ape::read.tree(text=trees[[shape]])
  phy$edge.length <- phy$edge.length * units
  diffusion <- matrix(c(1.2,.35,.35,.8),2,2)/units
  alpha <- if(process=='BM') c(0,0) else if(process=='OU_scalar') c(.4,.4)/units else c(.2,.9)/units
  error <- if(noisy) matrix(seq(.01,.12,length.out=12),6,2) else NULL
  if(process=='BM') {
   object <- suppressMessages(mvBM(phy,y,error=error,model='BM1',
     param=list(sigma=diffusion,smean=TRUE,trend=FALSE),method='inverse',
     scale.height=FALSE,optimization='fixed',echo=FALSE))
   parameters <- get('starting',environment(object$llik))
  } else {
   # Pass ordered numeric diagonal coefficients: matrix input is converted via
   # eigenvalues by startParam and can silently permute trait-specific rates.
   object <- suppressMessages(mvOU(phy,y,error=error,model='OU1',
     param=list(sigma=diffusion,alpha=alpha,decomp='diagonal',vcv='fixedRoot',root=fixed_root),
     method='inverse',scale.height=FALSE,optimization='fixed',echo=FALSE))
   env <- environment(object$llik)
   parameters <- c(get('alpha',env),get('sigma',env))
   stopifnot(isTRUE(all.equal(unname(object$alpha),diag(alpha),tolerance=1e-13)))
  }
  stopifnot(isTRUE(all.equal(unname(object$sigma),diffusion,tolerance=1e-13)))
  if(fixed_root) {
   means <- if(process=='BM') matrix(root_known,1,2) else rbind(root_known,optimum_known)
   loglik <- object$llik(c(parameters,as.numeric(means)),root.mle=FALSE)
   root <- root_known
   optimum <- if(process=='BM') c(NA,NA) else optimum_known
  } else {
   evaluated <- object$llik(parameters,theta=TRUE)
   loglik <- evaluated$logl
   means <- matrix(evaluated$theta,1,2)
   root <- as.numeric(means)
   optimum <- if(process=='BM') c(NA,NA) else root
  }
  object$theta <- means
  reconstructed <- estim(phy,y,object,error=error,asr=TRUE)
  case <- paste(shape,units,noisy,process,fixed_root,sep='_')
  rows[[length(rows)+1]] <- data.frame(case=case,newick=trees[[shape]],units=units,
    process=process,error=noisy,fixed_root=fixed_root,R11=diffusion[1,1],R12=diffusion[1,2],R22=diffusion[2,2],
    alpha1=alpha[1],alpha2=alpha[2],root1=root[1],root2=root[2],
    optimum1=optimum[1],optimum2=optimum[2],log_likelihood=as.numeric(loglik))
  for(node in as.integer(rownames(reconstructed$estimates))) {
   clade <- paste(sort(ape::extract.clade(phy,node)$tip.label),collapse='|')
   r <- as.character(node)
   ancestors[[length(ancestors)+1]] <- data.frame(case=case,clade=clade,
      mean1=reconstructed$estimates[r,1],mean2=reconstructed$estimates[r,2],
      var1=reconstructed$var[r,1],var2=reconstructed$var[r,2])
  }
 }
}
output <- 'validation/pcm_inference/fixtures'
write.csv(do.call(rbind,rows),file.path(output,'r_multivariate_cases.csv'),row.names=FALSE)
write.csv(do.call(rbind,ancestors),file.path(output,'r_multivariate_ancestors.csv'),row.names=FALSE)
packages <- c('mvMORPH','ape')
write.csv(data.frame(package=c('R',packages),version=c(as.character(getRversion()),
 sapply(packages,function(p)as.character(packageVersion(p))))),
 file.path(output,'r_multivariate_versions.csv'),row.names=FALSE)
cat(length(rows),'cases and',length(ancestors),'ancestral rows written\n')
