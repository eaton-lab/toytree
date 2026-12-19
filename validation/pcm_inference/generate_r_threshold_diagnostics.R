# Independent reference diagnostics; no ToyTree calculations are imported.
# Run from repository root with R's posterior package installed.
suppressPackageStartupMessages(library(posterior))
options(digits=17)
set.seed(942701)
folder <- 'validation/pcm_inference/fixtures'
n <- 128
m <- 4
ar <- function(rho) {
  x <- matrix(rnorm(n*m), n, m)
  for(i in 2:n) x[i,] <- rho*x[i-1,] + sqrt(1-rho^2)*x[i,]
  x
}
iid <- matrix(rnorm(n*m),n,m)
cases <- list(
  iid=iid,
  positive_ar=ar(.85),
  negative_ar=ar(-.8),
  shifted=sweep(iid,2,c(-2,-.5,.5,2),'+'),
  unequal_scale=sweep(iid,2,c(.1,.4,2,5),'*'),
  trend=iid+seq(-2,2,length.out=n),
  heavy_tail=matrix(rt(n*m,df=2),n,m),
  tied=matrix(rbinom(n*m,3,.3),n,m),
  odd=matrix(rnorm(129*m),129,m),
  constant=matrix(1,n,m),
  constant_chains=matrix(rep(c(-2,-1,1,2),each=n),n,m),
  short=iid[1:7,],
  rare=matrix(c(1,rep(0,n*m-1)),n,m)
)
draws <- list()
results <- list()
for(name in names(cases)) {
  x <- cases[[name]]
  draws[[name]] <- data.frame(case=name,chain=rep(seq_len(ncol(x))-1,each=nrow(x)),
      draw=rep(seq_len(nrow(x))-1,ncol(x)),value=sprintf("%.17g",as.vector(x)))
  results[[name]] <- data.frame(case=name,rhat=rhat(x),ess_bulk=ess_bulk(x),
      ess_tail=ess_tail(x),ess_mean=ess_mean(x),mcse_mean=mcse_mean(x))
}
write.csv(do.call(rbind,draws),file.path(folder,'r_threshold_diagnostic_draws.csv'),row.names=FALSE)
write.csv(do.call(rbind,results),file.path(folder,'r_threshold_diagnostics.csv'),row.names=FALSE)
write.csv(data.frame(package=c('R','posterior'),
    version=c(as.character(getRversion()),as.character(packageVersion('posterior')))),
    file.path(folder,'r_threshold_diagnostic_versions.csv'),row.names=FALSE)
