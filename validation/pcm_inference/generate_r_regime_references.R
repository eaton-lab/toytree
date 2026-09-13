# Fixed diffusion/alpha, GLS-profiled means under matching whole child-edge regimes.
# OUwie 3.0.2: shift.point=1 puts the shift at the START of the incoming edge.
# root.station=FALSE gives zero root variance; OUM get.root.theta=FALSE ties
# root mean to its regime optimum. BM internally approximates alpha with 1e-10.
# A numeric root with explicit theta fails in OUwie.fixed's invert algorithm
# (non-conformable W/theta after dropping theta0); we do not claim that comparison.
suppressPackageStartupMessages(library(OUwie))
options(digits=17)
trees <- c(
 balanced='((a:0.4,b:0.4)1:0.6,((c:0.2,d:0.2)2:0.3,(e:0.3,f:0.3)1:0.2)2:0.5)1;',
 asymmetric='((a:0.2,b:0.4)1:0.5,(c:0.3,d:0.7)2:0.2,e:1.1,f:0.8)1;',
 polytomy='(a:0.7,b:0.4,(c:0.3,d:0.5,e:0.7,f:0.6)2:0.2)1;')
rows <- list()
for (shape in names(trees)) for (units in c(1,10)) for (error in c(FALSE,TRUE)) {
 for (process in c('BM','OU')) for (alpha0 in if(process=='BM') 0 else c(.1,.7,2)) {
  phy <- ape::read.tree(text=trees[[shape]])
  phy$edge.length <- phy$edge.length * units
  dat <- data.frame(species=letters[1:6],regime=c(1,2,1,2,1,2),
                    x=c(.1,-.3,1.2,.7,-.4,1.4),se=if(error) seq(.05,.2,length.out=6) else 0)
  alpha <- alpha0/units
  sigma <- if(process=='BM') c(.5,1.2)/units else c(.8,.8)/units
  fit <- OUwie.fixed(phy,dat,model=if(process=='BM') 'BMS' else 'OUM',
    root.station=FALSE,get.root.theta=FALSE,root.age=max(ape::node.depth.edgelength(phy)),
    scaleHeight=FALSE,shift.point=1,alpha=alpha,sigma.sq=sigma,
    theta=NULL,tip.fog=if(error) 'known' else 'none',
    check.identify=FALSE,algorithm='invert',quiet=TRUE)
  theta <- fit$theta[,1]
  rows[[length(rows)+1]] <- data.frame(
    case=paste(shape,units,error,process,alpha0,sep='_'),newick=trees[[shape]],
    units=units,process=process,error=error,alpha=alpha,sigma2_1=sigma[1],sigma2_2=sigma[2],
    log_likelihood=as.numeric(fit$loglik),mean_1=theta[1],
    mean_2=if(process=='OU')theta[2] else NA)
 }
}
out <- 'validation/pcm_inference/fixtures'
write.csv(do.call(rbind,rows),file.path(out,'r_regime_cases.csv'),row.names=FALSE)
packages <- c('OUwie','ape','nloptr','GenSA')
write.csv(data.frame(package=c('R',packages),version=c(as.character(getRversion()),
  sapply(packages,function(p)as.character(packageVersion(p))))),
  file.path(out,'r_regime_versions.csv'),row.names=FALSE)
