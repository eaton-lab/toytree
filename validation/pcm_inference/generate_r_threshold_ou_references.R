# Independent OU Gaussian laws and conditional category probabilities.
# Deterministic mvtnorm Miwa integration, repeated at two resolutions.
suppressPackageStartupMessages(library(ape))
suppressPackageStartupMessages(library(mvtnorm))
options(digits=17)
folder <- 'validation/pcm_inference/fixtures'
cases <- list(
 list(name='ou_star_prior',newick='(a:.2,b:.7,c:1.4);',cuts=0,alpha=.8,
      optima=c(A=.4),mean=.3,sd=1.2,states=c(a=0,b=1,c=1),regimes=NULL),
 list(name='ou_ordered_fixed',newick='((a:.3,b:.5):.4,c:1.2);',cuts=c(0,.8),alpha=1.4,
      optima=c(A=.2),mean=.2,sd=0,states=c(a=0,b=1,c=2),regimes=NULL),
 list(name='ou_regime_prior',newick='((a:.4,b:.8,c:.6):.3,d:1.5);',cuts=c(0,1.1),alpha=.7,
      optima=c(A=-.3,B=.9),mean=0,sd=1.1,states=c(a=2,c=1,d=0),regimes=c(b='B',c='B',d='B')),
 list(name='ou_regime_optimum',newick='((a:.3,b:.8):.4,(c:.5,d:.7):.6);',cuts=c(0,.9),alpha=2,
      optima=c(A=.4,B=-.5),mean=.4,sd=0,states=c(a=0,b=1,c=2,d=1),regimes=c(c='B',d='B','c|d'='B'))
)
configs <- list(); traits <- list(); posterior <- list(); quantiles <- list()
for(case in cases) {
 tree <- reorder.phylo(read.tree(text=case$newick),'cladewise')
 ntips <- length(tree$tip.label); nnodes <- ntips+tree$Nnode
 labels <- character(nnodes); labels[seq_len(ntips)] <- tree$tip.label
 descendants <- function(n) {
   if(n <= ntips) return(tree$tip.label[n])
   unlist(lapply(tree$edge[tree$edge[,1]==n,2],descendants))
 }
 for(n in (ntips+1):nnodes) labels[n] <- paste(sort(descendants(n)),collapse='|')
 regimes <- rep('A',nnodes)
 if(!is.null(case$regimes)) regimes[match(names(case$regimes),labels)] <- case$regimes
 root <- setdiff(tree$edge[,1],tree$edge[,2])[1]
 means <- numeric(nnodes); covariance <- matrix(0,nnodes,nnodes)
 means[root] <- case$mean; covariance[root,root] <- case$sd^2
 visited <- root
 for(e in seq_len(nrow(tree$edge))) {
   p <- tree$edge[e,1]; n <- tree$edge[e,2]; t <- tree$edge.length[e]
   a <- exp(-case$alpha*t)
   means[n] <- a*means[p]+(1-a)*case$optima[regimes[n]]
   covariance[n,visited] <- a*covariance[p,visited]
   covariance[visited,n] <- covariance[n,visited]
   covariance[n,n] <- a*a*covariance[p,p]+(1-exp(-2*case$alpha*t))/(2*case$alpha)
   visited <- c(visited,n)
 }
 observed <- rep(-1,nnodes); observed[match(names(case$states),labels)] <- case$states
 bounds <- c(-Inf,case$cuts,Inf)
 rectangle <- function(extra=NULL,lo=-Inf,hi=Inf,steps=1024L) {
   lower <- rep(-Inf,nnodes); upper <- rep(Inf,nnodes)
   for(n in which(observed>=0)) {
     lower[n] <- bounds[observed[n]+1]; upper[n] <- bounds[observed[n]+2]
   }
   if(!is.null(extra)) {
     lower[extra] <- max(lower[extra],lo); upper[extra] <- min(upper[extra],hi)
   }
   if(any(lower>=upper)) return(0)
   active <- which(is.finite(lower)|is.finite(upper))
   fixed <- active[diag(covariance)[active]==0]
   if(any(means[fixed]<lower[fixed]|means[fixed]>=upper[fixed])) return(0)
   active <- setdiff(active,fixed)
   if(!length(active)) return(1)
   withCallingHandlers(as.numeric(pmvnorm(lower[active],upper[active],
     mean=means[active],sigma=covariance[active,active,drop=FALSE],algorithm=Miwa(steps=steps))),
     warning=function(w) {
       if(identical(conditionMessage(w),'Approximating +/-Inf by +/-1000')) invokeRestart('muffleWarning')
     })
 }
 evidence <- rectangle(); evidence512 <- rectangle(steps=512L)
 configs[[case$name]] <- data.frame(case=case$name,newick=case$newick,alpha=case$alpha,
   thresholds=paste(case$cuts,collapse=';'),root_mean=case$mean,root_sd=case$sd,
   optimum_A=case$optima['A'],optimum_B=if('B'%in%names(case$optima)) case$optima['B'] else NA,
   probability=evidence,miwa512_probability=evidence512)
 traits[[case$name]] <- data.frame(case=case$name,node=labels,state=observed,regime=regimes,
                                  mean=means,variance=diag(covariance))
 for(n in seq_len(nnodes)) for(s in 0:length(case$cuts)) {
   posterior[[length(posterior)+1]] <- data.frame(case=case$name,node=labels[n],state=s,
     posterior=rectangle(n,bounds[s+1],bounds[s+2])/evidence,
     miwa512_posterior=rectangle(n,bounds[s+1],bounds[s+2],512L)/evidence512)
 }
 for(n in (ntips+1):nnodes) if(covariance[n,n]>0) for(q in c(.1,.5,.9)) {
   quantile <- uniroot(function(x) rectangle(n,hi=x)/evidence-q,
                       means[n]+c(-10,10)*sqrt(covariance[n,n]),tol=1e-9)$root
   quantiles[[length(quantiles)+1]] <- data.frame(case=case$name,node=labels[n],q=q,
        value=quantile,cdf512=rectangle(n,hi=quantile,steps=512L)/evidence512)
 }
}
write.csv(do.call(rbind,configs),file.path(folder,'r_threshold_ou_cases.csv'),row.names=FALSE)
write.csv(do.call(rbind,traits),file.path(folder,'r_threshold_ou_traits.csv'),row.names=FALSE)
write.csv(do.call(rbind,posterior),file.path(folder,'r_threshold_ou_posteriors.csv'),row.names=FALSE)
write.csv(do.call(rbind,quantiles),file.path(folder,'r_threshold_ou_quantiles.csv'),row.names=FALSE)
packages <- c('ape','mvtnorm')
write.csv(data.frame(package=c('R',packages),version=c(as.character(getRversion()),
 sapply(packages,function(p) as.character(packageVersion(p))))),
 file.path(folder,'r_threshold_ou_versions.csv'),row.names=FALSE)
