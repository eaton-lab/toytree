# Known-cut ordered BM probabilities from independent Gaussian rectangles.
# mvtnorm::Miwa uses deterministic numerical integration, not an MCMC fit.
# This does not claim matched ancThresh prior or estimator conventions.
suppressPackageStartupMessages(library(ape))
suppressPackageStartupMessages(library(mvtnorm))
options(digits=17)
folder <- 'validation/pcm_inference/fixtures'
cases <- list(
  list(name='star_binary',newick='(a:.2,b:.7,c:1.4);',cuts=0,mean=.3,sd=1.2,
       states=c(a=0,b=1,c=1)),
  list(name='asymmetric_ordered',newick='((a:.3,b:.5):.4,c:1.2);',cuts=c(0,.8),mean=.2,sd=1.3,
       states=c(a=0,b=1,c=2)),
  list(name='internal_missing',newick='((a:.4,b:.8,c:.6):.3,d:1.5);',cuts=c(0,1.1),mean=0,sd=2,
       states=c(a=2,c=1,d=0,'a|b|c'=1)),
  list(name='nonultrametric_fixed',newick='((a:.3,b:.8):.4,(c:.5,d:.7):.6);',
       cuts=c(0,.9),mean=.4,sd=0,states=c(a=0,b=1,c=2,d=1)),
  list(name='zero_contraction',newick='((a:0,b:.5):0,c:1.2);',cuts=c(0,.8),mean=.2,sd=1.3,
       states=c(a=1,b=2)),
  list(name='fixed_root_boundary',newick='(a:0,b:.5,c:.8);',cuts=c(0,1),mean=0,sd=0,
       states=c(a=1,b=0,c=2))
)
configs <- list(); traits <- list(); posterior <- list()
for(case in cases) {
  tree <- read.tree(text=case$newick)
  ntips <- length(tree$tip.label); nnodes <- ntips+tree$Nnode
  path <- matrix(0,nnodes,nrow(tree$edge))
  for(node in seq_len(nnodes)) {
    cursor <- node
    while(cursor %in% tree$edge[,2]) {
      edge <- match(cursor,tree$edge[,2]);path[node,edge] <- 1
      cursor <- tree$edge[edge,1]
    }
  }
  covariance <- (path * matrix(tree$edge.length,nnodes,nrow(tree$edge),byrow=TRUE)) %*% t(path) + case$sd^2
  names <- character(nnodes)
  names[seq_len(ntips)] <- tree$tip.label
  for(node in (ntips+1):nnodes) {
    below <- which(vapply(seq_len(ntips),function(tip) all(path[node,] <= path[tip,]),logical(1)))
    names[node] <- paste(sort(tree$tip.label[below]),collapse='|')
  }
  observed <- rep(-1,nnodes);observed[match(names(case$states),names)] <- case$states
  bounds <- c(-Inf,case$cuts,Inf)
  rectangle <- function(extra_node=NULL,extra_state=NULL,steps=1024L) {
    lower <- rep(-Inf,nnodes);upper <- rep(Inf,nnodes)
    for(node in which(observed >= 0)) {
      lower[node] <- bounds[observed[node]+1];upper[node] <- bounds[observed[node]+2]
    }
    if(!is.null(extra_node)) {
      lower[extra_node] <- max(lower[extra_node],bounds[extra_state+1])
      upper[extra_node] <- min(upper[extra_node],bounds[extra_state+2])
    }
    if(any(lower >= upper)) return(0)
    # Contract duplicate Gaussian variables and handle deterministic roots.
    active <- which(is.finite(lower) | is.finite(upper));keep <- integer()
    for(node in active) {
      if(covariance[node,node] == 0) {
        if(case$mean < lower[node] || case$mean >= upper[node]) return(0)
        next
      }
      duplicate <- keep[vapply(keep,function(k) all(covariance[node,] == covariance[k,]),logical(1))]
      if(length(duplicate)) {
        k <- duplicate[1];lower[k] <- max(lower[k],lower[node]);upper[k] <- min(upper[k],upper[node])
        if(lower[k] >= upper[k]) return(0)
      } else keep <- c(keep,node)
    }
    if(!length(keep)) return(1)
    # Miwa approximates infinite bounds by +/-1000 standardized units, recorded
    # with each case. Gaussian tail mass there is below double precision.
    withCallingHandlers(
      as.numeric(pmvnorm(lower[keep],upper[keep],mean=rep(case$mean,length(keep)),
                        sigma=covariance[keep,keep,drop=FALSE],algorithm=Miwa(steps=steps))),
      warning=function(w) {
        if(identical(conditionMessage(w),'Approximating +/-Inf by +/-1000'))
          invokeRestart('muffleWarning')
      })
  }
  evidence <- rectangle()
  evidence512 <- rectangle(steps=512L)
  configs[[case$name]] <- data.frame(case=case$name,newick=case$newick,
      thresholds=paste(case$cuts,collapse=';'),root_mean=case$mean,root_sd=case$sd,
      probability=evidence,miwa512_probability=evidence512,miwa_steps=1024,miwa_infinite_bound=1000)
  traits[[case$name]] <- data.frame(case=case$name,node=names,state=observed)
  rows <- list()
  for(node in seq_len(nnodes)) for(state in 0:length(case$cuts)) {
    rows[[length(rows)+1]] <- data.frame(case=case$name,node=names[node],state=state,
        posterior=rectangle(node,state)/evidence,
        miwa512_posterior=rectangle(node,state,512L)/evidence512)
  }
  posterior[[case$name]] <- do.call(rbind,rows)
}
write.csv(do.call(rbind,configs),file.path(folder,'r_threshold_cases.csv'),row.names=FALSE)
write.csv(do.call(rbind,traits),file.path(folder,'r_threshold_traits.csv'),row.names=FALSE)
write.csv(do.call(rbind,posterior),file.path(folder,'r_threshold_posteriors.csv'),row.names=FALSE)
packages <- c('ape','mvtnorm')
write.csv(data.frame(package=c('R',packages),version=c(as.character(getRversion()),
    sapply(packages,function(p) as.character(packageVersion(p))))),
    file.path(folder,'r_threshold_versions.csv'),row.names=FALSE)
