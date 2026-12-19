# Independent fixed-covariance GLS ANOVA references. Run from repository root.
suppressPackageStartupMessages(library(ape))
suppressPackageStartupMessages(library(nlme))
options(digits=17)
out <- 'validation/pcm_inference/fixtures'
trees <- c(
 balanced='(((a:1,b:1):1,(c:1,d:1):1):1,((e:1,f:1):1,(g:1,h:1):1):1);',
 non_ultrametric='(((a:1,b:2):1,(c:2,d:1):2):1,((e:2,f:1):1,(g:1,h:3):1):1);',
 polytomy='((a:1,b:1,c:1,d:1):1,e:2,f:2,g:2,h:2);')
data <- data.frame(tip=letters[1:8],y=c(.2,1.4,-.8,.6,1.1,-.4,2,-.3),
                   group=factor(c('A','B','C','A','B','C','A','B')),
                   x=c(.1,1.2,-.4,2.1,.8,-.2,.5,-1))
rows <- list()
add <- function(tree,lambda,term,stat,value) {
 rows[[length(rows)+1]] <<- data.frame(tree=tree,lambda=lambda,term=term,stat=stat,value=as.numeric(value))
}
for (name in names(trees)) {
 tree <- read.tree(text=trees[[name]])
 V <- vcv(tree)[data$tip,data$tip]
 V <- V/max(diag(V))
 for (lambda in c(0,.6,1)) {
  C <- lambda*V+(1-lambda)*diag(diag(V))
  corr <- cov2cor(C)
  d <- transform(data,variance=diag(C))
  fit_model <- function(formula, estimation='ML') gls(formula,data=d,method=estimation,
     correlation=corSymm(value=corr[lower.tri(corr)],fixed=TRUE),weights=varFixed(~variance))
  full <- fit_model(y~group+x)
  # Fixed covariance: REML gives the residual-df scale used by the exact F test.
  # ML fits below are used only for likelihood ratios. Avoid version-dependent
  # adjustSigma behavior on gls objects fitted by ML.
  tab <- anova(fit_model(y~group+x, 'REML'),type='marginal',adjustSigma=FALSE)
  for (term in c('group','x')) {
   reduced <- fit_model(if (term=='group') y~x else y~group)
   add(name,lambda,term,'F',tab[term,'F-value'])
   add(name,lambda,term,'pvalue',tab[term,'p-value'])
   add(name,lambda,term,'df',tab[term,'numDF'])
   add(name,lambda,term,'LR',2*(logLik(full)-logLik(reduced)))
  }
 }
}
write.csv(do.call(rbind,rows),file.path(out,'r_anova_values.csv'),row.names=FALSE)
write.csv(data,file.path(out,'r_anova_traits.csv'),row.names=FALSE)
write.csv(data.frame(name=names(trees),newick=unname(trees)),file.path(out,'r_anova_trees.csv'),row.names=FALSE)
write.csv(data.frame(package=c('R','ape','nlme'),version=c(as.character(getRversion()),
 as.character(packageVersion('ape')),as.character(packageVersion('nlme')))),
 file.path(out,'r_anova_versions.csv'),row.names=FALSE)
