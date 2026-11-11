library(ape)
# Frequencies avoid the exact 50% boundary: DE is 2/3, CE is 1/3.
x <- c(rep('((a:1,b:1):2,(c:1,(d:1,e:1):1):2);', 4),
       rep('((a:1,b:1):2,(d:1,(c:1,e:1):1):2);', 2))
trees <- read.tree(text=x)
cat('ape_version\t', as.character(packageVersion('ape')), '\n', sep='')
for (p in c(0.5, 1)) {
  result <- consensus(trees, p=p, rooted=FALSE, check.labels=TRUE)
  cat(p, write.tree(result), sep='\t')
  cat('\n')
}
