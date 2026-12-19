function (tree, data, bf = c(0.25, 0.25, 0.25, 0.25), trace = 0, 
    ...) 
{
    l <- length(bf)
    nenner <- 1/bf[l]
    lbf <- log(bf * nenner)
    lbf <- lbf[-l]
    fn <- function(lbf, tree, data, ...) {
        bf <- exp(c(lbf, 0))
        bf <- bf/sum(bf)
        pml.fit(tree, data, bf = bf, ...)
    }
    res <- optim(par = lbf, fn = fn, gr = NULL, method = "Nelder-Mead", 
        control = list(fnscale = -1, maxit = 500, trace = trace), 
        tree = tree, data = data, ...)
    bf <- exp(c(res[[1]], 0))
    bf <- bf/sum(bf)
    result <- list(bf = bf, loglik = res[[2]])
    result
}
