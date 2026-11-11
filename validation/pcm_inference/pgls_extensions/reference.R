# Independent fixed-kernel multivariate ML regression using base R only.
args <- commandArgs(trailingOnly=TRUE)
X <- as.matrix(read.csv(args[1], check.names=FALSE))
Y <- as.matrix(read.csv(args[2], check.names=FALSE))
C <- as.matrix(read.csv(args[3], check.names=FALSE))
WX <- forwardsolve(t(chol(C)), X)
WY <- forwardsolve(t(chol(C)), Y)
B <- qr.coef(qr(WX), WY)
R <- WY - WX %*% B
Sigma <- crossprod(R) / nrow(Y)
ll <- -0.5 * (length(Y) * log(2 * pi) +
              ncol(Y) * as.numeric(determinant(C, logarithm=TRUE)$modulus) +
              nrow(Y) * as.numeric(determinant(Sigma, logarithm=TRUE)$modulus) +
              sum(diag(solve(Sigma, crossprod(R)))))
options(digits=17)
cat(c(as.vector(B), as.vector(Sigma), ll), sep="\n")
