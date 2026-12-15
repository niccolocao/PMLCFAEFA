library(PMLCFAEFA)
stopifnot(packageVersion("PMLCFAEFA") == "0.1.8")
set.seed(511)
n <- 60L
p <- 5L
z <- rnorm(n)
X <- replicate(p, as.integer(cut(z + rnorm(n, sd = 0.75),
                                 breaks = c(-Inf, -0.8, 0, 0.8, Inf))))
theta <- c(rep(-1.3,p), rep(0,p), rep(1.3,p), rep(1,p), rep(1.5,p),
           c(0.2,-0.3,0.4,-0.2,0.3), rep(1,p), 0.2)
options <- expand.grid(fast = c(FALSE,TRUE), fast_gradient = c(FALSE,TRUE),
                       fast_estep = c(FALSE,TRUE))
for (covariates in c(FALSE,TRUE)) {
  ics <- if (covariates) cbind(1, rnorm(n), rbinom(n,1,0.5)) else matrix(1,n,1)
  theta0 <- c(theta, if (covariates) c(log(4),0.4,-0.5) else log(4))
  fit <- function(flags, maxit = 3L, tol = 1e-2) {
    PMLcfaefa(X, q = 1L, K = 1L, c = 4L, ics = ics, parametr = theta0,
              seed = 123L, tol = tol, maxit = maxit,
              fast = flags$fast, fast_gradient = flags$fast_gradient,
              fast_estep = flags$fast_estep)$raw
  }
  reference <- fit(options[1,])
  stopifnot(all(is.finite(reference)))
  for (i in seq_len(nrow(options))) {
    stopifnot(identical(reference,fit(options[i,])))
  }
  stopifnot(identical(reference,fit(options[1,])))
  if (covariates) {
    time_slow <- system.time(reference <- fit(options[1,], 300L, 0.1))[["elapsed"]]
    stopifnot(tail(reference,3)[2] == 1)
    time_fast <- system.time(accelerated <- fit(options[nrow(options),],300L,0.1))[["elapsed"]]
    stopifnot(identical(reference,accelerated))
    cat("Converged EM benchmark, seconds: slow=",time_slow,
        " all caches=",time_fast," speedup=",time_slow/time_fast,"\n")
  }
  cat("Exact R checks passed, mixing covariates:",covariates,"\n")
}
stopifnot(inherits(try(PMLcfaefa(X,q=1,K=1,fast_gradient=NA),silent=TRUE),"try-error"),
          inherits(try(PMLcfaefa(X,q=1,K=1,fast_estep=TRUE,latentmeans=0),silent=TRUE),"try-error"))
