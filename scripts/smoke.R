library(PMLCFAEFA)
stopifnot(PMLR_status()$bundle_present)
cat("Compiled Julia bundle found.\n")
stopifnot(!any(grepl("pmlr_run_isolated", deparse(body(PMLcfaefa)), fixed = TRUE)))

set.seed(511)
n <- 120L
z <- rnorm(n)
X <- replicate(5, {
  as.integer(cut(z + rnorm(n, sd = 0.75),
                 breaks = c(-Inf, -0.8, 0, 0.8, Inf)))
})

cat("Testing an actual in-process native Julia model fit.\n")
fit <- PMLcfaefa(
  X, q = 1L, K = 1L, c = 4L,
  ics = matrix(1, n, 1),
  tol = 1e-2, maxit = 50L, maxNumRestart = 2L, replix = 2L,
  verbose = TRUE, fast = TRUE, seed = 511L
)
stopifnot(inherits(fit, "pmlcfaefa_fit"), length(fit$raw) > 10)
cat("Julia returned a model result to R.\n")

cat("Testing repeated random initialization with the same Julia seed.\n")
fit_repeat <- PMLcfaefa(
  X, q = 1L, K = 1L, c = 4L,
  ics = matrix(1, n, 1),
  tol = 1e-2, maxit = 50L, maxNumRestart = 2L, replix = 2L,
  verbose = FALSE, fast = TRUE, seed = 511L
)
stopifnot(isTRUE(all.equal(fit$raw, fit_repeat$raw, tolerance = 1e-8)))

cat("Testing explicit initialization without random starts.\n")
p <- ncol(X)
theta0 <- c(rep(-1.3, p), rep(0, p), rep(1.3, p), rep(1, p),
            rep(1.5, p), c(0.2, -0.3, 0.4, -0.2, 0.3),
            rep(1, p), 0.2, log(4))
fixed_a <- PMLcfaefa(
  X, q = 1L, K = 1L, c = 4L, parametr = theta0,
  maxit = 1L, seed = 1L, replix = 1L, fast = FALSE
)
fixed_b <- PMLcfaefa(
  X, q = 1L, K = 1L, c = 4L, parametr = theta0,
  maxit = 1L, seed = 2L, replix = 2L, fast = FALSE
)
stopifnot(length(fixed_a$raw) == length(theta0) + 4*n*choose(p, 2) + 3,
          fixed_a$restart_count == 0, fixed_b$restart_count == 0,
          all(is.finite(fixed_a$raw)),
          isTRUE(all.equal(fixed_a$raw, fixed_b$raw, tolerance = 1e-8)))
stopifnot(inherits(try(PMLcfaefa(X, q = 1L, K = 1L, c = 4L,
                               parametr = theta0[-1]), silent = TRUE), "try-error"))
cat("Initialization controls verified.\n")

if (requireNamespace("pbivnorm",quietly=TRUE)) {
  cat("Checking native raw parameters against direct pairwise evaluation.\n")
  problem <- PMLCFAEFA:::.pml_direct_problem(X,1L,1L,4L,matrix(1,n,1),FALSE)
  for (native in list(fit,fixed_a)) {
    raw <- native$raw
    theta <- raw[seq_len(problem$npar)]
    v <- problem$encode(theta)
    actual <- problem$eval(v,details=TRUE)
    pl <- array(raw[problem$npar+seq_len(2*n*problem$M)],c(n,2L,problem$M))
    ll <- sum(log(apply(pl,c(1,3),sum)))
    stopifnot(isTRUE(all.equal(-actual$value,ll,tolerance=1e-7)))
  }
}

