\name{PMLcfaefa}
\alias{PMLcfaefa}
\title{Fit a PML CFA-EFA model through a compiled Julia library}
\usage{
PMLcfaefa(X, p = ncol(X), q, K, c = max(X),
  ics = matrix(1, nrow(X), 1), tol = 1e-6,
  maxit = 1000L, maxNumRestart = 20L, replix = 10L,
  fixthrehsolds = 0, L_str = FALSE,
  latentmeans = 1, parametr = FALSE, verbose = FALSE, fast = FALSE, seed = NULL,
  fast_gradient = FALSE, fast_estep = FALSE)
}
\arguments{
\item{X}{An \code{n x p} matrix of integer category responses, coded from 1 to \code{c}.}
\item{p}{The number of observed items. Must match \code{ncol(X)}.}
\item{q}{The number of CFA factors.}
\item{K}{The number of EFA factors.}
\item{c}{The number of ordinal response categories.}
\item{ics}{A numeric matrix of covariates. Supply an intercept column explicitly.}
\item{tol}{Convergence tolerance.}
\item{maxit}{Maximum number of EM iterations.}
\item{maxNumRestart}{Maximum number of restarts.}
\item{replix}{Number of initial value attempts.}
\item{fixthrehsolds}{Original Julia threshold mode (original spelling preserved).}
\item{L_str}{FALSE for the default CFA loading structure, or a numeric \code{p x q} matrix.}
\item{latentmeans}{Original Julia latent mean mode (0, 1, or 2).}
\item{parametr}{FALSE for the original random initialization, or a finite numeric vector in the original Julia parameter order. Custom initialization is supported for latentmeans=1 and fixthrehsolds=0 only. It bypasses random starts and runs EM once from the supplied vector, with no restarts. In this case replix and maxNumRestart do not control the fit.}
\item{verbose}{Logical. If TRUE, print the initialization attempt, start and end of preliminary E-steps and M-steps, optimizer evaluations and traces, elapsed times, and EM log-likelihood changes for each restart. For latentmeans=1 and fixthrehsolds=0, the initial observed composite log-likelihood is evaluated at EM iteration zero. FALSE by default.}
\item{fast}{Logical. If TRUE, cache the bivariate probabilities for each ordinal response pair in the M-step objective, preserving the original observation order. The gradient is unchanged unless fast_gradient is enabled. Supported only when latentmeans=1 and fixthrehsolds=0. FALSE disables objective caching. The cached and original methods were compared from identical Julia starting parameters in an EM regression test.}
\item{fast_gradient}{Logical. Cache unweighted bivariate probabilities, PDF/CDF terms and bivariate densities in the analytic M-step gradient, retaining individual weights and summation order. FALSE by default. Supported only when latentmeans=1 and fixthrehsolds=0.}
\item{fast_estep}{Logical. Cache unweighted ordinal pair probabilities in the E-step while preserving individual mixing probabilities. FALSE by default. Supported only when latentmeans=1 and fixthrehsolds=0.}
\item{seed}{NULL leaves the Julia random generator unchanged. A nonnegative integer up to .Machine$integer.max sets the Julia random seed immediately before the fit. This is separate from R's set.seed.}
}
\value{An object of class \code{pmlcfaefa_fit} with elements \code{raw},
\code{status_code}, \code{restart_count}, \code{n}, \code{p}, \code{q},
\code{K} and \code{c}. The \code{raw} element preserves the original Julia
numeric result; its parameter segmentation depends on model settings.}
\description{Calls the Julia PMLcfaefa algorithm from R through a compiled library created with PackageCompiler.}
