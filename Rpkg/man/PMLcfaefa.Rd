\name{PMLcfaefa}
\alias{PMLcfaefa}
\title{Fit a PML CFA-EFA model through a compiled Julia library}
\usage{
PMLcfaefa(X, p = ncol(X), q, K, c = max(X),
  ics = matrix(1, nrow(X), 1), tol = 1e-6,
  maxit = 1000L, maxNumRestart = 20L, replix = 10L,
  fixthrehsolds = 0, L_str = FALSE,
  latentmeans = 1, parametr = FALSE, verbose = FALSE, fast = FALSE, seed = NULL,
  method = c("em", "direct"))
}
\arguments{
\item{X}{An \code{n x p} matrix of integer category responses, coded from 1 to \code{c}.}
\item{p}{The number of observed items. Must match \code{ncol(X)}.}
\item{q}{The number of CFA factors.}
\item{K}{The number of EFA factors.}
\item{c}{The number of ordinal response categories.}
\item{ics}{A numeric matrix of covariates. Supply an intercept column explicitly.}
\item{tol}{Convergence tolerance. For direct optimization this controls the approximate absolute objective change through the L-BFGS-B relative stopping rule.}
\item{maxit}{Maximum number of EM or direct optimizer iterations.}
\item{maxNumRestart}{Maximum number of restarts.}
\item{replix}{Number of initial value attempts.}
\item{fixthrehsolds}{Original Julia threshold mode (original spelling preserved).}
\item{L_str}{FALSE for the default CFA loading structure, or a numeric \code{p x q} matrix.}
\item{latentmeans}{Original Julia latent mean mode (0, 1, or 2).}
\item{parametr}{FALSE for the original random initialization, or a finite numeric vector in the original Julia parameter order. Custom initialization is supported for latentmeans=1 and fixthrehsolds=0 only. It bypasses random starts and runs EM once from the supplied vector, with no restarts. In this case replix and maxNumRestart do not control the fit.}
\item{verbose}{Logical. If TRUE, print the initialization attempt, start and end of preliminary E-steps and M-steps, optimizer evaluations and traces, elapsed times, and EM log-likelihood changes for each restart. For latentmeans=1 and fixthrehsolds=0, the initial observed composite log-likelihood is evaluated at EM iteration zero. FALSE by default.}
\item{fast}{Logical. If TRUE, cache the bivariate probabilities for each ordinal response pair in the M-step objective, preserving the original observation order and analytic gradient. Supported only when latentmeans=1 and fixthrehsolds=0. FALSE uses the original algorithm. The cached and original methods were compared from identical Julia starting parameters in an EM regression test.}
\item{seed}{NULL leaves the Julia random generator unchanged. A nonnegative integer up to .Machine$integer.max sets the Julia random seed immediately before the fit. This is separate from R's set.seed. With method='direct', this instead sets and restores R's random generator.}
\item{method}{\code{"em"} (default) calls the original compiled Julia EM algorithm. \code{"direct"} uses aggregated probabilities and an analytic gradient for direct L-BFGS-B optimization of the same pairwise objective. Supported for \code{latentmeans=1, fixthrehsolds=0, c>=4}; requires \pkg{pbivnorm}. Each of \code{replix} starts is a complete direct fit; additional batches are attempted only if no fit has optimizer convergence. Custom initialization is one attempt. The \code{fast} argument does not change the direct method, which always aggregates.}
}
\value{An object of class \code{pmlcfaefa_fit} with elements \code{raw},
\code{status_code}, \code{restart_count}, \code{n}, \code{p}, \code{q},
\code{K} and \code{c}. The \code{raw} element preserves the original Julia
numeric result; its parameter segmentation depends on model settings. For the direct method, the raw layout is identical for the supported model branch, with additional named fields for the actual logCL, optimizer convergence, maximum projected gradient, active numerical bounds and number of attempts. Optimizer convergence does not establish a global optimum.}
\description{Fits the PML CFA-EFA mixture using the original compiled Julia EM algorithm or an experimental direct R optimizer.}

