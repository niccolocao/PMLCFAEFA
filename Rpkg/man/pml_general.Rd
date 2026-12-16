\name{pml_fit}
\alias{pml_fit}
\alias{pml_model}
\alias{pml_class}
\title{General ordinal mixture CFA-EFA by pairwise maximum likelihood}
\usage{
pml_class(Lambda, Phi, Psi, Tau, kappa = NULL, nu = NULL,
          labels = list(), start = list())
pml_model(classes, beta = NULL, beta_labels = NULL, beta_start = NULL)
pml_fit(X, model, ics = matrix(1, nrow(X), 1L),
        categories = NULL, missing = c("pairwise", "listwise"),
        tol = 1e-9, maxit = 1000L, inner_maxit = 1000L,
        gtol = NULL, nstarts = 1L, start = NULL, seed = NULL,
        verbose = FALSE, fast = TRUE, fast_gradient = TRUE,
        fast_estep = TRUE, inference = TRUE, level = .95,
        max_id_rows = 50000L)
}
\arguments{
\item{Lambda}{Item by factor loading matrix. The CFA matrix has at most one nonzero or free loading per row.}
\item{Phi}{Symmetric factor covariance matrix.}
\item{Psi}{Symmetric residual covariance matrix, allowing correlated residuals.}
\item{Tau}{Threshold matrix for equally many categories or a list of item-specific threshold vectors.}
\item{kappa}{Factor means; default zero.}
\item{nu}{Item intercepts; default zero.}
\item{labels}{Named list of matching character matrices or vectors. The same label imposes equality, also across classes.}
\item{start}{For pml_class, a list of natural-scale starting matrices/vectors. For pml_fit, an optional numeric vector on the internal optimization scale.}
\item{classes}{List of two pml_class objects named CFA and EFA.}
\item{beta}{Mixing regression coefficients, with finite fixed values and NA free values; defaults to free coefficients.}
\item{beta_labels}{Optional equality labels for beta.}
\item{beta_start}{Optional natural-scale initial beta.}
\item{X}{Numeric or integer response matrix, coded from 1, with NA for missing responses.}
\item{model}{A pml_model object.}
\item{ics}{Complete numeric mixing design, including an intercept if desired.}
\item{categories}{Integer category count for each item; inferred from observed maxima if omitted.}
\item{missing}{Available pairs or complete cases.}
\item{tol}{Relative EM observed composite log-likelihood tolerance, defined as the absolute change divided by the maximum of one and the absolute previous value. The final M-step must also converge.}
\item{maxit}{Maximum number of EM iterations.}
\item{inner_maxit}{Maximum BFGS iterations per M-step.}
\item{gtol}{Optional BFGS absolute gradient tolerance override; NULL uses the Optim default. All other BFGS tolerances use Optim defaults.}
\item{nstarts}{Number of starting points.}
\item{seed}{Julia random seed or NULL.}
\item{verbose}{Print EM diagnostics.}
\item{fast, fast_gradient, fast_estep}{Independent caches for the objective, gradient and E-step.}
\item{inference}{Compute observed individual scores and robust inference.}
\item{level}{Confidence interval level.}
\item{max_id_rows}{Maximum rows in the local identification Jacobian.}
}
\details{
Finite matrix entries are fixed; NA entries are free. Positive variances and
ordered thresholds use exponential charts. Fully free covariance correlations
use a normalized Cholesky chart. Other covariance patterns are preserved
exactly using natural covariance entries with positive-definiteness checks.
The BFGS optimizer uses no box or time limits. Regular inference is unavailable
when convergence, local rank or covariance conditions fail.
}
\value{
pml_class and pml_model return specifications. pml_fit returns a
pml_general_fit object containing the natural and internal parameter vectors,
composite likelihood, robust covariance, Wald tables, reconstructed matrices,
standardized solution, pairwise posterior summaries, and diagnostics.
}
\references{
Varin, C., Reid, N., and Firth, D. (2011). An overview of composite likelihood methods.
Statistica Sinica, 21, 5--42.

Wu, H., and Estabrook, R. (2016). Identification of confirmatory factor analysis
models of different levels of invariance for ordered categorical outcomes.
Psychometrika, 81, 1014--1045.
}
