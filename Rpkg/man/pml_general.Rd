\name{pml_fit}
\alias{pml_fit}
\alias{pml_model}
\alias{pml_class}
\title{General ordinal mixture CFA-EFA by pairwise maximum likelihood}
\usage{
pml_class(Lambda, Phi, Psi, Tau, kappa = NULL, nu = NULL,
          labels = list(), start = list(), B = NULL, positive = NULL)
pml_model(classes, beta = NULL, beta_labels = NULL, beta_start = NULL)
pml_fit(X, model, ics = matrix(1, nrow(X), 1L),
        categories = NULL, missing = c("pairwise", "listwise"),
        tol = 1e-9, maxit = 1000L, inner_maxit = 1000L,
        gtol = NULL, nstarts = 1L, start = NULL, seed = NULL,
        verbose = FALSE, fast = TRUE, fast_gradient = TRUE,
        fast_estep = TRUE, inference = TRUE, level = .95,
        max_id_rows = 50000L, factor_covariates = NULL,
        nkeep = 4L, start_maxit = 20L, start_scale = 1,
        polish = TRUE, nthreads = 1L,
        posterior_method = c("pairwise", "joint"),
        posterior_maxpts = 25000L, posterior_abseps = 1e-10,
        posterior_releps = 1e-6)
}
\arguments{
\item{Lambda}{Item by factor loading matrix. The CFA matrix has at most one nonzero or free loading per row.}
\item{Phi}{Symmetric factor covariance matrix.}
\item{Psi}{Symmetric residual covariance matrix, allowing correlated residuals.}
\item{Tau}{Threshold matrix for equally many categories or a list of item-specific threshold vectors.}
\item{kappa}{Factor means; default zero.}
\item{nu}{Item intercepts; default zero.}
\item{B}{Factor by covariate regression matrix, with NA for free entries and finite values for fixed entries. NULL fixes all factor regressions to zero.}
\item{positive}{Optional logical matrix matching Lambda. TRUE imposes a strictly positive loading using its natural coordinate and strict feasibility checks.}
\item{factor_covariates}{Numeric design for the factor means, with one row per subject. Exclude the intercept and constant columns. Its columns match B. NULL specifies no factor regressions.}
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
\item{maxit}{Maximum number of EM iterations. Zero evaluates the supplied starting point, without estimation; require inference = FALSE and nstarts = 1.}
\item{inner_maxit}{Maximum BFGS iterations per M-step.}
\item{gtol}{Absolute score tolerance for the sample-size-normalized objective; NULL uses the Optim default. Other Optim tolerances retain their defaults. A failed or nonstationary BFGS run can be retried with backtracking.}
\item{nstarts}{Number of starting points, including the supplied initial point.}
\item{nkeep}{Number of preliminary solutions retained.}
\item{start_maxit}{Maximum preliminary EM iterations.}
\item{start_scale}{Strength of initial membership assignments, not a parameter perturbation scale.}
\item{polish}{Refine each retained solution by direct observed composite likelihood BFGS.}
\item{nthreads}{Maximum Julia threads used for independent starts, subject to runtime availability.}
\item{posterior_method}{Mean pairwise responsibilities (default), or joint observed-response posterior. This does not change estimation.}
\item{posterior_maxpts, posterior_abseps, posterior_releps}{Numerical integration controls for the joint posterior. Absolute errors and accuracy warnings are returned.}
\item{seed}{Julia random seed or NULL.}
\item{verbose}{Print EM diagnostics.}
\item{fast, fast_gradient, fast_estep}{Independent caches for the objective, gradient and E-step.}
\item{inference}{Compute observed individual scores and robust inference.}
\item{level}{Confidence interval level.}
\item{max_id_rows}{Maximum rows in the local identification Jacobian.}
}
\details{
Conditional factor means are kappa + B x and conditional response
means are nu + Lambda (kappa + B x), with invariant conditional covariances.
Use the same non-intercept covariates in ics and factor_covariates when applying
the sufficient conditions for common predictors. The returned decode contains
B, A = Lambda B, factor_mean and conditional_mu (one row per retained subject).
The mu entry is the baseline response mean at x = 0. The optional numerical
theorem diagnostics report structural restrictions, pair-specific rank
conditions, row deletion and an incompatibility certificate for the EFA
correlations. They do not establish open population support or prove global
identification. Weak or failed sufficient-condition checks do not imply
nonidentification. Probability/gradient cache keys include factor covariate
profiles; unique continuous profiles are not cached.

The CFA component accepts simple structure or an orthogonal bifactor loading
pattern with one general loading and exactly one specific loading per item,
at least three specific factors, and at least three indicators per specific
factor. The bifactor requires fixed identity Phi and Psi, zero baseline
factor means and item intercepts, and one strictly positive loading anchor
per factor. Bifactor diagnostics reconstruct the general and specific
loadings and check loading rank and, when available, a disjoint-subset rank
certificate for label separation. General mixture, threshold and EFA
identification conditions remain necessary for the sufficient result.

Finite matrix entries are fixed; NA entries are free. Positive variances and ordered thresholds use exponential charts.
Positive loadings use natural coordinates with strict positivity checks. Fully free covariance correlations
use a normalized Cholesky chart. Other covariance patterns are preserved
exactly using natural covariance entries with positive-definiteness checks.
The mixing M-step uses Newton--Raphson with an exact Hessian (or an analytic intercept update); measurement parameters are optimized by BFGS. The final direct BFGS checks the observed score per subject. Mixing and measurement cannot share free equality labels. Initial memberships use random or data-dependent partitions, followed by a weighted M-step. BFGS objectives are divided by sample size; no time limits are imposed. Regular inference is unavailable
when convergence, local rank or covariance conditions fail.
}
\value{
pml_class and pml_model return specifications. pml_fit returns a
pml_general_fit object containing the natural and internal parameter vectors,
composite likelihood, robust covariance, Wald tables, reconstructed matrices,
standardized solution, joint and pairwise posterior summaries, and diagnostics.
}
\references{
Varin, C., Reid, N., and Firth, D. (2011). An overview of composite likelihood methods.
Statistica Sinica, 21, 5--42.

Wu, H., and Estabrook, R. (2016). Identification of confirmatory factor analysis
models of different levels of invariance for ordered categorical outcomes.
Psychometrika, 81, 1014--1045.
}
