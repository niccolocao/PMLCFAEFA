\name{pml_general_methods}
\alias{pml_general_methods}
\alias{CLAIC}
\alias{CLBIC}
\alias{parameter_estimates}
\alias{standardized_solution}
\alias{check_identification}
\alias{check_convergence}
\alias{scores}
\alias{sensitivity}
\alias{variability}
\alias{godambe}
\alias{wald_test}
\alias{rotate}
\title{Inference and diagnostics for the general PML fit}
\usage{
CLAIC(fit)
CLBIC(fit)
parameter_estimates(fit)
standardized_solution(fit)
check_identification(fit)
check_convergence(fit)
scores(fit)
sensitivity(fit)
variability(fit)
godambe(fit)
wald_test(fit, L = NULL, rhs = 0)
rotate(fit, method = c("varimax", "oblimin", "promax"),
       rotation = NULL, tolerance = 1e-8)
}
\arguments{
\item{fit}{A pml_general_fit object.}
\item{L}{Numeric contrast matrix for the natural parameters, optionally with named columns. NULL returns the parameter table.}
\item{rhs}{Null values of the contrasts.}
\item{method}{Exploratory factor rotation method.}
\item{rotation}{Optional nonsingular factor transformation matrix.}
\item{tolerance}{Tolerance for preservation of constraints and implied moments.}
}
\description{
Access robust inference, model parameters and diagnostics. The standard
coef, vcov, confint, logLik, summary and anova methods are also available.
anova supports mean- and moment-adjusted composite likelihood ratio tests
for regular nested models fitted to identical data. Rotation is descriptive
and is rejected if it changes the model constraints.
}
\value{The requested estimate, covariance matrix, test result or diagnostic list.}
