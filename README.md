# PMLCFAEFA 0.2.0: general ordinal mixture CFA-EFA

**Development candidate.** The reference versions 0.1.8 and 0.1.9 are
unchanged. The new general engine is not a replacement for reference
simulation builds until its numerical and statistical validation is complete.

The package estimates two-class mixtures of ordinal factor models by pairwise
composite likelihood. The CFA class has simple structure; the EFA class has
user-specified loading constraints. The R interface uses the bundled Julia
runtime approach of 0.1.8. The general EM uses BFGS without a wall-clock limit.
The inner optimizer uses Optim's native default tolerances, unless the user
explicitly supplies gtol. The EM stops when abs(new_logCL - old_logCL) / max(1, abs(old_logCL))
is at most tol (default 1e-9), with a converged final M-step. This is
relative, not absolute; previously specified absolute tolerances should
be reconsidered. The profile includes relative_change for each accepted EM step.

## Installation

The development workflow builds a Linux source archive containing the compiled
Julia library. A release candidate is published only after the automated
reference-likelihood, gradient, inference and R interface tests pass.
See the Actions tab for status and artifacts. On a build machine with R and
Julia 1.11.4:

~~~sh
bash scripts/build-linux.sh
R CMD INSTALL PMLCFAEFA_0.2.0.tar.gz
~~~

## Model specification

A finite value in a matrix fixes that entry. NA makes it free. The same
character label in corresponding label matrices imposes exact equality,
within or between classes. Symmetric covariance entries automatically share a
parameter. Fixed values with a shared label anchor all occurrences. Supply
natural-scale starting values in the class start lists if necessary.
No identification restriction is silently imposed.

~~~r
library(PMLCFAEFA)
p <- 6
Lambda_CFA <- matrix(c(NA,0, NA,0, NA,0, 0,NA, 0,NA, 0,NA),
                     p,2,byrow=TRUE)
Phi_CFA <- matrix(c(1,NA,NA,1),2,2)
Psi_CFA <- diag(p)
Psi_CFA[1,2] <- Psi_CFA[2,1] <- NA_real_
Lambda_EFA <- matrix(NA_real_,p,1)
Tau <- matrix(NA_real_,p,3)
lab1 <- matrix(paste0("t",seq_len(p*3)),p,3)
lab2 <- matrix(paste0("e",seq_len(p*3)),p,3)
lab2[,1:2] <- lab1[,1:2]
model <- pml_model(list(
  CFA=pml_class(Lambda_CFA,Phi_CFA,Psi_CFA,Tau,
                labels=list(Tau=lab1)),
  EFA=pml_class(Lambda_EFA,matrix(1,1,1),diag(NA_real_,p),Tau,
                kappa=NA_real_,labels=list(Tau=lab2))
))
# Supply your response matrix X and numeric mixing design ics.
fit <- pml_fit(X,model,ics=ics,categories=rep(4,p),seed=123,
               fast=TRUE,fast_gradient=TRUE,fast_estep=TRUE)
summary(fit)
fit$decode
fit$wald_all
fit$diagnostics
~~~

This illustrates the original 0.1.8 threshold pattern with an additional
residual covariance; local identification must be checked for the actual
specification and data. For item-specific category counts, supply Tau as a
list of p numeric vectors of lengths categories[i]-1. Include an intercept
in ics if desired. Mixing remains logistic.

## Parameterizations and admissibility

Only free variances, covariance/correlation matrices and ordered thresholds
are transformed. Free variances are exponential. Fully free off-diagonal
covariance matrices use a normalized Cholesky chart with separate positive
variances. Diagonal matrices have exponential free diagonals. Arbitrary
fixed/equal covariance entries are preserved exactly: where a Cholesky chart
would change those restrictions, BFGS uses natural off-diagonal entries and
rejects infeasible proposals via a Cholesky positive-definiteness check.
There are no optimizer box bounds or softplus parameter transformations.
A global unconstrained smooth chart for every arbitrary fixed/equal matrix
pattern is not claimed.

Ordered thresholds use exponential gaps. When fixed upper and lower anchors
are both present, a normalized exponential fraction of the interval is used.
Shared threshold labels are compiled into an acyclic ordering graph. Cycles,
contradictory fixed thresholds, and incompatible transform-type equalities are
rejected. The active maximum of predecessors is piecewise differentiable;
a nondifferentiable tie at the estimate disables regular inference.

## Estimation and inference

For subject r and item pair i,j, the contribution is
log(pi_r P_CFA,ij + (1-pi_r) P_EFA,ij). The E-step forms pair-specific
responsibilities. BFGS maximizes the weighted complete pairwise objective,
including the unchanged logistic mixing model. The general analytic score
uses normal rectangle derivatives and the analytic chain rule for the
parameter chart. Sensitivity is computed by central differentiation of
the analytic observed composite score. The robust covariance uses
H^{-1} J H^{-1}, with H the negative total observed Hessian and J the
cross-product of individual composite scores. Delta method inference is
provided for the natural transformed parameters and correlations. Standardized
and rotated solutions are descriptive; no automatic extra delta method is
applied to them.

The three cache switches are independent. They retain individual weights and
the accumulation order; a regression test checks exact equality in the
tested cases. There is no assumption of independence between pairs for
inference. CLAIC and CLBIC use trace(H^{-1} J). Regular nested models can
be compared using mean- or moment-adjusted composite LR tests; the adjustment
uses the unrestricted fit as a plug-in under the regular null. Wald tests
are omitted for fixed parameters, zero-variance nulls, or unavailable regular
inference. Other nonregular hypotheses require a separate justified
reference distribution; this package does not generate a chi-square p-value
for a singular or nonregular comparison.

Missing response values are handled by available pairs or complete cases.
Available-pair deletion is not generally consistent under MAR. Covariates
must be complete. Local identification is assessed through the rank of the
Jacobian of implied pair probabilities over the evaluated covariate support;
a deficient truncated check is inconclusive, and local rank is not a proof
of global identification. Convergence, full rank and positive-definite
sensitivity and score variability are prerequisites for routine inference.

## Output

The fit includes par_opt, par, par_natural, hessian, gradient, score_ind,
vcov_opt, vcov, se, sandwich, godambe, wald_nat, wald_all, decode,
correlations, standardized, posterior, CLAIC, CLBIC, dims, structure,
timing, profile and diagnostics. The posterior field reports the mixing prior,
pair-specific responsibilities and their per-subject average, not a
full-response posterior.

Methods: coef, vcov, confint, summary, logLik, AIC (composite), BIC
(composite), anova (regular adjusted composite LR), wald_test,
parameter_estimates, standardized_solution, check_identification,
check_convergence, scores, sensitivity, variability, godambe, rotate.
Rotations are accepted only if fixed values, equality labels and the implied
distribution remain unchanged; oblimin requires optional GPArotation.

## Validation

- scripts/check_general.jl: compares the 0.1.8 likelihood and measurement
  objective at matching natural parameters, checks the analytic transformation
  Jacobian and score against independent automatic differentiation, and tests
  caches with unequal categories and missing data.
- scripts/check_general.R: checks BFGS convergence, native interface, covariates,
  sandwich covariance, exact fast/slow results, fixed/equality constraints,
  correlated errors, ordered thresholds, Wald and nested tests.
- scripts/simulation_general.R: Monte Carlo study of bias, empirical SD,
  robust SE, coverage and type-I error, with failed or nonregular fits reported
  separately. Run with PML_B=200 (default) or increase the number of replications.
  The CI smoke run is not an adequate Monte Carlo validation.

The legacy comparison is at the same natural parameters. The new BFGS and
parameter charts are different from 0.1.8; bitwise equality of complete
optimization trajectories is not expected.

## References

Varin, C., Reid, N., & Firth, D. (2011). An overview of composite likelihood
methods. Statistica Sinica, 21, 5–42.
https://wrap.warwick.ac.uk/id/eprint/41190/

Wu, H., & Estabrook, R. (2016). Identification of confirmatory factor analysis
models of different levels of invariance for ordered categorical outcomes.
Psychometrika, 81, 1014–1045. https://doi.org/10.1007/s11336-016-9506-0

The legacy PMLCFAEFA function is retained for compatibility in the development
branch. Use the original release archives for reproduction of old simulations.
