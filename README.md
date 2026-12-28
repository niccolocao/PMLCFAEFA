# PMLCFAEFA 0.3.0: ordinal mixture CFA-EFA with latent factor regressions

**Development candidate.** The reference versions 0.1.8 and 0.1.9 are
unchanged. The new general engine is not a replacement for reference
simulation builds until its numerical and statistical validation is complete.

The package estimates two-class mixtures of ordinal factor models by pairwise
composite likelihood. The CFA class accepts either simple structure or an
orthogonal general-plus-specific bifactor structure; the EFA class has
user-specified loading constraints. The R interface uses the bundled Julia
runtime approach of 0.1.8. The general EM separates the logistic mixing M-step (Newton-Raphson with exact Hessian, or analytical intercept update) from the joint measurement M-step (BFGS), without a wall-clock limit. Direct BFGS refinement of the observed pairwise objective is enabled by default.
The inner optimizer uses Optim's native default tolerances, unless the user
explicitly supplies gtol. The EM stops when abs(new_logCL - old_logCL) / max(1, abs(old_logCL))
is at most tol (default 1e-9), with a converged final M-step. This is
relative, not absolute; previously specified absolute tolerances should
be reconsidered. The profile includes relative_change for each accepted EM step. The final observed gradient per retained subject must meet the specified gradient tolerance; likelihood stagnation alone is not sufficient. With multiple starts, candidate memberships are generated from random and two-center response partitions, followed by a weighted M-step, short EM, and full optimization of the best candidates. No common Gaussian perturbation scale is applied to model parameters.

## Installation

The development workflow builds a Linux source archive containing the compiled
Julia library. A release candidate is published only after the automated
reference-likelihood, gradient, inference and R interface tests pass.
See the Actions tab for status and artifacts. On a build machine with R and
Julia 1.11.4:

~~~sh
Rscript -e 'install.packages("mvtnorm")'
bash scripts/build-linux.sh
R CMD INSTALL PMLCFAEFA_0.3.0.tar.gz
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


## Orthogonal bifactor CFA

A bifactor CFA is recognized by its loading pattern: one general factor
loads on every item, and each item loads on exactly one of at least three
specific factors, each with at least three indicators. Use fixed identity
matrices for both Phi and Psi, zero baseline factor means and item
intercepts, and at least one strictly positive anchor per factor. Arbitrary
cross-loadings remain unsupported. The simple-structure CFA API is unchanged.

~~~r
domains <- rep(1:3, c(5, 6, 4))
p <- length(domains)
L <- cbind(GENERAL=rep(NA_real_, p),
           PLAN=ifelse(domains==1, NA_real_, 0),
           ORGAN=ifelse(domains==2, NA_real_, 0),
           DIVATT=ifelse(domains==3, NA_real_, 0))
positive <- matrix(FALSE,p,4)
positive[cbind(c(1,1,6,12),1:4)] <- TRUE
CFA <- pml_class(L,diag(4),diag(p),matrix(NA_real_,p,3),
                 B=matrix(NA_real_,4,ncol(factor_covariates)),
                 positive=positive,labels=list(Tau=labels_C))
# Construct the EFA as usual, with the appropriate shared threshold labels.
~~~

The general loadings are recoverable from correlations between distinct
specific domains; within-domain correlations after subtracting their
general-factor contribution identify the specific loadings. This requires
nonzero general loadings across at least three domains, at least three
nonzero specific loadings per domain, admissible uniquenesses and identified
loading signs. Full column rank of the CFA loading matrix is also required
for unrestricted factor regressions. The bifactor diagnostics report the
reconstruction check, the loading rank and a possible rank certificate from
two disjoint item subsets. A rank-q cross-correlation matrix between such
subsets rules out the EFA representation of the CFA when K < q and is a
sufficient label-separation certificate. Failure of a numerical certificate
does not imply nonidentification. The pairwise mixture identification
conditions and EFA restrictions still apply; the observed-design Jacobian
does not certify population support or global identification.

## Covariates in both the mixture and latent factors

Version 0.3.0 adds conditional latent factor regressions. The membership
probability is logistic on `ics`. The two factor mean vectors are
`kappa + B %*% x`, where `x` excludes an intercept. The conditional item
mean is `nu + Lambda %*% (kappa + B %*% x)`; all thresholds and conditional
covariances remain independent of x. The existing constant-mean models are
unchanged when no factor design is provided.

Supply the common factor design with `factor_covariates` in `pml_fit` and
the factor-by-covariate matrices with `B` in `pml_class`. Free entries use NA;
fixed entries use their natural values. Different coefficients are estimated
in each class unless explicit equality labels (`labels=list(B=...)`) are
supplied. NULL B fixes zero factor regressions. Natural-scale B starts can
be provided through `start=list(B=...)`. For identification, the `positive`
logical loading mask imposes strict positivity rather than post hoc sign changes.

For the theorem-aligned CFA-EFA configuration use a zero baseline CFA factor
mean, unit CFA factor variances and residual variances, zero item intercepts,
orthogonal EFA factors with diagonal free residual variances, the first two
thresholds shared across components, simple CFA structure with at least three
indicators per factor (or the orthogonal bifactor conditions above), and
triangular EFA anchors with positive diagonal.
The population covariate support must contain an open set. The pairwise
sufficient condition is checked separately for every item pair:
a mixing slope outside at least one component's pairwise mean-regression row
space, or rank two of the difference of the pairwise mean-regression matrices.
Only one correlation matrix must admit the CFA structure. The numerical
diagnostics do not certify open support or global identification, and
failure of a sufficient condition does not imply nonidentification.

The simulation uses three shared continuous predictors, two factors in each
class, and nonzero effects of every predictor on both factor means and
membership. The strong scenario has a mixing slope outside both class
mean-regression row spaces, so all 15 pairs pass condition (a).

~~~r
library(PMLCFAEFA)
source("scripts/simulation_latent_covariates.R")
res <- run_latent_covariates(n=2000, scenario="strong", seed=123,
                             nstarts=1, oracle_start=FALSE)
res$comparison
res$classification
res$diagnostics$true
res$diagnostics$estimated
res$fit$decode$CFA$B
res$fit$decode$EFA$B
plot_latent_covariates(res)
~~~

For a Monte Carlo study use `PML_B=100 PML_N=2000 PML_SCENARIO=strong Rscript
scripts/simulation_latent_covariates.R`. Use `weak` or `constant` for controls,
or change `oracle_start` to distinguish optimization from sampling error. The
oracle result evaluates exactly at the generating parameters using
`maxit=0, nstarts=1, inference=FALSE`, without estimating any parameters.
It supplies a reference logCL, classification and local Jacobian rank.
By default, classification uses the arithmetic mean of pairwise responsibilities, without multidimensional integration. Set posterior_method='joint' to compute the joint observed-response posterior after estimation using mvtnorm, with numerical integration errors and status retained. Use fit$posterior$probabilities for the selected method; fit$posterior$mean_pairwise is always available.

The compiled score includes derivatives through both Lambda and B in the
response means. The identification Jacobian uses the joint support of
membership and factor designs. Cache keys include exact factor covariate
profiles; caching is bypassed for unique continuous profiles, which makes these
models substantially more expensive than the constant-mean version. The
relative observed composite likelihood criterion and BFGS settings are retained.

## Parameterizations and admissibility

Free positive loading anchors are now optimized on their natural scale with strict positivity checks, not with an exponential transformation. Old internal start vectors for positive loadings are incompatible and must be reconstructed from natural-scale class starts. Free variances are exponential. Fully free off-diagonal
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

The three cache switches are independent. With latent regressions, they use exact covariate profiles when reuse is possible. They retain individual weights and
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
- scripts/check_latent_covariates.R: verifies factor regressions, the compiled interface, parameter signs, theoretical-configuration diagnostics and short EM updates.
- scripts/simulation_latent_covariates.R: theorem-aligned simulation with shared continuous predictors, oracle and fitted comparison.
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
