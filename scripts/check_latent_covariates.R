library(PMLCFAEFA)
source("scripts/simulation_latent_covariates.R")
dat<-simulate_latent_covariates(n=80L,seed=54L)
args<-list(X=dat$X,ics=dat$ics,factor_covariates=dat$x,categories=rep(4L,6),
           maxit=0L,inference=FALSE,nstarts=1L,max_id_rows=2400L)
truth<-do.call(pml_fit,c(args,list(model=dat$oracle_model)))
stopifnot(truth$dims$npar==66L,truth$diagnostics$identification$full_rank,
          all(truth$diagnostics$theorem_conditions$structural),
          isTRUE(truth$diagnostics$theorem_conditions$all_numerical_certificates),
          all(truth$diagnostics$theorem_conditions$per_pair$passes),
          isTRUE(all.equal(unname(truth$decode$CFA$B),dat$truth$CFA$B,tolerance=1e-12)),
          isTRUE(all.equal(unname(truth$decode$EFA$B),dat$truth$EFA$B,tolerance=1e-12)),
          isTRUE(all.equal(unname(truth$decode$CFA$conditional_mu),
                           unname(dat$x%*%t(dat$truth$CFA$B)%*%t(dat$truth$CFA$Lambda)),tolerance=1e-12)),
          isTRUE(all.equal(unname(truth$decode$EFA$conditional_mu),
             unname(sweep(dat$x%*%t(dat$truth$EFA$B),2,dat$truth$EFA$kappa,"+")%*%
                   t(dat$truth$EFA$Lambda)),tolerance=1e-12)))
stopifnot(all(truth$wald_all$est[truth$wald_all$parameter_type=="positive"]>0),
          !any(truth$wald_all$wald_zero_ok[truth$wald_all$parameter_type=="positive"]))
bad<-args;bad$factor_covariates<-cbind(1,dat$x)
stopifnot(inherits(try(do.call(pml_fit,c(bad,list(model=dat$oracle_model))),silent=TRUE),"try-error"))
# Actual EM updates with all coefficients free, independent of true-start evaluation.
args$maxit<-2L
args$polish<-FALSE
fit<-do.call(pml_fit,c(args,list(model=dat$oracle_model)))
stopifnot(is.finite(fit$loglik),fit$loglik>=truth$loglik-1e-7,
          all(diff(fit$profile$loglik)>=-1e-10),
          all(fit$wald_all$est[fit$wald_all$parameter_type=="positive"]>0),
          all(is.finite(fit$gradient)))
cat("Factor regression transport, parameter recovery at truth, theorem diagnostics and EM updates passed.\n")

args$nstarts<-3L
args$nkeep<-2L
args$start_maxit<-1L
args$start_scale<-.1
args$inner_maxit<-20L
args$polish<-TRUE
args$seed<-123L
hybrid<-do.call(pml_fit,c(args,list(model=dat$oracle_model)))
tab<-hybrid$profile$starts
stopifnot(nrow(tab)==3L,sum(is.finite(tab$final_loglik))==2L,
          all(tab$preliminary_loglik>=tab$initial_loglik-1e-8),
          all(tab$final_loglik[is.finite(tab$final_loglik)]>=tab$preliminary_loglik[is.finite(tab$final_loglik)]-1e-8),
          abs(hybrid$loglik-max(tab$final_loglik,na.rm=TRUE))<1e-8,
          hybrid$loglik>=tail(hybrid$profile$loglik,1L)-1e-8)
cat("Selective multistart and observed likelihood polishing checks passed.\n")
