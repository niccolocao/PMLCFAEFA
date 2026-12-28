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


# Orthogonal bifactor CFA + ordinal EFA with free loadings and factor regressions.
# This is evaluated both on the uncompiled Julia transport and on the native build.
set.seed(547)
p_b<-12L;q_b<-4L;n_b<-32L
groups_b<-rep(seq_len(3L),each=4L)
L_b<-matrix(0,p_b,q_b)
L_b[,1]<-seq(.55,.9,length.out=p_b)
for(h in seq_len(3L)) L_b[groups_b==h,h+1L]<-c(.85,.55,.72,.36)
mask_b<-L_b!=0
Lc_b<-L_b;Lc_b[mask_b]<-NA_real_
pos_b<-matrix(FALSE,p_b,q_b)
pos_b[cbind(c(1L,1L,5L,9L),seq_len(q_b))]<-TRUE
Le_b<-matrix(seq(.35,.8,length.out=p_b),p_b,1L)
pos_e<-matrix(FALSE,p_b,1L);pos_e[1,1]<-TRUE
Tb<-matrix(NA_real_,p_b,2L);Tstart_b<-cbind(rep(-.6,p_b),rep(.8,p_b))
labs_b<-matrix(paste0("bif_tau",seq_len(2L*p_b)),p_b,2L)
B_b<-matrix(c(.2,.3,-.1,.4, -.4,.2,.1,.3, .1,-.3,.5,-.2),q_b,3L)
Be_b<-matrix(c(.25,-.2,.15),1L,3L)
x_b<-matrix(rnorm(n_b*3L),n_b,3L)
colnames(x_b)<-paste0("x",seq_len(3L))
ics_b<-cbind(intercept=1,x_b)
beta_b<-c(.1,.45,-.3,.55)
Y_b<-matrix(NA_integer_,n_b,p_b)
for(i in seq_len(n_b)) {
  z_b<-rbinom(1L,1L,plogis(sum(ics_b[i,]*beta_b)))
  L_i<-if(z_b==1L)L_b else Le_b
  F_i<-if(z_b==1L) B_b%*%x_b[i,] else .2+Be_b%*%x_b[i,]
  S_i<-tcrossprod(L_i)+diag(if(z_b==1L)1 else .7,p_b)
  u_i<-drop(L_i%*%F_i+t(chol(S_i))%*%rnorm(p_b))
  Y_b[i,]<-findInterval(u_i,c(-.6,.8))+1L
}
cfa_b<-pml_class(Lc_b,diag(q_b),diag(p_b),Tb,
                 B=matrix(NA_real_,q_b,3L),positive=pos_b,
                 labels=list(Tau=labs_b),start=list(Lambda=L_b,B=B_b,Tau=Tstart_b))
efa_b<-pml_class(matrix(NA_real_,p_b,1L),diag(1L),diag(NA_real_,p_b),Tb,
                 kappa=NA_real_,B=matrix(NA_real_,1L,3L),positive=pos_e,
                 labels=list(Tau=labs_b),
                 start=list(Lambda=Le_b,Psi=diag(.7,p_b),B=Be_b,kappa=.2,Tau=Tstart_b))
model_b<-pml_model(list(CFA=cfa_b,EFA=efa_b),beta_start=beta_b)
args_b<-list(X=Y_b,ics=ics_b,factor_covariates=x_b,categories=rep(3L,p_b),
             maxit=0L,inference=FALSE,max_id_rows=12000L,model=model_b)
fit_b<-do.call(pml_fit,args_b)
th_b<-fit_b$diagnostics$theorem_conditions
stopifnot(is.finite(fit_b$loglik),fit_b$dims$q==4L,
          all(fit_b$decode$CFA$Lambda[!mask_b]==0),
          isTRUE(all.equal(unname(fit_b$decode$CFA$Lambda),L_b,tolerance=1e-12)),
          isTRUE(all.equal(unname(fit_b$decode$CFA$B),B_b,tolerance=1e-12)),
          all(fit_b$decode$CFA$Phi==diag(q_b)),
          fit_b$diagnostics$identification$full_rank,
          isTRUE(th_b$structural[["CFA_bifactor_three"]]),
          isTRUE(th_b$evaluated[["CFA_bifactor_nondegenerate"]]),
          isTRUE(th_b$bifactor$rank_separation),
          th_b$bifactor$disjoint_rank_certificate$rank==q_b,
          isTRUE(th_b$all_numerical_certificates))
# Verify distinct default starts and invalid nonorthogonal/unsigned bifactor rejection.
prepare_b<-get(".pml_prepare_data",envir=environment(pml_fit))
compile_b<-get(".pml_compile",envir=environment(pml_fit))
Db<-prepare_b(Y_b,ics_b,rep(3L,p_b),"pairwise",x_b)
default_b<-model_b
default_b$classes$CFA$start$Lambda<-NULL
Cb<-compile_b(default_b,Db)
default_load_b<-matrix(Cb$tab$start[Cb$ranges[["CFA.Lambda"]]],p_b,q_b)
default_load_b[!mask_b]<-0
stopifnot(qr(default_load_b)$rank==q_b)
bad_b<-model_b
bad_b$classes$CFA$Phi[1,2]<-bad_b$classes$CFA$Phi[2,1]<-.1
stopifnot(inherits(try(compile_b(bad_b,Db),silent=TRUE),"try-error"))
bad_b<-model_b
bad_b$classes$CFA$positive<-NULL
stopifnot(inherits(try(compile_b(bad_b,Db),silent=TRUE),"try-error"))
args_b$maxit<-1L
args_b$inner_maxit<-10L
args_b$polish<-FALSE
updated_b<-do.call(pml_fit,args_b)
stopifnot(is.finite(updated_b$loglik),updated_b$loglik>=fit_b$loglik-1e-7,
          all(updated_b$decode$CFA$Lambda[!mask_b]==0),
          all(updated_b$decode$CFA$Phi==diag(q_b)),
          all(is.finite(updated_b$gradient)))
cat("Orthogonal bifactor compilation, identification, rank separation and EM update passed.\n")
