library(PMLCFAEFA)
stopifnot(packageVersion("PMLCFAEFA")=="0.3.0")
set.seed(173)
n<-240L
p<-4L
z<-cbind(1,rnorm(n))
colnames(z)<-c("intercept","x")
beta_true<-c(.3,-.45)
g<-rbinom(n,1,plogis(drop(z%*%beta_true)))
L1<-matrix(c(.9,.8,.7,.6),p,1)
L2<-matrix(c(.3,-.4,.4,-.3),p,1)
R1<-diag(p);R1[1,2]<-R1[2,1]<-.1
R2<-diag(p)
Tau<-list(c(-.8,.6),c(-1,0,1),c(-.2),c(-.7,.5))
Y<-matrix(0,n,p)
for(r in seq_len(n)){
  M<-if(g[r])L1 else L2
  R<-if(g[r])R1 else R2
  u<-drop(t(chol(M%*%t(M)+R))%*%rnorm(p))
  for(i in seq_len(p))Y[r,i]<-findInterval(u[i],Tau[[i]])+1L
}
colnames(Y)<-paste0("y",seq_len(p))
Y[1,2]<-NA;Y[2,3]<-NA
CFA<-pml_class(L1,matrix(1,1,1),R1,Tau)
EFA<-pml_class(L2,matrix(1,1,1),R2,Tau)
model<-pml_model(list(CFA=CFA,EFA=EFA))
opts<-list(X=Y,model=model,ics=z,categories=c(3,4,2,3),seed=32L,
           tol=1e-10,maxit=500L,inner_maxit=100L)
slow<-do.call(pml_fit,c(opts,list(fast=FALSE,fast_gradient=FALSE,fast_estep=FALSE)))
fast<-do.call(pml_fit,c(opts,list(fast=TRUE,fast_gradient=TRUE,fast_estep=TRUE)))
stopifnot(slow$conv==0L,fast$conv==0L,
  identical(slow$par,fast$par),identical(slow$loglik,fast$loglik),
  identical(slow$gradient,fast$gradient),identical(slow$score_ind,fast$score_ind),
  identical(slow$posterior,fast$posterior),fast$diagnostics$inference_valid,
  all(is.finite(fast$vcov_opt)),is.finite(CLAIC(fast)),is.finite(CLBIC(fast)))
stopifnot(all(is.na(fast$wald_all$p[fast$wald_all$fixed])),
          max(abs(colSums(fast$score_ind)-fast$gradient))<1e-8)
L<-setNames(1,"beta[x]")
W<-wald_test(fast,L=L)
stopifnot(is.finite(W$p_value),W$df==1)
# A nested model that fixes the mixing slope.
restricted<-pml_model(list(CFA=CFA,EFA=EFA),beta=c(NA_real_,0))
opts$model<-restricted
res<-do.call(pml_fit,opts)
stopifnot(res$conv==0L,res$diagnostics$inference_valid)
test<-anova(res,fast,method="moment")
stopifnot(is.finite(test$p_value),test$df>0)
# Test exact equality labels and freely estimated residual covariance.
Rfree<-R1;Rfree[1,2]<-Rfree[2,1]<-NA_real_
Lfree<-L1;Lfree[1:2,1]<-NA_real_
lab<-matrix(NA_character_,p,1);lab[1:2,1]<-"shared_loading"
CFA2<-pml_class(Lfree,matrix(1,1,1),Rfree,Tau,labels=list(Lambda=lab))
opts$model<-pml_model(list(CFA=CFA2,EFA=EFA))
opts$maxit<-2L
opts$inference<-FALSE
f<-do.call(pml_fit,opts)
stopifnot(f$decode$CFA$Lambda[1,1]==f$decode$CFA$Lambda[2,1],
          f$decode$CFA$Psi[1,2]==f$decode$CFA$Psi[2,1],
          min(eigen(f$decode$CFA$Psi,symmetric=TRUE,only.values=TRUE)$values)>0,
          all(f$decode$CFA$Psi[upper.tri(Rfree)&!is.na(Rfree)]==Rfree[upper.tri(Rfree)&!is.na(Rfree)]))
# Ordered thresholds, including shared labels across classes and fixed anchors.
Ta1<-Tau;Ta2<-Tau
Ta1[[1]][1]<-NA_real_;Ta2[[1]][1]<-NA_real_
tl<-lapply(Tau,function(x)rep(NA_character_,length(x)));tl[[1]][1]<-"shared_tau"
opts$model<-pml_model(list(CFA=pml_class(L1,matrix(1,1,1),R1,Ta1,labels=list(Tau=tl)),
                           EFA=pml_class(L2,matrix(1,1,1),R2,Ta2,labels=list(Tau=tl))))
f<-do.call(pml_fit,opts)
stopifnot(f$decode$CFA$Tau[[1]][1]==f$decode$EFA$Tau[[1]][1],
          all(diff(f$decode$CFA$Tau[[1]])>0))
cat("General R interface, BFGS, fixed/equality constraints, residual covariance, sandwich, Wald, and nested comparisons passed.\n")

# Joint posterior on independent ordinal responses: compare to product of
# independent univariate margins, including missing items.
L0<-matrix(c(.5,0,0,0),4,1)
E0<-matrix(0,4,1)
# A single observed pair or more is enough; use fixed independent components
# with different thresholds and an estimated intercept at its start.
T0<-list(c(-1,1),c(-1,0,1),c(0),c(-1,1))
T1<-lapply(T0,function(x)x+.35)
Y0<-matrix(c(1,2,1,3,2,NA,2,1,3,2,2,2),3,4,byrow=TRUE)
f0<-pml_fit(Y0,pml_model(list(CFA=pml_class(L0,matrix(1,1,1),diag(4),T0),
                              EFA=pml_class(E0,matrix(1,1,1),diag(4),T1))),
            categories=c(3,4,2,3),maxit=0L,inference=FALSE,posterior_method="joint")
P<-sapply(1:2,function(g)apply(Y0,1,function(y){
  T<-list(T0,T1)[[g]]
  sd<-sqrt(1+drop(list(L0,E0)[[g]])^2)
  ix<-which(!is.na(y))
  prod(vapply(ix,function(j){b<-c(-Inf,T[[j]],Inf)/sd[j];pnorm(b[y[j]+1])-pnorm(b[y[j]])},numeric(1)))
}))
expected<-f0$posterior$prior[,1]*P[,1]/rowSums(f0$posterior$prior*P)
stopifnot(max(abs(f0$posterior$joint[,1]-expected))<1e-7)
fdefault<-pml_fit(Y0,pml_model(list(CFA=pml_class(L0,matrix(1,1,1),diag(4),T0),
                              EFA=pml_class(E0,matrix(1,1,1),diag(4),T1))),
            categories=c(3,4,2,3),maxit=0L,inference=FALSE)
stopifnot(is.null(fdefault$posterior$joint),
          identical(fdefault$posterior$probabilities,fdefault$posterior$mean_pairwise),
          isTRUE(all.equal(fdefault$posterior$probabilities,f0$posterior$mean_pairwise)))
cat("Joint response posterior and default pairwise classification passed.\n")
