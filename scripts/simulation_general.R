library(PMLCFAEFA)
B<-as.integer(Sys.getenv("PML_B","200"))
N<-as.integer(Sys.getenv("PML_N","500"))
stopifnot(is.finite(B),B>=1L,is.finite(N),N>=30L)
set.seed(20201216)
p<-6L
cats<-c(4,4,3,4,2,4)
L1<-matrix(c(.9,0,.8,0,.7,0,0,.85,0,.75,0,.65),p,2,byrow=TRUE)
L2<-matrix(c(.35,-.4,.45,-.35,.4,-.3),p,1)
F1<-matrix(c(1,.25,.25,1),2)
F2<-matrix(1,1,1)
R1<-diag(c(.9,.85,1,1,1,1))
R1[3,4]<-R1[4,3]<-.12
R2<-diag(p)
Tau1<-list(c(-1,0,1),c(-1.1,0,1.1),c(-.7,.7),
           c(-1,0,1),c(.1),c(-1,0,1))
Tau2<-Tau1;Tau2[[1]][3]<-1.25
S1<-L1%*%F1%*%t(L1)+R1
S2<-L2%*%F2%*%t(L2)+R2
U1<-t(chol(S1));U2<-t(chol(S2))
Lfree<-L1;Lfree[1,1]<-NA_real_
Rfree<-R1;Rfree[2,2]<-NA_real_;Rfree[3,4]<-Rfree[4,3]<-NA_real_
Tfree<-Tau2;Tfree[[1]][3]<-NA_real_
CFA<-pml_class(Lfree,F1,Rfree,Tau1,start=list(Lambda=L1,Psi=R1))
EFA<-pml_class(L2,F2,R2,Tfree,start=list(Tau=Tau2))
model<-pml_model(list(CFA=CFA,EFA=EFA),beta_start=c(.3,0))
truth0<-setNames(c(L1[1,1],R1[2,2],R1[4,3],Tau2[[1]][3],.3,0),
 c("lambda[CFA,y1,F1]","psi[CFA,y2,y2]","psi[CFA,y4,y3]",
   "tau[EFA,y1,3]","beta[intercept]","beta[x]"))
rows<-list()
for (scenario in c("null","alternative")) for (r in seq_len(B)) {
  truth<-truth0;truth["beta[x]"]<-if(scenario=="null")0 else -.45
  z<-cbind(intercept=1,x=rnorm(N))
  g<-rbinom(N,1,plogis(drop(z%*%unname(truth[c("beta[intercept]","beta[x]")]))))
  Y<-matrix(0,N,p,dimnames=list(NULL,paste0("y",seq_len(p))))
  for(i in seq_len(N)){
    u<-drop((if(g[i])U1 else U2)%*%rnorm(p))
    tau<-if(g[i])Tau1 else Tau2
    for(j in seq_len(p))Y[i,j]<-findInterval(u[j],tau[[j]])+1L
  }
  fit<-tryCatch(pml_fit(Y,model,z,categories=cats,tol=1e-5,maxit=500L,
                        seed=r,gtol=1e-5),error=function(e)e)
  ok<-inherits(fit,"pml_general_fit")&&fit$conv==0L&&fit$diagnostics$inference_valid
  if(inherits(fit,"pml_general_fit")){
    w<-fit$wald_all[match(names(truth),fit$wald_all$name),]
    stopifnot(!anyNA(w$name))
    est<-w$est;se<-w$se
    low<-w$ci_low;high<-w$ci_high;pv<-w$p
    status<-fit$diagnostics$inference_reason
  }else{
    est<-se<-low<-high<-pv<-rep(NA_real_,length(truth))
    status<-conditionMessage(fit)
  }
  rows[[length(rows)+1L]]<-data.frame(scenario=scenario,replicate=r,
     parameter=names(truth),truth=unname(truth),estimate=est,se=se,
     coverage=if(ok) low<=truth & high>=truth else NA,
     reject_zero=if(ok) pv<.05 else NA,valid=ok,status=status)
}
out<-do.call(rbind,rows)
write.csv(out,"simulation_general_results.csv",row.names=FALSE)
sm<-function(w){
  valid<-w$valid&is.finite(w$estimate)
  x<-w[valid,]
  cover<-mean(x$coverage,na.rm=TRUE)
  reject<-mean(x$reject_zero,na.rm=TRUE)
  data.frame(scenario=w$scenario[1],parameter=w$parameter[1],truth=w$truth[1],
      replications=nrow(w),valid=sum(valid),failure_rate=1-mean(valid),
      bias=mean(x$estimate-x$truth),empirical_sd=sd(x$estimate),
      mean_robust_se=mean(x$se),coverage=cover,
      coverage_mcse=sqrt(cover*(1-cover)/max(1,sum(valid))),
      type_I=if(w$truth[1]==0)reject else NA_real_,
      rejection_rate=reject)
}
summary<-do.call(rbind,lapply(split(out,list(out$scenario,out$parameter)),sm))
write.csv(summary,"simulation_general_summary.csv",row.names=FALSE)
print(summary,row.names=FALSE)
if(B<100L)cat("Smoke run only: not sufficient to assess bias, coverage or type-I error.\n")
