# Well-specified experiment with shared continuous predictors of membership and factors.
# Source this file for the functions; Rscript runs a configurable Monte Carlo experiment.
simulate_latent_covariates <- function(n=2000L,seed=123L,
                                      scenario=c("strong","weak","constant")) {
  scenario<-match.arg(scenario)
  stopifnot(n>=30L)
  set.seed(seed)
  p<-6L;q<-K<-2L
  L1<-matrix(c(1.05,0,.90,0,1.15,0,0,.95,0,1.10,0,.85),p,q,byrow=TRUE)
  L2<-matrix(c(.95,0,.35,.90,-.80,.65,.65,-.70,-.40,1.05,.75,.45),p,K,byrow=TRUE)
  P1<-matrix(c(1,.35,.35,1),q,q);P2<-diag(K)
  R1<-diag(p);R2<-diag(c(.8,1,.9,1.15,.85,1.1))
  B1<-matrix(c(.40,.25,-.35,-.25,.45,.20),q,3,byrow=TRUE)
  B2<-matrix(c(.55,-.30,.25,.20,.35,-.40),K,3,byrow=TRUE)
  k1<-numeric(q);k2<-c(.9,-.7)
  T1<-cbind(seq(-1.5,-1,length.out=p),seq(-.2,.3,length.out=p),seq(.9,1.4,length.out=p))
  T2<-T1;T2[,3]<-T1[,3]+c(.25,-.20,.40,-.15,.30,-.25)
  slope<-switch(scenario,strong=c(1.1,-.8,.85),weak=.1*c(1.1,-.8,.85),constant=rep(0,3))
  beta<-c(intercept=.35,x1=slope[1],x2=slope[2],x3=slope[3])
  x<-matrix(rnorm(n*3),n,3,dimnames=list(NULL,paste0("x",1:3)))
  ics<-cbind(intercept=1,x)
  pi<-plogis(drop(ics%*%beta));z<-rbinom(n,1,pi)
  m1<-x%*%t(B1);m2<-sweep(x%*%t(B2),2,k2,"+")
  eta1<-m1+matrix(rnorm(n*q),n,q)%*%chol(P1)
  eta2<-m2+matrix(rnorm(n*K),n,K)%*%chol(P2)
  Y1<-eta1%*%t(L1)+matrix(rnorm(n*p),n,p)%*%chol(R1)
  Y2<-eta2%*%t(L2)+matrix(rnorm(n*p),n,p)%*%chol(R2)
  X<-matrix(0L,n,p,dimnames=list(NULL,paste0("y",seq_len(p))))
  for(j in seq_len(p)){
    X[z==1,j]<-findInterval(Y1[z==1,j],T1[j,])+1L
    X[z==0,j]<-findInterval(Y2[z==0,j],T2[j,])+1L
  }
  L1f<-L1;L1f[L1!=0]<-NA_real_
  L2f<-matrix(NA_real_,p,K);L2f[upper.tri(L2f)]<-0
  P1f<-P1;P1f[lower.tri(P1f)|upper.tri(P1f)]<-NA_real_
  t1<-matrix(paste0("C",seq_len(p*3)),p,3)
  t2<-matrix(paste0("E",seq_len(p*3)),p,3);t2[,1:2]<-t1[,1:2]
  pos1<-matrix(FALSE,p,q);pos1[1,1]<-pos1[4,2]<-TRUE
  pos2<-matrix(FALSE,p,K);pos2[cbind(seq_len(K),seq_len(K))]<-TRUE
  C<-list(Lambda=L1,Phi=P1,Psi=R1,Tau=T1,kappa=k1,B=B1)
  E<-list(Lambda=L2,Phi=P2,Psi=R2,Tau=T2,kappa=k2,B=B2)
  # Truth supplies starting values, never fixes the free regression coefficients.
  make_model<-function(oracle=FALSE){
    PMLCFAEFA::pml_model(list(
      CFA=PMLCFAEFA::pml_class(L1f,P1f,R1,matrix(NA_real_,p,3),kappa=k1,
        labels=list(Tau=t1),start=if(oracle)C else list(),
        B=matrix(NA_real_,q,3),positive=pos1),
      EFA=PMLCFAEFA::pml_class(L2f,P2,diag(NA_real_,p),matrix(NA_real_,p,3),
        kappa=rep(NA_real_,K),labels=list(Tau=t2),start=if(oracle)E else list(),
        B=matrix(NA_real_,K,3),positive=pos2)),
      beta_start=if(oracle)beta else NULL)
  }
  list(X=X,x=x,ics=ics,z=z,pi=pi,beta=beta,truth=list(CFA=C,EFA=E),
       model=make_model(FALSE),oracle_model=make_model(TRUE),scenario=scenario)
}

.latent_class_metrics <- function(prob,z){
  m<-sum(z==0);n<-sum(z==1)
  if(!m||!n)return(c(AUC=NA,BACC=NA,SE=NA,SP=NA,expected_EFA=sum(prob)))
  se<-mean(prob[z==0]>.5);sp<-mean(prob[z==1]<=.5)
  c(AUC=(sum(rank(prob)[z==0])-m*(m+1)/2)/(m*n),
    BACC=(se+sp)/2,SE=se,SP=sp,expected_EFA=sum(prob))
}

run_latent_covariates <- function(n=2000L,seed=123L,scenario="strong",
                                  oracle_start=FALSE,nstarts=1L,maxit=1000L,
                                  inference=TRUE,verbose=TRUE,max_id_rows=12000L,
                                  nkeep=4L,start_maxit=20L,start_scale=1,polish=TRUE,nthreads=1L,
                                  posterior_method="pairwise") {
  dat<-simulate_latent_covariates(n,seed,scenario)
  args<-list(X=dat$X,ics=dat$ics,factor_covariates=dat$x,categories=rep(4L,ncol(dat$X)),
             tol=1e-9,seed=seed,max_id_rows=max_id_rows,posterior_method=posterior_method)
  # This is an evaluation at the true parameter vector, not an estimated fit.
  oracle<-do.call(PMLCFAEFA::pml_fit,c(args,list(model=dat$oracle_model,
      maxit=0L,nstarts=1L,inference=FALSE,verbose=FALSE)))
  fit<-do.call(PMLCFAEFA::pml_fit,c(args,list(
      model=if(oracle_start)dat$oracle_model else dat$model,
      nstarts=nstarts,maxit=maxit,inference=inference,verbose=verbose,
      nkeep=nkeep,start_maxit=start_maxit,start_scale=start_scale,polish=polish,nthreads=nthreads)))
  tab<-fit$structure$parameter_table
  i<-which(tab$report&!tab$fixed)
  i<-i[!duplicated(tab$id[i])]
  nm<-tab$name[i]
  W<-fit$wald_all[match(nm,fit$wald_all$name),]
  true<-oracle$wald_all$est[match(nm,oracle$wald_all$name)]
  stopifnot(!anyNA(nm),length(nm)==66L,all(is.finite(true)))
  comparison<-data.frame(parameter=nm,true=true,estimate=W$est,se=W$se,
      error=W$est-true,ci_low=W$ci_low,ci_high=W$ci_high,
      covered=W$ci_low<=true&W$ci_high>=true)
  classification<-rbind(
    oracle=.latent_class_metrics(oracle$posterior$probabilities[,"EFA"],dat$z),
    estimated=.latent_class_metrics(fit$posterior$probabilities[,"EFA"],dat$z))
  diag<-list(true=oracle$diagnostics$theorem_conditions,
             estimated=fit$diagnostics$theorem_conditions,
             true_rank=oracle$diagnostics$identification,
             estimated_rank=fit$diagnostics$identification)
  if(verbose){
    print(diag$true$structural);print(diag$true$evaluated)
    print(diag$estimated$evaluated)
    print(data.frame(logCL_true=oracle$loglik,logCL_fit=fit$loglik,
        true_rank=diag$true_rank$rank,estimated_rank=diag$estimated_rank$rank,
        npar=fit$dims$npar,conv=fit$conv,inference=fit$diagnostics$inference_valid,
        actual_EFA=sum(dat$z==0)))
    print(comparison,row.names=FALSE,digits=4)
    print(classification,digits=4)
  }
  list(data=dat,oracle=oracle,fit=fit,comparison=comparison,
       classification=classification,diagnostics=diag)
}

plot_latent_covariates <- function(result){
  d<-result$data;fit<-result$fit;oracle<-result$oracle
  z<-factor(d$z,levels=c(1,0),labels=c("CFA","EFA"))
  old<-par(no.readonly=TRUE);on.exit(par(old))
  par(mfrow=c(2,2))
  boxplot(oracle$posterior$probabilities[,"EFA"]~z,ylim=c(0,1),
          col=c("steelblue","tomato"),main="Oracle classification",ylab="EFA probability")
  abline(h=.5,lty=2)
  boxplot(fit$posterior$probabilities[,"EFA"]~z,ylim=c(0,1),
          col=c("steelblue","tomato"),main="Estimated classification",ylab="EFA probability")
  abline(h=.5,lty=2)
  plot(d$pi,fit$posterior$prior[,"CFA"],xlim=c(0,1),ylim=c(0,1),
       xlab="True CFA mixing probability",ylab="Estimated probability",pch=16,cex=.5)
  abline(0,1,col="red")
  plot(result$comparison$true,result$comparison$estimate,pch=16,
       xlab="True parameters",ylab="Estimated parameters")
  abline(0,1,col="red")
}

if(sys.nframe()==0L) {
  library(PMLCFAEFA)
  n<-as.integer(Sys.getenv("PML_N","2000"))
  B<-as.integer(Sys.getenv("PML_B","1"))
  scenario<-Sys.getenv("PML_SCENARIO","strong")
  ns<-as.integer(Sys.getenv("PML_STARTS","1"))
  maxit<-as.integer(Sys.getenv("PML_MAXIT","1000"))
  inf<-Sys.getenv("PML_INFERENCE","TRUE")=="TRUE"
  polish<-Sys.getenv("PML_POLISH","TRUE")=="TRUE"
  oracle_start<-Sys.getenv("PML_ORACLE_START","FALSE")=="TRUE"
  rows<-list()
  for(b in seq_len(B)){
    cat("\nReplication",b,"of",B,"scenario",scenario,"\n")
    fit<-tryCatch(run_latent_covariates(n=n,seed=1000L+b,scenario=scenario,
      oracle_start=oracle_start,nstarts=ns,maxit=maxit,inference=inf,verbose=FALSE,polish=polish,
      max_id_rows=if(maxit<10L)2400L else 12000L),error=function(e)e)
    if(inherits(fit,"error")){
      rows[[b]]<-data.frame(replication=b,scenario=scenario,parameter=NA_character_,
        true=NA_real_,estimate=NA_real_,se=NA_real_,error=NA_real_,ci_low=NA_real_,ci_high=NA_real_,
        covered=NA,converged=FALSE,inference=FALSE,status=conditionMessage(fit))
      if(maxit<10L)stop(conditionMessage(fit))
    } else {
      rows[[b]]<-cbind(replication=b,scenario=scenario,fit$comparison,
        converged=fit$fit$conv==0L,inference=fit$fit$diagnostics$inference_valid,status=fit$fit$message)
      print(fit$classification)
      print(c(true_rank=fit$diagnostics$true_rank$rank,estimated_rank=fit$diagnostics$estimated_rank$rank,
              npar=fit$fit$dims$npar,conv=fit$fit$conv))
      if(maxit<10L)stopifnot(fit$diagnostics$true_rank$rank==66L,
                            all(fit$diagnostics$true$structural),
                            isTRUE(fit$diagnostics$true$evaluated["all_pairwise_rank_conditions"]))
    }
    write.csv(do.call(rbind,rows),"latent_covariates_results.csv",row.names=FALSE)
  }
  results<-do.call(rbind,rows)
  good<-results[!is.na(results$parameter)&results$converged&results$inference,]
  if(B>=2L&&nrow(good)){
    sm<-do.call(rbind,lapply(split(good,good$parameter),function(x)data.frame(
      parameter=x$parameter[1],true=x$true[1],valid=nrow(x),
      error=mean(x$error),RMSE=sqrt(mean(x$error^2)),coverage=mean(x$covered),
      empirical_SD=sd(x$estimate),mean_SE=mean(x$se))))
    write.csv(sm,"latent_covariates_summary.csv",row.names=FALSE)
  }
}
