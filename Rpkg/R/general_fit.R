# General estimator and the structured R result.
pml_fit <- function(X, model, ics=matrix(1,nrow(X),1L),
                    categories=NULL, missing=c("pairwise","listwise"),
                    tol=1e-9,maxit=1000L,inner_maxit=1000L,gtol=NULL,
                    nstarts=1L,start=NULL,seed=NULL,verbose=FALSE,
                    fast=TRUE,fast_gradient=TRUE,fast_estep=TRUE,
                    inference=TRUE,level=.95,max_id_rows=50000L,
                    factor_covariates=NULL,nkeep=4L,start_maxit=20L,start_scale=1,
                    polish=TRUE,nthreads=1L,
                    posterior_method=c("joint","pairwise"),posterior_maxpts=25000L,
                    posterior_abseps=1e-10,posterior_releps=1e-6) {
  call <- match.call()
  missing <- match.arg(missing)
  posterior_method <- match.arg(posterior_method)
  scalar_num <- function(x) is.numeric(x)&&length(x)==1L&&is.finite(x)&&x>0
  scalar_int <- function(x) scalar_num(x)&&x==floor(x)&&x<=.Machine$integer.max
  scalar_flag <- function(x) is.logical(x)&&length(x)==1L&&!is.na(x)
  if (!scalar_num(tol) || (!is.null(gtol) && !scalar_num(gtol)) ||
      !(is.numeric(maxit)&&length(maxit)==1L&&is.finite(maxit)&&maxit>=0&&maxit==floor(maxit)&&maxit<=.Machine$integer.max) ||
      !all(vapply(list(inner_maxit,nstarts,max_id_rows,nkeep,start_maxit,nthreads,posterior_maxpts),scalar_int,logical(1))) ||
      !all(vapply(list(verbose,fast,fast_gradient,fast_estep,inference,polish),scalar_flag,logical(1))) ||
      !scalar_num(posterior_abseps)||!scalar_num(posterior_releps)||!scalar_num(start_scale)||!scalar_num(level)||level>=1)
    stop("Invalid numerical or logical control arguments.")
  if(maxit==0L&&(inference||nstarts!=1L))stop("For evaluation at the start without estimation, use maxit=0, inference=FALSE and nstarts=1.")
  if (!is.null(seed) && (!is.numeric(seed)||length(seed)!=1L||
      !is.finite(seed)||seed<0||seed!=floor(seed)||seed>.Machine$integer.max))
    stop("seed must be NULL or a nonnegative integer.")
  tm <- proc.time()[["elapsed"]]
  D <- .pml_prepare_data(X,ics,categories,missing,factor_covariates)
  C <- .pml_compile(model,D)
  b_ids<-unique(C$ids[C$ranges$beta]); b_ids<-b_ids[b_ids>0L]
  if(any(b_ids%in%C$ids[-C$ranges$beta]))stop('Mixing coefficients cannot share free equality labels with measurement parameters.')
  if (!is.null(start)) {
    if (!is.numeric(start)||length(start)!=length(C$a)||any(!is.finite(start)))
      stop("start must be a finite vector on the optimization scale.")
    if (!is.null(names(start))) {
      if (!setequal(names(start),names(C$a))||anyDuplicated(names(start)))
        stop("start names must match the optimization parameters.")
      start <- start[names(C$a)]
    }
    C$a[] <- start
  }
  n <- nrow(D$X);p <- ncol(D$X);d <- length(C$a);ns <- nrow(C$tab)
  X0 <- D$X;X0[is.na(X0)]<-0
  pred <- unlist(lapply(C$pred,function(x)c(length(x),x)),use.names=FALSE)
  request <- as.double(c(20301,n,p,C$q,C$K,ncol(D$ics),d,ns,
    maxit,inner_maxit,nstarts,if(is.null(seed)) -1 else seed,ncol(D$fc),
    tol,if(is.null(gtol)) -1 else gtol,fast,fast_gradient,fast_estep,verbose,inference,max_id_rows,
    D$c,as.vector(X0),as.vector(D$ics),as.vector(D$fc),C$ids,C$fixed,C$kinds,C$lo,C$hi,
    length(C$order),C$order,pred,C$cholmode,C$a,nkeep,start_maxit,start_scale,polish,nthreads))
  .pmlr_initialize()
  raw <- .Call(C_pmlr_general,request)
  pos <- 1L
  take <- function(m) {
    if (m<0||pos+m-1>length(raw)) stop("Invalid compiled general result.")
    ix <- if(m) seq.int(pos,length.out=m) else integer()
    pos <<- pos+m
    raw[ix]
  }
  header <- take(16L)
  if (header[1]!=20301) stop("Incompatible compiled general result.")
  conv<-as.integer(header[2]);ll<-header[3]
  nit<-as.integer(header[4]);best_start<-as.integer(header[5]);attempted<-as.integer(header[6])
  rank<-as.integer(header[7]);id_complete<-as.logical(header[8])
  nt<-as.integer(header[9]);ni<-as.integer(header[10]);nsv<-as.integer(header[11])
  nr<-as.integer(header[12]);np<-as.integer(header[13])
  a<-setNames(take(d),C$names_opt)
  b<-setNames(take(ns),C$tab$name)
  grad<-setNames(take(d),C$names_opt)
  J<-matrix(take(ns*d),ns,d,dimnames=list(C$tab$name,C$names_opt))
  H<-matrix(take(d*d),d,d,dimnames=list(C$names_opt,C$names_opt))
  S<-matrix(take(nr*d),nr,d,dimnames=list(NULL,C$names_opt))
  post<-matrix(take(n*np),n,np)
  trace<-take(nt);inner<-as.logical(take(ni));sv<-take(nsv)
  starts<-as.data.frame(matrix(take(attempted*7L),attempted,7L))
  names(starts)<-c('start','initial_loglik','preliminary_loglik','final_loglik','status','polish_status','iterations')
  if(pos!=length(raw)+1L||np!=ncol(D$pairs)) stop("Compiled result dimensions disagree.")
  natural<- .pml_decode_output(b,C,D)
  r<-which(C$tab$report);par<-b[r];Jr<-J[r,,drop=FALSE]
  info <- .pml_sandwich(H,S,conv,rank,d,inference)
  if (inference && header[16]!=0) info$reason <- "Nondifferentiable active shared-threshold ordering at the estimate"
  V <- if(info$valid) Jr%*%info$vcov%*%t(Jr) else matrix(NA_real_,length(r),length(r))
  dimnames(V)<-list(names(par),names(par))
  fixed<-C$tab$fixed[r]
  se<-sqrt(pmax(0,diag(V)));se[fixed]<-0
  if (any(fixed)) { V[fixed,]<-0;V[,fixed]<-0 }
  wald<- .pml_wald_table(par,se,C$tab[r,],level,info$valid)
  corout<- .pml_correlation_output(natural,C,b,J,info,level)
  std<- .pml_standardize(natural)
  colnames(post)<-apply(D$pairs,2,function(z)paste(colnames(D$X)[z],collapse=":"))
  rownames(post)<-rownames(D$X)
  post[!is.finite(post)]<-NA_real_
  prior<-plogis(drop(D$ics%*%natural$beta))
  meanpost<-rowMeans(post,na.rm=TRUE)
  ppost<-cbind(CFA=meanpost,EFA=1-meanpost)
  joint<-if(posterior_method=="joint") .pml_joint_posterior(D,natural,posterior_maxpts,posterior_abseps,posterior_releps) else NULL
  if(!is.null(joint)&&any(joint$unreliable))warning('Some joint posterior integrations did not meet the requested accuracy; inspect posterior$integration.',call.=FALSE)
  messages<-c("EM and separated M-step converged","Maximum EM iterations reached",
              "BFGS or feasibility failure","Observed composite likelihood decreased",
              "EM stopped without a sufficiently small observed score or converged M-step")
  message<-if(polish && maxit>0L) {if(conv==0L) "Direct BFGS converged" else "Direct BFGS did not converge"} else if(maxit==0L) "Evaluation at starting parameters (no estimation)" else if(conv%in%0:4) messages[conv+1L] else "Unknown convergence code"
  eig <- lapply(natural[c("CFA","EFA")],function(M) list(
      Phi=eigen(M$Phi,symmetric=TRUE,only.values=TRUE)$values,
      Psi=eigen(M$Psi,symmetric=TRUE,only.values=TRUE)$values,
      Sigma=eigen(M$Sigma,symmetric=TRUE,only.values=TRUE)$values))
  diagnostics<-list(converged=conv==0L,inner_convergence=inner,
    final_gradient_norm=max(abs(grad)),gradient_norm_per_subject=max(abs(grad))/n,
    identification=list(rank=rank,
      nfree=d,full_rank=rank==d,complete=id_complete,singular_values=sv,
      interpretation=if(rank==d) "Full rank at fitted parameters" else
        if(id_complete) "Numerical rank deficient on observed covariate profiles; not proof of structural nonidentification" else "Rank not established on sampled profiles; increase max_id_rows"),
    hessian_condition=info$condition,covariance_eigenvalues=eig,
    theorem_conditions=.pml_theorem_conditions(natural,C,D),
    nonsmooth_threshold_chart=as.logical(header[16]),
    inference_valid=info$valid,inference_reason=info$reason,
    stationarity_tolerance=if(is.null(gtol))1e-8 else gtol,
    stationarity_scale="Observed composite score divided by retained subject count",
    posterior_unreliable=if(is.null(joint))NULL else sum(joint$unreliable),
    covariance_charts=setNames(ifelse(C$cholmode,"Cholesky","natural entries / PD check"),
      c("CFA.Phi","CFA.Psi","EFA.Phi","EFA.Psi")),
    warnings=c(if(rank<d) "Local identification was not established",
      if(missing=="pairwise"&&anyNA(D$X)) "Available pairs are used; consistency under MAR is not guaranteed.",
      if(conv!=0L) message,if(inference&&!info$valid)info$reason))
  fit<-structure(list(call=call,conv=conv,message=message,loglik=ll,negloglik=-ll,
    CLAIC=if(info$valid)-2*ll+2*info$effective_df else NA_real_,
    CLBIC=if(info$valid)-2*ll+log(n)*info$effective_df else NA_real_,
    par_opt=a,par=par,par_natural=par,gradient=grad,hessian=H,score_ind=S,
    vcov_opt=info$vcov,se_opt=sqrt(pmax(0,diag(info$vcov))),vcov=V,se=se,
    sandwich=list(bread=info$bread,meat=info$meat,vcov=info$vcov,
                  se=sqrt(pmax(0,diag(info$vcov))),effective_df=info$effective_df,
                  sensitivity=H,valid=info$valid,reason=info$reason),
    godambe=info$godambe,wald_nat=wald[!fixed,,drop=FALSE],wald_all=wald,
    correlations=corout,decode=natural,standardized=std,
    posterior=list(prior=cbind(CFA=prior,EFA=1-prior),
      pairwise_CFA=post,mean_pairwise=ppost,
      joint=if(!is.null(joint))joint$posterior else NULL,
      probabilities=if(!is.null(joint))joint$posterior else ppost,
      integration=if(!is.null(joint))joint else NULL,
      method=if(posterior_method=="joint") "Joint observed-response posterior by numerical normal integration" else "Mean of pair-specific responsibilities; not the joint-response posterior"),
    dims=list(n=n,p=p,q=C$q,K=C$K,categories=D$c,ncov=ncol(D$ics),
              npar=d,npairs=np,n_original=D$n0,nfactor_cov=ncol(D$fc)),
    structure=list(model=model,parameter_table=C$tab,missing=missing,
      used_rows=D$keep,pairs=D$pairs,optimizer="Separated Newton-Raphson / BFGS M-step; optional direct BFGS",
      positive_loading_coordinates="natural strictly positive",
      optim_gradient_override=gtol,
      fast=fast,fast_gradient=fast_gradient,fast_estep=fast_estep),
    timing=list(fit=header[14],inference=header[15],total=proc.time()[["elapsed"]]-tm),
    profile=list(loglik=trace,relative_change=abs(diff(trace))/pmax(1,abs(head(trace,-1L))),
                 iterations=nit,best_start=best_start,
                 attempted_starts=attempted,inner_convergence=inner,starts=starts,
                 best_replicated=sum(is.finite(starts$final_loglik)&abs(starts$final_loglik-ll)/max(1,abs(ll))<=tol)>1L,
                 polish=polish,polish_status=starts$polish_status[match(best_start,starts$start)]),
    diagnostics=diagnostics,
    .internal=list(compiler=C,data=D,natural=b,jacobian=J,level=level)),
    class="pml_general_fit")
  if (verbose && length(diagnostics$warnings)) warning(paste(diagnostics$warnings,collapse="; "),call.=FALSE)
  fit
}

.pml_sandwich <- function(H,S,conv,rank,d,inference) {
  V<-matrix(NA_real_,d,d,dimnames=dimnames(H))
  out<-list(valid=FALSE,reason="Inference not requested",vcov=V,bread=V,
            meat=V,godambe=V,effective_df=NA_real_,condition=NA_real_)
  if(!inference)return(out)
  if(conv!=0L){out$reason<-"Estimator did not converge";return(out)}
  if(rank<d){out$reason<-"Local identification not established";return(out)}
  if(any(!is.finite(H))||any(!is.finite(S))||nrow(S)<2L){
    out$reason<-"Nonfinite sensitivity or scores";return(out)
  }
  H<-(H+t(H))/2
  ev<-eigen(H,symmetric=TRUE,only.values=TRUE)$values
  out$condition<-if(min(ev)>0)max(ev)/min(ev) else Inf
  if(min(ev)<=max(abs(ev))*sqrt(.Machine$double.eps)){
    out$reason<-"Observed sensitivity is not sufficiently positive definite";return(out)
  }
  A<-chol2inv(chol(H));dimnames(A)<-dimnames(H)
  B<-crossprod(S)
  out$bread<-A;out$meat<-B
  if(qr(B)$rank<d||inherits(try(chol(B),silent=TRUE),"try-error")){
    out$reason<-"Individual score variability is rank deficient";return(out)
  }
  V<-A%*%B%*%A;V<-(V+t(V))/2
  if(any(!is.finite(V))||any(diag(V)<0)){
    out$reason<-"Invalid sandwich covariance";return(out)
  }
  G<-tryCatch(chol2inv(chol(V)),error=function(e)matrix(NA_real_,d,d))
  out<-list(valid=TRUE,reason="Regular local inference",vcov=V,bread=A,
    meat=B,godambe=G,effective_df=sum(diag(A%*%B)),condition=out$condition)
  out
}

.pml_wald_table <- function(par,se,tab,level,valid) {
  zcrit<-qnorm((1+level)/2)
  ok<-valid&!tab$fixed&!(tab$kind%in%c(1L,3L))&is.finite(se)&se>0
  z<-rep(NA_real_,length(par));z[ok]<-par[ok]/se[ok]
  pval<-2*pnorm(-abs(z))
  lo<-par-zcrit*se;hi<-par+zcrit*se
  variance<-tab$kind%in%c(1L,3L)&!tab$fixed&is.finite(se)&par>0
  lo[variance]<-exp(log(par[variance])-zcrit*se[variance]/par[variance])
  hi[variance]<-exp(log(par[variance])+zcrit*se[variance]/par[variance])
  data.frame(name=names(par),est=unname(par),se=unname(se),z=z,p=pval,
    ci_low=unname(lo),ci_high=unname(hi),fixed=tab$fixed,
    label=tab$label,parameter_type=c("direct","variance","threshold","positive")[tab$kind+1L],
    wald_zero_ok=ok,stringsAsFactors=FALSE,row.names=NULL)
}

.pml_correlation_output <- function(M,C,b,J,info,level) {
  rows<-list(); jac<-list();values<-numeric()
  for (h in seq_along(C$covariance)) {
    ix<-C$covariance[[h]]$idx; m<-nrow(ix)
    if(m<2L)next
    for(j in seq_len(m-1L))for(i in (j+1L):m){
      k<-ix[i,j];u<-ix[i,i];v<-ix[j,j]
      rho<-b[k]/sqrt(b[u]*b[v])
      deriv<-J[k,]/sqrt(b[u]*b[v])-rho/2*(J[u,]/b[u]+J[v,]/b[v])
      nm<-sub("^phi","cor_phi",sub("^psi","cor_psi",C$tab$name[k]))
      rows[[length(rows)+1L]]<-nm
      values<-c(values,rho)
      jac[[length(jac)+1L]]<-deriv
    }
  }
  if(!length(rows))return(list(table=data.frame(),vcov=matrix(numeric(),0,0)))
  nm<-unlist(rows,use.names=FALSE);A<-do.call(rbind,jac);rownames(A)<-nm
  V<-if(info$valid)A%*%info$vcov%*%t(A) else matrix(NA_real_,length(nm),length(nm))
  dimnames(V)<-list(nm,nm);se<-sqrt(pmax(0,diag(V)))
  fixed<-rowSums(abs(A))==0
  se[fixed]<-0;V[fixed,]<-0;V[,fixed]<-0
  z<-ifelse(info$valid&!fixed&is.finite(se)&se>0,values/se,NA_real_)
  crit<-qnorm((1+level)/2)
  low<-tanh(atanh(values)-crit*se/(1-values^2))
  high<-tanh(atanh(values)+crit*se/(1-values^2))
  list(table=data.frame(name=nm,est=values,se=se,z=z,p=2*pnorm(-abs(z)),
       ci_low=low,ci_high=high,fixed=fixed,row.names=NULL),vcov=V)
}

.pml_standardize <- function(M) {
  lapply(M[c("CFA","EFA")],function(B) {
    sy<-sqrt(diag(B$Sigma));sf<-sqrt(diag(B$Phi))
    list(Lambda=sweep(sweep(B$Lambda,1,sy,"/"),2,sf,"*"),
         Phi=cov2cor(B$Phi),Psi=B$Psi/outer(sy,sy),
         kappa=B$kappa/sf,nu=B$nu/sy,
         B=sweep(B$B,1,sf,"/"),A=sweep(B$A,1,sy,"/"),
         Tau=Map(function(t,s)t/s,B$Tau,sy),Sigma=cov2cor(B$Sigma))
  })
}

# Full posterior uses the observed subvector for incomplete response patterns.
# Integrals are evaluated only after optimization, never in the EM iterations.
.pml_joint_posterior <- function(D,M,maxpts,abseps,releps) {
  n<-nrow(D$X)
  eta<-drop(D$ics%*%M$beta)
  prob<-err<-matrix(NA_real_,n,2L,dimnames=list(rownames(D$X),c("CFA","EFA")))
  msg<-matrix("",n,2L,dimnames=dimnames(prob))
  alg<-mvtnorm::GenzBretz(maxpts=maxpts,abseps=abseps,releps=releps)
  for(i in seq_len(n)) {
    ix<-which(!is.na(D$X[i,]))
    if(!length(ix)){prob[i,]<-1;err[i,]<-0;next}
    for(g in seq_len(2L)) {
      B<-M[[c("CFA","EFA")[g]]]
      lo<-hi<-numeric(length(ix))
      for(h in seq_along(ix)) {
        j<-ix[h];y<-D$X[i,j];tt<-B$Tau[[j]]
        lo[h]<-if(y==1L)-Inf else tt[y-1L]
        hi[h]<-if(y==D$c[j])Inf else tt[y]
      }
      mu<-B$conditional_mu[i,ix]
      S<-B$Sigma[ix,ix,drop=FALSE]
      if(length(ix)==1L) {
        a<-(lo-mu)/sqrt(S[1,1]);b<-(hi-mu)/sqrt(S[1,1])
        prob[i,g]<-if(a>0) pnorm(a,lower.tail=FALSE)-pnorm(b,lower.tail=FALSE) else pnorm(b)-pnorm(a)
        err[i,g]<-0
      } else {
        v<-tryCatch(mvtnorm::pmvnorm(lower=lo,upper=hi,mean=mu,sigma=S,
             algorithm=alg,keepAttr=TRUE,seed=123L),error=function(e)e)
        if(inherits(v,"error")){msg[i,g]<-conditionMessage(v);next}
        prob[i,g]<-as.numeric(v)
        er<-attr(v,"error");err[i,g]<-if(length(er))er else NA_real_
        ms<-attr(v,"msg");msg[i,g]<-if(length(ms))paste(ms,collapse="; ") else ""
      }
    }
  }
  lp<-log(prob[,1L])+plogis(eta,log.p=TRUE)
  lq<-log(prob[,2L])+plogis(eta,lower.tail=FALSE,log.p=TRUE)
  cfa<-plogis(lp-lq)
  cfa[!is.finite(cfa)]<-NA_real_
  out<-cbind(CFA=cfa,EFA=1-cfa);rownames(out)<-rownames(D$X)
  unreliable<-!is.finite(prob)|prob<=0|!is.finite(err)|err>pmax(abseps,releps*prob)
  unreliable[is.na(unreliable)]<-TRUE
  list(posterior=out,probability=prob,absolute_error=err,message=msg,
       unreliable=apply(unreliable,1L,any),maxpts=maxpts,abseps=abseps,releps=releps)
}
