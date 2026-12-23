coef.pml_general_fit <- function(object,...) object$par
vcov.pml_general_fit <- function(object,...) object$vcov
confint.pml_general_fit <- function(object,parm=NULL,level=.95,...) {
  C<-object$.internal$compiler
  tab<-C$tab[C$tab$report,]
  W<-.pml_wald_table(object$par,object$se,tab,level,object$diagnostics$inference_valid)
  out<-as.matrix(W[,c("ci_low","ci_high")]);rownames(out)<-W$name
  if(is.null(parm))out else out[parm,,drop=FALSE]
}
logLik.pml_general_fit <- function(object,...) {
  # This is explicitly the composite, not the full likelihood.
  structure(object$loglik,df=object$dims$npar,nobs=object$dims$n,
            class=c("pml_composite_logLik","logLik"))
}
AIC.pml_general_fit <- function(object,...,k=2) {
  if(length(list(...)))stop("Use CLAIC separately or anova for nested models.")
  -2*object$loglik+k*object$sandwich$effective_df
}
BIC.pml_general_fit <- function(object,...) {
  if(length(list(...)))stop("Use CLBIC separately or anova for nested models.")
  object$CLBIC
}
CLAIC <- function(fit) fit$CLAIC
CLBIC <- function(fit) fit$CLBIC
parameter_estimates <- function(fit) fit$wald_all
standardized_solution <- function(fit) fit$standardized
check_identification <- function(fit) fit$diagnostics$identification
check_convergence <- function(fit) fit$diagnostics
scores <- function(fit) fit$score_ind
sensitivity <- function(fit) fit$hessian
variability <- function(fit) fit$sandwich$meat
godambe <- function(fit) fit$godambe
print.pml_general_fit <- function(x,...) {
  cat("Ordinal mixture CFA-EFA: pairwise maximum likelihood\n")
  cat("Subjects:",x$dims$n," Items:",x$dims$p," Free parameters:",x$dims$npar,"\n")
  cat("Composite log-likelihood:",format(x$loglik,digits=9),"\n")
  cat("Convergence:",x$message,"\n")
  cat("Local identification:",x$diagnostics$identification$rank,"/",x$dims$npar,"\n",sep="")
  cat("Robust inference:",x$diagnostics$inference_reason,"\n")
  invisible(x)
}
summary.pml_general_fit <- function(object,...) {
  print(object)
  cat("\nCLAIC:",object$CLAIC," CLBIC:",object$CLBIC,"\n")
  print(object$wald_all,row.names=FALSE)
  invisible(object)
}

# Wald tests use contrasts on the reported natural scale; no evaluation of R code.
wald_test <- function(fit,L=NULL,rhs=0) {
  if(is.null(L))return(fit$wald_all)
  if(!isTRUE(fit$diagnostics$inference_valid))stop("Robust inference is not valid for this fit.")
  if(is.vector(L)&&!is.list(L))L<-matrix(L,nrow=1,dimnames=list(NULL,names(L)))
  L<-as.matrix(L)
  if(!is.numeric(L)||any(!is.finite(L))||!nrow(L))stop("L must be a finite numeric contrast matrix.")
  if(!is.null(colnames(L))){
    if(anyDuplicated(colnames(L))||!all(colnames(L)%in%names(fit$par)))stop("Unknown or duplicate contrast names.")
    full<-matrix(0,nrow(L),length(fit$par),dimnames=list(NULL,names(fit$par)))
    full[,colnames(L)]<-L;L<-full
  }
  if(ncol(L)!=length(fit$par))stop("L must match the natural parameter vector.")
  if(length(rhs)==1L)rhs<-rep(rhs,nrow(L))
  if(length(rhs)!=nrow(L)||any(!is.finite(rhs)))stop("Invalid rhs.")
  W<-fit$wald_all
  for(i in seq_len(nrow(L))){
    active<-which(L[i,]!=0)
    if(!length(active)||all(W$fixed[active]))stop("A hypothesis must involve an estimated parameter.")
    if(length(active)==1L&&W$parameter_type[active]%in%c("variance","positive")&&rhs[i]/L[i,active]<=0)
      stop("A zero or negative null for a positive parameter is not a regular Wald hypothesis.")
    if(length(active)==2L&&rhs[i]==0&&all(W$parameter_type[active]=="threshold")&&
       L[i,active[1]]==-L[i,active[2]]){
      # Adjacent or nonadjacent thresholds of the same item cannot coincide.
      stem<-sub(",[0-9]+\\]$","",W$name[active])
      if(stem[1]==stem[2])stop("Equality of strictly ordered thresholds is nonregular.")
    }
  }
  h<-drop(L%*%fit$par)-rhs
  V<-L%*%fit$vcov%*%t(L);V<-(V+t(V))/2
  if(any(!is.finite(V))||qr(V)$rank<nrow(L)||inherits(try(chol(V),silent=TRUE),"try-error"))
    stop("The restriction covariance is singular; hypotheses are redundant or nonregular.")
  stat<-drop(crossprod(h,solve(V,h)))
  data.frame(statistic=stat,df=nrow(L),p_value=pchisq(stat,nrow(L),lower.tail=FALSE),
             method="Robust Wald")
}

# Check nesting on natural slots, not on internal Cholesky coordinates.
.pml_nested <- function(restricted,full) {
  a<-restricted$.internal; b<-full$.internal
  if(!identical(a$data$X,b$data$X)||!identical(a$data$ics,b$data$ics)||!identical(a$data$fc,b$data$fc)||
     !identical(a$data$keep,b$data$keep)||!identical(a$data$c,b$data$c)||
     !identical(a$data$pairs,b$data$pairs)||!identical(a$data$missing,b$data$missing)||
     !identical(a$compiler$tab$name,b$compiler$tab$name))
    stop("Nested comparison requires identical data, observed pairs and natural model dimensions.")
  R<-a$compiler$tab;F<-b$compiler$tab
  for(i in which(F$kind==3L&!F$fixed))if(!(R$kind[i]==3L||(R$fixed[i]&&R$value[i]>0)))
    stop("Restricted model does not preserve a positive loading constraint.")
  for(i in which(F$fixed)){
    if(!R$fixed[i]||R$value[i]!=F$value[i])stop("Restricted model does not preserve a full-model fixed value.")
  }
  same<-function(i,j) {
    if(R$fixed[i]&&R$fixed[j])return(R$value[i]==R$value[j])
    !R$fixed[i]&&!R$fixed[j]&&R$id[i]==R$id[j]
  }
  for(id in unique(F$id[!F$fixed])){
    ix<-which(F$id==id)
    if(length(ix)>1L&&!all(vapply(ix[-1],function(i)same(ix[1],i),logical(1))))
      stop("Restricted model does not preserve a full-model equality.")
  }
  J<-b$jacobian
  rows<-list()
  for(i in which(R$fixed&!F$fixed)) rows[[length(rows)+1L]]<-J[i,]
  for(id in unique(R$id[!R$fixed])){
    ix<-which(R$id==id)
    if(length(ix)>1L)for(j in ix[-1]) rows[[length(rows)+1L]]<-J[j,]-J[ix[1],]
  }
  if(!length(rows))stop("No additional restrictions.")
  A<-do.call(rbind,rows)
  Q<-qr(t(A));rank<-Q$rank
  if(rank!=full$dims$npar-restricted$dims$npar||rank<1L)
    stop("Restrictions are not regular and nested in the fitted coordinates.")
  A[Q$pivot[seq_len(rank)],,drop=FALSE]
}

anova.pml_general_fit <- function(object,...,method=c("mean","moment")) {
  other<-list(...)
  if(length(other)!=1L||!inherits(other[[1]],"pml_general_fit"))stop("Supply exactly two fitted general models.")
  method<-match.arg(method)
  restricted<-object;full<-other[[1]]
  if(restricted$dims$npar>full$dims$npar){tmp<-restricted;restricted<-full;full<-tmp}
  if(!restricted$diagnostics$inference_valid||!full$diagnostics$inference_valid)
    stop("Both models require regular, valid inference.")
  A<-.pml_nested(restricted,full)
  lr<-2*(full$loglik-restricted$loglik)
  if(lr< -1e-6)stop("The full model has lower composite log-likelihood; check optimization.")
  lr<-max(0,lr)
  # Under H0 the ordinary composite LR is a weighted chi-square.
  # Full-model Hessian and score evaluated at the unrestricted estimate:
  # a consistent plug-in under a regular null.
  V<-A%*%full$vcov_opt%*%t(A)
  Hinv<-A%*%full$sandwich$bread%*%t(A)
  U<-chol(Hinv)
  W<-solve(t(U),V)%*%solve(U)
  ev<-eigen((W+t(W))/2,symmetric=TRUE,only.values=TRUE)$values
  if(any(!is.finite(ev))||any(ev<=0))stop("Invalid adjustment eigenvalues.")
  if(method=="mean"){scale<-mean(ev);df<-length(ev)}else{
    scale<-sum(ev^2)/sum(ev);df<-sum(ev)^2/sum(ev^2)
  }
  stat<-lr/scale
  data.frame(logCL_restricted=restricted$loglik,logCL_full=full$loglik,
    LR=lr,scale=scale,statistic=stat,df=df,p_value=pchisq(stat,df,lower.tail=FALSE),
    method=paste(method,"adjusted composite LR (unrestricted plug-in)"))
}

# Rotate an EFA solution only when the proposed rotation preserves all fixed
# values and equality labels. The returned object is descriptive; its original
# inferential output is not relabelled as rotated inference.
rotate <- function(fit,method=c("varimax","oblimin","promax"),rotation=NULL,tolerance=1e-8) {
  E<-fit$decode$EFA;L<-E$Lambda
  if(ncol(L)<2L)stop("At least two exploratory factors are required.")
  if(is.null(rotation)){
    method<-match.arg(method)
    if(method=="varimax")rotation<-stats::varimax(L)$rotmat
    if(method=="promax")rotation<-stats::promax(L)$rotmat
    if(method=="oblimin"){
      if(!requireNamespace("GPArotation",quietly=TRUE))stop("Install GPArotation for oblimin.")
      R<-GPArotation::oblimin(L)
      rotation<-solve(t(R$Th))
    }
  }
  if (length(method)>1L) method<-"custom"
  A<-as.matrix(rotation)
  if(!identical(dim(A),c(ncol(L),ncol(L)))||any(!is.finite(A))||qr(A)$rank<ncol(L))
    stop("rotation must be a finite nonsingular factor transformation.")
  Ai<-solve(A)
  E$Lambda<-L%*%A;E$Phi<-Ai%*%E$Phi%*%t(Ai);E$kappa<-drop(Ai%*%E$kappa)
  E$B<-Ai%*%E$B;E$A<-E$Lambda%*%E$B
  C<-fit$.internal$compiler;b<-fit$.internal$natural
  b[C$ranges[["EFA.Lambda"]]]<-E$Lambda
  b[C$ranges[["EFA.Phi"]]]<-E$Phi
  b[C$ranges[["EFA.kappa"]]]<-E$kappa
  b[C$ranges[["EFA.B"]]]<-E$B
  tab<-C$tab
  if(any(b[tab$kind==3L]<=0))stop("The rotation violates a positive loading constraint.")
  if(any(abs(b[tab$fixed]-tab$value[tab$fixed])>tolerance))
    stop("The rotation violates fixed model constraints.")
  for(id in unique(tab$id[!tab$fixed])){
    x<-b[tab$id==id]
    if(max(x)-min(x)>tolerance)stop("The rotation violates an equality constraint.")
  }
  E$mu<-drop(E$nu+E$Lambda%*%E$kappa)
  E$Sigma<-E$Lambda%*%E$Phi%*%t(E$Lambda)+E$Psi
  E$factor_mean<-sweep(fit$.internal$data$fc%*%t(E$B),2,E$kappa,"+")
  E$conditional_mu<-sweep(E$factor_mean%*%t(E$Lambda),2,E$nu,"+")
  if(!isTRUE(all.equal(E$mu,fit$decode$EFA$mu,tolerance=tolerance))||
     !isTRUE(all.equal(unname(E$Sigma),unname(fit$decode$EFA$Sigma),tolerance=tolerance))||
     !isTRUE(all.equal(unname(E$A),unname(fit$decode$EFA$A),tolerance=tolerance)))
    stop("Rotation did not preserve the implied distribution.")
  list(decode=E,rotation=A,method=if(exists("method"))method[1] else "custom",
       inference="Original fit inference is not automatically rotated.")
}
