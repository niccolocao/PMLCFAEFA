library(PMLCFAEFA)
stopifnot(PMLR_status()$bundle_present,requireNamespace("pbivnorm",quietly=TRUE))
e <- new.env(parent=asNamespace("PMLCFAEFA"))
source("Rpkg/R/PMLdirect.R",local=e)
source("Rpkg/R/PMLcfaefa.R",local=e)

set.seed(20261229)
n <- 120L; p <- 6L; q <- 2L; K <- 1L; c <- 4L
ics <- cbind(intercept=1, x=rep(0:1,each=n/2))
L_str <- cbind(c(1,1,1,0,0,0),c(0,0,0,1,1,1))
lc <- c(1.05,0.9,1.15,0.95,1.2,0.8)
Phi <- matrix(c(1,0.35,0.35,1),2,2)
le <- c(0.65,-0.6,0.4,-0.5,0.7,-0.45)
psi <- c(1.4,1.6,1.1,1.3,1.5,1.2)
kappa <- -0.5
beta <- c(0.7,-0.8)
tau <- cbind(rep(-0.9,p),rep(0.25,p),rep(1.25,p))
tauE <- cbind(tau[,1:2],c(1.5,1.35,1.6,1.4,1.55,1.5))
z <- stats::rbinom(n,1,stats::plogis(ics%*%beta))
etaC <- matrix(stats::rnorm(n*q),n,q)%*%chol(Phi)
etaE <- stats::rnorm(n,kappa)
yc <- etaC%*%t(L_str*lc)+matrix(stats::rnorm(n*p),n,p)
ye <- outer(etaE,le)+sweep(matrix(stats::rnorm(n*p),n,p),2,sqrt(psi),"*")
X <- matrix(0L,n,p)
for (j in seq_len(p)) {
  X[,j] <- ifelse(z==1L,findInterval(yc[,j],tau[j,])+1L,
                    findInterval(ye[,j],tauE[j,])+1L)
}
pr <- e$.pml_direct_problem(X,q,K,c,ics,L_str)
theta0 <- c(tau,lc,0.35,tauE[,3],le,psi,kappa,beta)
ini <- pr$eval(pr$encode(theta0),details=TRUE)
cat("N =",n,"p =",p,"q =",q,"K =",K,"initial logCL =",-ini$value,"\n")
opts <- list(X=X,q=q,K=K,c=c,ics=ics,L_str=L_str,
  latentmeans=1,fixthrehsolds=0,parametr=theta0,tol=1e-4,
  replix=1L,maxNumRestart=1L,seed=10L,fast=TRUE,verbose=FALSE)
compare_native <- function(fit,label) {
  stopifnot(length(fit$raw)==pr$npar+4*n*pr$M+3L,all(is.finite(fit$raw)))
  theta <- fit$raw[seq_len(pr$npar)]
  pl <- array(fit$raw[pr$npar+seq_len(2*n*pr$M)],c(n,2L,pr$M))
  T <- array(fit$raw[pr$npar+2*n*pr$M+seq_len(2*n*pr$M)],c(n,2L,pr$M))
  ll <- sum(log(apply(pl,c(1,3),sum)))
  v <- pr$encode(theta)
  d <- pr$eval(v,details=TRUE)
  p1 <- matrix(d$probC[pr$cell],n,pr$M)*d$pi[pr$grp]
  p2 <- matrix(d$probE[pr$cell],n,pr$M)*(1-d$pi[pr$grp])
  dp <- max(abs(pl[,1,]-p1),abs(pl[,2,]-p2))
  dT <- max(abs(T[,1,]-p1/(p1+p2)),abs(T[,2,]-p2/(p1+p2)))
  dll <- abs(ll+d$value)
  cat(label,"native logCL",format(ll,digits=16),"direct evaluation",
      format(-d$value,digits=16),"absolute difference",dll,
      "max probability difference",dp,"max responsibility difference",dT,"\n")
  stopifnot(dll<1e-6*n*pr$M,dp<1e-7,dT<1e-6)
  list(logCL=ll,gradient=max(abs(d$gradient)),theta=theta)
}

cat("Fitting direct optimizer from common start.\n")
td <- system.time(fd <- do.call(e$PMLcfaefa,c(opts,list(method="direct",maxit=1500L))))
cat("Direct fit: seconds =",td["elapsed"],"logCL =",fd$logCL,
    "status =",fd$status_code,"max projected gradient =",fd$gradient_max,"\n")
stopifnot(fd$logCL>=-ini$value-1e-7)

cat("Running native EM for one iteration from common start.\n")
t1 <- system.time(f1 <- do.call(PMLCFAEFA::PMLcfaefa,c(opts,list(maxit=1L))))
a1 <- compare_native(f1,"EM one-step")
cat("Native first step (includes compilation/warmup): seconds =",t1["elapsed"],
    "status =",f1$status_code,"gradient =",a1$gradient,"\n")
stopifnot(a1$logCL>=-ini$value-1e-6)

cat("Running native EM from common start, up to 60 iterations.\n")
te <- system.time(fe <- do.call(PMLCFAEFA::PMLcfaefa,c(opts,list(maxit=60L))))
ae <- compare_native(fe,"EM final")
cat("Native EM: seconds =",te["elapsed"],"status =",fe$status_code,
    "logCL =",ae$logCL,"gradient =",ae$gradient,"\n")
cat("Direct minus EM logCL =",fd$logCL-ae$logCL,
    "direct elapsed =",td["elapsed"],"warm EM elapsed =",te["elapsed"],"\n")

cat("Running native EM one step from direct solution.\n")
opts$parametr <- fd$raw[seq_len(pr$npar)]
fcheck <- do.call(PMLCFAEFA::PMLcfaefa,c(opts,list(maxit=1L)))
ac <- compare_native(fcheck,"EM from direct solution")
cat("Change following one EM step at direct solution =",ac$logCL-fd$logCL,"\n")
cat("Native/direct objective and responsibility equivalence checks passed.\n")
