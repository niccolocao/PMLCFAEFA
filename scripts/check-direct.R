options(warn=2)
source("Rpkg/R/PMLdirect.R")
source("Rpkg/R/PMLcfaefa.R")
stopifnot(requireNamespace("pbivnorm",quietly=TRUE))
set.seed(100)
n <- 40L; p <- 6L
X <- matrix(sample(1:4,n*p,replace=TRUE),n,p)
ics <- cbind(1,rep(0:1,each=n/2),rep(c(0,1,1,0),each=n/4))
fd <- function(f,x) {
  vapply(seq_along(x),function(i) {
    h <- 1e-5*max(1,abs(x[i]))
    a <- b <- x
    a[i] <- a[i]+h; b[i] <- b[i]-h
    (f(a)-f(b))/(2*h)
  },numeric(1))
}
for (model in list(c(1L,1L),c(2L,1L),c(3L,2L))) {
  q <- model[1]; K <- model[2]
  pr <- .pml_direct_problem(X,q,K,4L,ics,FALSE)
  v <- pr$init()
  ev <- pr$eval(v,details=TRUE)
  delta <- max(abs(ev$gradient-fd(function(x) pr$eval(x)$value,v)))
  cat("q",q,"K",K,"maximum gradient error",delta,"\n")
  stopifnot(delta<1e-4)
  theta2 <- pr$eval(pr$encode(ev$theta),details=TRUE)$theta
  stopifnot(isTRUE(all.equal(ev$theta,theta2,tolerance=1e-10)))
  mixp <- ev$pi[pr$grp]
  pc <- matrix(ev$probC[pr$cell],n,pr$M)
  pe <- matrix(ev$probE[pr$cell],n,pr$M)
  unaggregated <- sum(log(mixp*pc+(1-mixp)*pe))
  stopifnot(isTRUE(all.equal(unaggregated,-ev$value,tolerance=1e-12)))
  #same probabilities without repeated covariate patterns
  ics2 <- cbind(1,seq_len(n)/n,stats::rnorm(n))
  pr2 <- .pml_direct_problem(X,q,K,4L,ics2,FALSE)
  ev2 <- pr2$eval(v,details=TRUE)
  num2 <- fd(function(x) pr2$eval(x)$value,v)
  delta2 <- max(abs(ev2$gradient-num2))
  if (delta2 >= 1e-4) print(cbind(ev2$gradient,num2))
  cat("continuous covariates: maximum gradient error",delta2,"\n")
  stopifnot(delta2<1e-4)
}
q <- 2L; K <- 1L
pr <- .pml_direct_problem(X,q,K,4L,ics,FALSE)
v0 <- pr$init()
theta0 <- pr$eval(v0,details=TRUE)$theta
fit <- suppressWarnings(PMLcfaefa(X,q=q,K=K,c=4L,ics=ics,method="direct",
  parametr=theta0,maxit=80L,tol=1e-4,seed=10L))
stopifnot(inherits(fit,"pmlcfaefa_fit"),fit$method=="direct",
  length(fit$raw)==pr$npar+4*n*pr$M+3L,
  fit$attempts==1L,fit$restart_count==0L,
  fit$logCL>=-pr$eval(v0)$value-1e-7)
pl <- array(fit$raw[pr$npar+seq_len(2*n*pr$M)],c(n,2L,pr$M))
T <- array(fit$raw[pr$npar+2*n*pr$M+seq_len(2*n*pr$M)],c(n,2L,pr$M))
stopifnot(max(abs(apply(T,c(1,3),sum)-1))<1e-12,
  isTRUE(all.equal(fit$logCL,sum(log(apply(pl,c(1,3),sum))),tolerance=1e-12)))
fit2 <- suppressWarnings(PMLcfaefa(X,q=q,K=K,c=4L,ics=ics,method="direct",
  parametr=theta0,maxit=80L,tol=1e-4,seed=99L))
stopifnot(isTRUE(all.equal(fit$raw,fit2$raw,tolerance=1e-12)))
#default dispatch remains the native EM path
stopifnot(identical(eval(formals(PMLcfaefa)$method)[1L],"em"))
stopifnot(inherits(try(PMLcfaefa(X,q=q,K=K,ics=ics,method="direct",
   latentmeans=0),silent=TRUE),"try-error"))
cat("Direct objective, gradient, format, seed, and dispatch checks passed.\n")
