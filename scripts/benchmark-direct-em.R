args <- commandArgs(trailingOnly=TRUE)
mode <- args[1]
library(PMLCFAEFA)
stopifnot(requireNamespace("pbivnorm",quietly=TRUE))
e <- new.env(parent=asNamespace("PMLCFAEFA"))
source("Rpkg/R/PMLdirect.R",local=e)
source("Rpkg/R/PMLcfaefa.R",local=e)

if (mode=="prepare") {
  n <- as.integer(args[2]); p <- as.integer(args[3]); sep <- args[4]
  rep <- as.integer(args[5]); path <- args[6]
  set.seed(91702+1000L*n+20L*p+100L*(sep=="strong")+rep)
  q <- 2L; K <- 1L; c <- 4L
  ics <- cbind(intercept=1,x1=rbinom(n,1,.5),x2=rbinom(n,1,.5))
  L_str <- cbind(as.integer(seq_len(p)<=p/2),as.integer(seq_len(p)>p/2))
  lc <- runif(p,.8,1.3)
  rho <- if (sep=="weak") .8 else .35
  Phi <- matrix(c(1,rho,rho,1),2,2)
  le <- if (sep=="weak") runif(p,.65,1.05) else
    runif(p,.55,.95)*rep_len(c(1,-1),p)
  psi <- runif(p,.9,1.5)
  kappa <- if (sep=="weak") -.1 else -1
  beta <- c(.7,-.8,.4)
  tau <- cbind(runif(p,-1.2,-.8),runif(p,.05,.35),runif(p,1.1,1.5))
  te <- tau[,3]+if (sep=="weak") .1 else runif(p,.35,.65)
  tauE <- cbind(tau[,1:2],te)
  label <- rbinom(n,1,plogis(ics%*%beta))
  etaC <- matrix(rnorm(n*q),n,q)%*%chol(Phi)
  etaE <- rnorm(n,kappa)
  yc <- etaC%*%t(L_str*lc)+matrix(rnorm(n*p),n,p)
  ye <- outer(etaE,le)+sweep(matrix(rnorm(n*p),n,p),2,sqrt(psi),"*")
  X <- sapply(seq_len(p),function(j) as.integer(ifelse(label==1L,
    findInterval(yc[,j],tau[j,])+1L,findInterval(ye[,j],tauE[j,])+1L)))
  pr <- e$.pml_direct_problem(X,q,K,c,ics,L_str)
  truth <- c(tau,lc,rho,te,le,psi,kappa,beta)
  v0 <- if (rep%%2L==1L) pr$init() else pr$encode(truth)+rnorm(pr$npar,0,.12)
  theta0 <- pr$eval(v0,details=TRUE)$theta
  stopifnot(all(is.finite(theta0)))
  saveRDS(list(X=X,ics=ics,L_str=L_str,q=q,K=K,c=c,n=n,p=p,sep=sep,rep=rep,
    scenario=paste(n,p,sep,sep="_"),
    start_type=if (rep%%2L==1L) "data_driven" else "perturbed_truth",
    truth=truth,theta0=theta0,label=label),path)
  quit(save="no",status=0)
}

stopifnot(mode=="fit")
d <- readRDS(args[2]); method <- args[3]; path <- args[4]
stopifnot(method %in% c("em","direct"))
pr <- e$.pml_direct_problem(d$X,d$q,d$K,d$c,d$ics,d$L_str)
truth <- pr$eval(pr$encode(d$truth),details=TRUE)
initial <- pr$eval(pr$encode(d$theta0),details=TRUE)
scale <- d$n*pr$M
rmse <- function(a,b) sqrt(mean((a-b)^2))
opts <- list(X=d$X,q=d$q,K=d$K,c=d$c,ics=d$ics,L_str=d$L_str,
  latentmeans=1,fixthrehsolds=0,tol=if(method=="em") 1e-8 else 1e-10,
  replix=1L,maxNumRestart=1L,fast=TRUE,verbose=FALSE,seed=1337L)
callfit <- function(theta,maxit,options=opts) {
  options$parametr <- theta
  options$maxit <- maxit
  if (method=="em") do.call(PMLCFAEFA::PMLcfaefa,options)
  else do.call(e$PMLcfaefa,c(options,list(method="direct")))
}
warm <- opts
warm$X <- d$X[seq_len(min(30L,d$n)),,drop=FALSE]
warm$ics <- d$ics[seq_len(min(30L,d$n)),,drop=FALSE]
warm_secs <- system.time(try(suppressWarnings(callfit(d$theta0,1L,warm)),silent=TRUE))["elapsed"]
clock <- proc.time()[["elapsed"]]
result <- data.frame(scenario=d$scenario,n=d$n,p=d$p,separation=d$sep,
  replication=d$rep,start_type=d$start_type,method=method,status="running",
  elapsed=0,warmup=as.numeric(warm_secs),blocks=0L,iterations_budget=0L,
  logCL_initial=-initial$value,logCL=-initial$value,
  score_scaled=NA_real_,max_score=NA_real_,native_code=NA_integer_,
  objective_delta=NA_real_,prob_delta=NA_real_,resp_delta=NA_real_,
  boundary_count=NA_integer_,prob_rmse=NA_real_,mixweight_rmse=NA_real_,
  beta_rmse=NA_real_,logCL_truth=-truth$value,error="")
checkpoint <- function(status) {
  result$status <<- status
  result$elapsed <<- proc.time()[["elapsed"]]-clock
  write.csv(result,paste0(path,".tmp"),row.names=FALSE)
  file.rename(paste0(path,".tmp"),path)
}
checkpoint("running")
theta <- d$theta0
previous <- -initial$value
stalled <- 0L
nblocks <- if(method=="em") 40L else 4L
blocksize <- if(method=="em") 25L else 3000L
for (b in seq_len(nblocks)) {
  fit <- tryCatch(suppressWarnings(callfit(theta,blocksize)),error=function(e) e)
  result$blocks <- b
  result$iterations_budget <- b*blocksize
  if (inherits(fit,"error")) {
    result$error <- conditionMessage(fit); checkpoint("fit_error"); break
  }
  if (length(fit$raw)!=pr$npar+4*d$n*pr$M+3L || any(!is.finite(fit$raw))) {
    checkpoint("invalid_raw"); break
  }
  theta <- fit$raw[seq_len(pr$npar)]
  v <- tryCatch(pr$encode(theta),error=function(e) e)
  if (inherits(v,"error")) {
    result$error <- conditionMessage(v); checkpoint("inadmissible"); break
  }
  if (any(v<pr$lower-1e-7|v>pr$upper+1e-7)) {
    checkpoint("outside_common_bounds"); break
  }
  a <- pr$eval(v,details=TRUE)
  low <- v<=pr$lower+1e-7; high <- v>=pr$upper-1e-7
  pg <- a$gradient
  pg[low & pg>0] <- 0; pg[high & pg<0] <- 0
  result$logCL <- -a$value
  result$max_score <- max(abs(pg))
  result$score_scaled <- result$max_score/scale
  result$native_code <- fit$status_code
  result$boundary_count <- sum(low|high)
  result$prob_rmse <- rmse(c(a$probC,a$probE),c(truth$probC,truth$probE))
  result$mixweight_rmse <- rmse(a$pi,truth$pi)
  result$beta_rmse <- rmse(tail(theta,ncol(d$ics)),tail(d$truth,ncol(d$ics)))
  pl <- array(fit$raw[pr$npar+seq_len(2*d$n*pr$M)],c(d$n,2L,pr$M))
  T <- array(fit$raw[pr$npar+2*d$n*pr$M+seq_len(2*d$n*pr$M)],c(d$n,2L,pr$M))
  pc <- matrix(a$probC[pr$cell],d$n,pr$M)*a$pi[pr$grp]
  pe <- matrix(a$probE[pr$cell],d$n,pr$M)*(1-a$pi[pr$grp])
  native_ll <- sum(log(apply(pl,c(1,3),sum)))
  result$objective_delta <- abs(native_ll-result$logCL)
  result$prob_delta <- max(abs(pl[,1,]-pc),abs(pl[,2,]-pe))
  result$resp_delta <- max(abs(T[,1,]-pc/(pc+pe)),abs(T[,2,]-pe/(pc+pe)))
  if (result$objective_delta>1e-7*scale || result$prob_delta>1e-7 ||
      result$resp_delta>1e-6) {checkpoint("equivalence_failed"); break}
  if (result$logCL<previous-1e-6) {checkpoint("decreased_objective"); break}
  if (result$score_scaled<=1e-6) {checkpoint("converged"); break}
  stalled <- if (result$logCL-previous<=1e-8) stalled+1L else 0L
  previous <- result$logCL
  if (stalled>=2L) {checkpoint("stalled"); break}
  if (proc.time()[["elapsed"]]-clock>=180) {checkpoint("soft_time_limit"); break}
  checkpoint(if (b==nblocks) "iteration_limit" else "running")
}
print(result)
