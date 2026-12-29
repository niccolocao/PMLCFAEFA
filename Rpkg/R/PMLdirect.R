.pml_direct_agg <- function(x, id, n) {
  ans <- numeric(n)
  if (length(x)) {
    a <- rowsum(matrix(x, ncol = 1L), id, reorder = FALSE)
    ans[as.integer(rownames(a))] <- a[, 1L]
  }
  ans
}

.pml_direct_cdf <- function(x, y, rho) {
  z <- numeric(length(x))
  finite <- is.finite(x) & is.finite(y)
  if (any(finite))
    z[finite] <- pbivnorm::pbivnorm(x[finite], y[finite], rho[finite])
  ix <- is.infinite(x) & x > 0
  iy <- is.infinite(y) & y > 0
  z[ix] <- stats::pnorm(y[ix])
  z[iy] <- stats::pnorm(x[iy])
  z
}

.pml_direct_density <- function(x, y, rho) {
  z <- numeric(length(x))
  ok <- is.finite(x) & is.finite(y)
  r <- rho[ok]
  s <- sqrt(1 - r^2)
  z[ok] <- exp(-0.5 * (x[ok]^2 + ((y[ok] - r*x[ok])/s)^2)) /
    (2*base::pi*s)
  z
}

.pml_direct_segment <- function(x, lo, hi, rho) {
  z <- numeric(length(x))
  ok <- is.finite(x)
  s <- sqrt(1 - rho[ok]^2)
  a <- (lo[ok] - rho[ok]*x[ok])/s
  b <- (hi[ok] - rho[ok]*x[ok])/s
  d <- stats::pnorm(b) - stats::pnorm(a)
  upper <- a > 0
  d[upper] <- stats::pnorm(a[upper], lower.tail=FALSE) -
    stats::pnorm(b[upper], lower.tail=FALSE)
  z[ok] <- stats::dnorm(x[ok])*d
  z
}

.pml_direct_problem <- function(X, q, K, c, ics, L_str) {
  p <- ncol(X); n <- nrow(X); r <- ncol(ics)
  H <- c-1L; J <- c-3L
  s <- q*(q-1L)/2L
  pairs <- t(utils::combn(p, 2L))
  M <- nrow(pairs)
  nec <- p*K-K*(K-1L)/2L
  if (isFALSE(L_str)) {
    L_str <- matrix(0, p, q)
    L_str[cbind(seq_len(p), rep(seq_len(q), each=p/q))] <- 1
  }
  ix2 <- which(row(matrix(0,p,K)) >= col(matrix(0,p,K)))
  ixphi <- if (q > 1L) t(utils::combn(q,2L)) else matrix(integer(),0,2)
  ixchol <- which(lower.tri(matrix(0,q,q)))
  key <- apply(ics,1L,function(z) paste(sprintf("%.17g",z),collapse=":"))
  grp <- match(key,unique(key))
  Ux <- ics[!duplicated(key),,drop=FALSE]
  ng <- nrow(Ux)
  grid <- expand.grid(a=seq_len(c),b=seq_len(c),m=seq_len(M))
  ncells <- nrow(grid)
  grid$j <- pairs[grid$m,1]; grid$h <- pairs[grid$m,2]
  ii <- seq_len(M)
  cell <- sapply(ii,function(m) {
    (m-1)*c*c + (X[,pairs[m,2]]-1L)*c + X[,pairs[m,1]]
  })
  cell <- matrix(cell,n,M)
  code <- rep(as.double(grp-1L),M)*ncells + as.vector(cell)
  ucode <- unique(code)
  cnt <- tabulate(match(code,ucode),nbins=length(ucode))
  og <- as.integer((ucode-1) %/% ncells + 1)
  oc <- as.integer((ucode-1) %% ncells + 1)
  start <- 0L
  take <- function(k) {
    out <- start + seq_len(k)
    start <<- start+k
    out
  }
  it <- take(p*H); il <- take(p); ip <- take(s)
  ie <- take(p*J); iL <- take(nec); iv <- take(p)
  ik <- take(K); ib <- take(r)
  npar <- start

  cumul <- function(base, gap) {
    out <- matrix(base,nrow=p,ncol=ncol(gap)+1L)
    for (j in seq_len(ncol(gap))) out[,j+1L] <- out[,j]+gap[,j]
    out
  }
  decode <- function(v) {
    a <- matrix(v[it],p,H)
    gap <- exp(a[,-1L,drop=FALSE])
    tau <- cumul(a[,1L],gap)
    B <- diag(q); B[ixchol] <- v[ip]
    norms <- sqrt(rowSums(B^2))
    U <- B/norms; Phi <- tcrossprod(U)
    L1 <- L_str*v[il]
    egap <- exp(matrix(v[ie],p,J))
    tau2 <- cbind(tau[,1L],cumul(tau[,2L],egap))
    L2 <- matrix(0,p,K); L2[ix2] <- v[iL]
    psi <- 1e-6+exp(v[iv])
    mu <- as.vector(L2 %*% v[ik])
    list(tau=tau,tau2=tau2,L1=L1,L2=L2,Phi=Phi,U=U,
         norms=norms,gap=gap,egap=egap,psi=psi,mu=mu,
         kappa=v[ik],beta=v[ib],S1=L1%*%Phi%*%t(L1)+diag(p),
         S2=tcrossprod(L2)+diag(psi,p))
  }
  encode <- function(theta) {
    stopifnot(length(theta)==npar,all(is.finite(theta)))
    v <- as.numeric(theta)
    tau <- matrix(theta[it],p,H)
    gaps <- tau[,2:H,drop=FALSE]-tau[,1:(H-1L),drop=FALSE]
    te <- cbind(tau[,2L],matrix(theta[ie],p,J))
    eg <- te[,2:(J+1L),drop=FALSE]-te[,1:J,drop=FALSE]
    if (any(gaps<=0)||any(eg<=0)||any(theta[iv]<=1e-6))
      stop("Direct initialization requires ordered thresholds and residual variances > 1e-6.")
    v[it] <- c(tau[,1L],log(gaps))
    v[ie] <- log(as.vector(eg))
    P <- diag(q)
    if (s) {
      P[ixphi] <- theta[ip]
      P[cbind(ixphi[,2L],ixphi[,1L])] <- theta[ip]
      A <- tryCatch(t(chol(P)),error=function(e) NULL)
      if (is.null(A)) stop("Direct initialization requires a positive definite CFA correlation matrix.")
      v[ip] <- (A/diag(A))[ixchol]
    }
    v[iv] <- log(theta[iv]-1e-6)
    v
  }
  raw_theta <- function(v,d=decode(v)) {
    c(d$tau,v[il],d$Phi[ixphi],d$tau2[,-c(1L,2L),drop=FALSE],
      d$L2[ix2],d$psi,d$kappa,d$beta)
  }
  component <- function(tau, mu, S) {
    sd <- sqrt(diag(S))
    z <- (tau-mu)/sd
    R <- S/outer(sd,sd)
    rho <- R[cbind(grid$j,grid$h)]
    if (any(!is.finite(rho)) || any(abs(rho)>=1))
      stop("Non-finite or singular bivariate correlation.")
    bnd <- cbind(-Inf,z,Inf)
    a <- bnd[cbind(grid$j,grid$a)]
    b <- bnd[cbind(grid$j,grid$a+1L)]
    cc <- bnd[cbind(grid$h,grid$b)]
    dd <- bnd[cbind(grid$h,grid$b+1L)]
    pp <- .pml_direct_cdf(b,dd,rho)-.pml_direct_cdf(a,dd,rho)-
      .pml_direct_cdf(b,cc,rho)+.pml_direct_cdf(a,cc,rho)
    #same clipping convention as bvnP; derivative is zero on clipped cells
    ok <- is.finite(pp) & pp>2.2204e-16 & pp<1
    pr <- pmax(2.2204e-16,pmin(pp,1))
    der <- cbind(-.pml_direct_segment(a,cc,dd,rho),
                  .pml_direct_segment(b,cc,dd,rho),
                 -.pml_direct_segment(cc,a,b,rho),
                  .pml_direct_segment(dd,a,b,rho),
                  .pml_direct_density(b,dd,rho)-.pml_direct_density(a,dd,rho)-
                   .pml_direct_density(b,cc,rho)+.pml_direct_density(a,cc,rho))
    der[!ok,] <- 0
    list(prob=pr,der=der,z=z,sd=sd,rho=rho)
  }
  back_component <- function(a,w) {
    D <- a$der*w
    th <- matrix(0,p,H)
    rows <- c(grid$j,grid$j,grid$h,grid$h)
    cols <- c(grid$a-1L,grid$a,grid$b-1L,grid$b)
    valid <- cols>=1L & cols<=H
    idx <- rows[valid]+(cols[valid]-1L)*p
    th[] <- .pml_direct_agg(as.vector(D[,1:4])[valid],idx,p*H)
    dr <- .pml_direct_agg(D[,5L],grid$m,M)
    sd <- a$sd
    j <- pairs[,1]; h <- pairs[,2]
    rr <- a$rho[seq.int(1L,ncells,by=c*c)]
    dS <- matrix(0,p,p)
    off <- dr/(2*sd[j]*sd[h])
    dS[cbind(j,h)] <- off
    dS[cbind(h,j)] <- off
    diag(dS) <- -rowSums(th*a$z)/(2*sd^2) -
      .pml_direct_agg(dr*rr/(2*sd[j]^2),j,p) -
      .pml_direct_agg(dr*rr/(2*sd[h]^2),h,p)
    list(tau=th/sd,mu=-rowSums(th)/sd,S=dS)
  }
  eval <- function(v,details=FALSE) {
    d <- decode(v)
    A <- component(d$tau,rep(0,p),d$S1)
    E <- component(d$tau2,d$mu,d$S2)
    pi <- stats::plogis(as.vector(Ux%*%d$beta))
    pc <- A$prob[oc]; pe <- E$prob[oc]
    prob <- pi[og]*pc+(1-pi[og])*pe
    ll <- sum(cnt*log(prob))
    ww <- cnt/prob
    gc <- .pml_direct_agg(ww*pi[og],oc,ncells)
    ge <- .pml_direct_agg(ww*(1-pi[og]),oc,ncells)
    gb <- .pml_direct_agg(ww*(pc-pe),og,ng)*pi*(1-pi)
    C1 <- back_component(A,gc)
    C2 <- back_component(E,ge)
    g <- numeric(npar)
    gt <- C1$tau
    gt[,1:2] <- gt[,1:2]+C2$tau[,1:2]
    gt[,2L] <- gt[,2L]+rowSums(C2$tau[,-c(1,2),drop=FALSE])
    a <- matrix(0,p,H)
    a[,1L] <- rowSums(gt)
    for (j in 2:H) a[,j] <- d$gap[,j-1L]*rowSums(gt[,j:H,drop=FALSE])
    g[it] <- as.vector(a)
    for (j in seq_len(J))
      a[,j] <- d$egap[,j]*rowSums(C2$tau[,(j+2L):H,drop=FALSE])
    g[ie] <- as.vector(a[,seq_len(J),drop=FALSE])
    g[il] <- rowSums((2*C1$S%*%d$L1%*%d$Phi)*L_str)
    if (s) {
      Gphi <- crossprod(d$L1,C1$S%*%d$L1)
      GU <- 2*Gphi%*%d$U
      GB <- (GU-d$U*rowSums(GU*d$U))/d$norms
      g[ip] <- GB[ixchol]
    }
    g[iL] <- (2*C2$S%*%d$L2+tcrossprod(C2$mu,d$kappa))[ix2]
    g[iv] <- diag(C2$S)*exp(v[iv])
    g[ik] <- as.vector(crossprod(d$L2,C2$mu))
    g[ib] <- as.vector(crossprod(Ux,gb))
    ans <- list(value=-ll,gradient=-g)
    if (details) {
      ans$theta <- raw_theta(v,d)
      ans$probC <- A$prob
      ans$probE <- E$prob
      ans$pi <- pi
    }
    ans
  }
  init <- function() {
    l <- stats::runif(p,0.65,1.15)
    B <- diag(q); B[ixchol] <- stats::runif(s,-0.2,0.4)
    U <- B/sqrt(rowSums(B^2))
    Phi <- tcrossprod(U)
    L1 <- L_str*l
    sd <- sqrt(diag(L1%*%Phi%*%t(L1)+diag(p)))
    tau <- t(vapply(seq_len(p),function(j) {
      counts <- tabulate(X[,j],nbins=c)+0.5
      stats::qnorm(cumsum(counts)[seq_len(H)]/sum(counts))*sd[j]
    },numeric(H)))
    te <- matrix(0,p,J)
    for (j in seq_len(J))
      te[,j] <- (if (j==1L) tau[,2L] else te[,j-1L])+stats::runif(p,0.3,1.2)
    be <- numeric(r)
    intercept <- which(apply(ics,2L,function(x) all(x==1)))
    if (length(intercept)) be[intercept[1L]] <- stats::qlogis(0.7)
    encode(c(tau,l,Phi[ixphi],te,stats::runif(nec,-0.7,0.7),
             stats::runif(p,0.5,2),stats::runif(K,-0.8,0.8),be))
  }
  #bounds confine only log scales to a broad numerically safe interval
  lower <- rep(-Inf,npar); upper <- rep(Inf,npar)
  logidx <- c(it[-seq_len(p)],ie,iv)
  lower[logidx] <- -25; upper[logidx] <- 25
  list(eval=eval,encode=encode,init=init,npar=npar,cell=cell,grp=grp,
       lower=lower,upper=upper,M=M,ng=ng,ncells=ncells,
       nused=length(ucode),counts=cnt)
}

.pml_direct_fit <- function(X,q,K,c,ics,L_str,tol,maxit,maxNumRestart,
                            replix,parametr,verbose,seed) {
  if (!requireNamespace("pbivnorm",quietly=TRUE))
    stop("method='direct' requires the pbivnorm package. Install it with install.packages('pbivnorm').")
  if (!is.null(seed)) {
    hasseed <- exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
    if (hasseed) saved <- get(".Random.seed",envir=.GlobalEnv)
    on.exit(if (hasseed) assign(".Random.seed",saved,envir=.GlobalEnv)
            else if (exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE))
              rm(".Random.seed",envir=.GlobalEnv),add=TRUE)
    set.seed(seed)
  }
  pr <- .pml_direct_problem(X,q,K,c,ics,L_str)
  custom <- !identical(parametr,FALSE)
  if (custom) {
    initial <- pr$encode(parametr)
    if (any(initial<pr$lower|initial>pr$upper))
      stop("Custom initialization is outside the numerical log-scale bounds.")
    maxNumRestart <- replix <- 1L
  }
  best <- NULL
  bestok <- NULL
  restart <- 0L
  attempts <- 0L
  for (rr in seq_len(maxNumRestart)) {
    restart <- rr-1L
    for (ss in seq_len(replix)) {
      attempts <- attempts+1L
      v0 <- if (custom) initial else pr$init()
      #cache joint objective/gradient evaluations at an identical iterate
      last <- NULL; res <- NULL
      evaluate <- function(v) {
        if (!identical(v,last)) {
          res <<- tryCatch(pr$eval(v),error=function(e) NULL)
          if (is.null(res)||!is.finite(res$value)||any(!is.finite(res$gradient)))
            res <<- list(value=1e100,gradient=numeric(length(v)))
          last <<- v
        }
        res
      }
      f0 <- evaluate(v0)$value
      if (!is.finite(f0)||f0>=1e100) next
      if (verbose) message("Direct start=",attempts," initial logCL=",-f0)
      fit <- tryCatch(stats::optim(v0,function(v) evaluate(v)$value,
        function(v) evaluate(v)$gradient,method="L-BFGS-B",
        lower=pr$lower,upper=pr$upper,
        control=list(maxit=maxit,factr=max(1,tol/(max(1,f0)*.Machine$double.eps)),
                     pgtol=0,trace=if (verbose) 1L else 0L,REPORT=10L)),
        error=function(e) {
          if (verbose) message("Direct optimization failed: ",conditionMessage(e))
          NULL
        })
      if (is.null(fit)||!is.finite(fit$value)||fit$value>=1e100) next
      final <- tryCatch(pr$eval(fit$par),error=function(e) NULL)
      if (is.null(final)||!is.finite(final$value)||any(!is.finite(final$gradient))) next
      fit$value <- final$value
      fit$gradient <- final$gradient
      fit$active_bounds <- which(fit$par<=pr$lower+1e-7|fit$par>=pr$upper-1e-7)
      projected <- final$gradient
      projected[fit$par<=pr$lower+1e-7 & projected>0] <- 0
      projected[fit$par>=pr$upper-1e-7 & projected<0] <- 0
      fit$gradient_max <- max(abs(projected))
      fit$restart <- restart
      if (verbose) message("Direct start=",attempts," logCL=",-fit$value,
        " code=",fit$convergence," max projected gradient=",fit$gradient_max)
      if (is.null(best)||fit$value<best$value) best <- fit
      if (fit$convergence==0L&&(is.null(bestok)||fit$value<bestok$value)) bestok <- fit
    }
    if (!is.null(bestok)) break
  }
  if (is.null(best)) stop("All direct optimization attempts failed.")
  fit <- if (!is.null(bestok)) bestok else best
  ok <- fit$convergence==0L
  d <- pr$eval(fit$par,details=TRUE)
  n <- nrow(X); M <- pr$M
  pl <- array(0,c(n,2L,M)); T <- pl
  for (m in seq_len(M)) {
    pl[,1L,m] <- d$pi[pr$grp]*d$probC[pr$cell[,m]]
    pl[,2L,m] <- (1-d$pi[pr$grp])*d$probE[pr$cell[,m]]
    T[,,m] <- pl[,,m]/rowSums(matrix(pl[,,m],n,2L))
  }
  raw <- c(d$theta,pl,T,if (ok) -fit$value else 0,as.numeric(ok),
           fit$restart)
  if (!ok) warning("Direct optimizer did not report convergence; inspect convergence and gradient_max.")
  if (length(fit$active_bounds))
    warning("Direct optimizer reached numerical log-scale bounds; inspect active_bounds.")
  structure(list(raw=raw,status_code=as.numeric(ok),restart_count=fit$restart,
    n=n,p=ncol(X),q=q,K=K,c=c,method="direct",logCL=-fit$value,
    convergence=fit$convergence,gradient_max=fit$gradient_max,
    active_bounds=fit$active_bounds,optimizer_message=fit$message,
    attempts=attempts,unique_covariate_patterns=pr$ng,used_cells=pr$nused),
    class="pmlcfaefa_fit")
}
