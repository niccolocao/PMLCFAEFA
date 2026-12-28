# General two-class ordinal CFA-EFA model specification.
pml_class <- function(Lambda, Phi, Psi, Tau, kappa = NULL, nu = NULL,
                      labels = list(), start = list(), B = NULL, positive = NULL) {
  Lambda <- as.matrix(Lambda)
  p <- nrow(Lambda)
  k <- ncol(Lambda)
  if (is.null(kappa)) kappa <- rep(0,k)
  if (is.null(nu)) nu <- rep(0,p)
  structure(list(Lambda=Lambda,Phi=as.matrix(Phi),Psi=as.matrix(Psi),
                 Tau=Tau,kappa=kappa,nu=nu,labels=labels,start=start, B=B, positive=positive),
            class="pml_class")
}

pml_model <- function(classes, beta = NULL, beta_labels = NULL, beta_start = NULL) {
  if (!is.list(classes) || length(classes)!=2L ||
      !identical(sort(names(classes)),c("CFA","EFA")) ||
      !all(vapply(classes,inherits,logical(1),"pml_class")))
    stop("Supply exactly two pml_class objects named CFA and EFA.",call.=FALSE)
  structure(list(classes=classes[c("CFA","EFA")],beta=beta,
                 beta_labels=beta_labels,beta_start=beta_start),class="pml_model")
}

# Recognize the orthogonal general-plus-specific pattern without changing the
# parameter interface. Every item has one general and one specific loading.
.pml_bifactor_pattern <- function(mask) {
  k <- ncol(mask)
  if(k<4L || anyNA(mask) || any(rowSums(mask)!=2L)) return(NULL)
  general <- which(colSums(mask)==nrow(mask))
  if(length(general)!=1L) return(NULL)
  specific <- setdiff(seq_len(k),general)
  if(any(colSums(mask[,specific,drop=FALSE])<3L)) return(NULL)
  groups <- lapply(specific,function(f) which(mask[,f]))
  membership <- integer(nrow(mask))
  for(h in seq_along(groups)) membership[groups[[h]]] <- h
  list(general=general,specific=specific,groups=groups,membership=membership)
}

.pml_tau_list <- function(x,c,label,character_mode=FALSE) {
  if (is.matrix(x)) {
    if (length(unique(c))!=1L || !identical(dim(x),c(length(c),c[1]-1L)))
      stop(label,": use a list for item-specific category counts.",call.=FALSE)
    x <- lapply(seq_along(c),function(i) x[i,])
  }
  if (!is.list(x) || length(x)!=length(c) ||
      !identical(as.integer(lengths(x)),as.integer(c-1L)))
    stop(label,": one threshold vector of length categories[i]-1 per item.",call.=FALSE)
  if (character_mode) return(as.character(unlist(x,use.names=FALSE)))
  if (!all(vapply(x,function(v) is.numeric(v)||(is.logical(v)&&all(is.na(v))),logical(1)))) stop(label," must be numeric.")
  as.double(unlist(x,use.names=FALSE))
}

.pml_prepare_data <- function(X,ics,categories,missing,factor_covariates=NULL) {
  X <- as.matrix(X)
  if (!is.numeric(X) || nrow(X)<2L || ncol(X)<2L ||
      any(is.nan(X)) || any(!is.na(X)&(!is.finite(X)|X!=floor(X)|X<1)))
    stop("X must contain integer categories starting at 1, or NA.",call.=FALSE)
  n0 <- nrow(X); p <- ncol(X)
  if (is.null(colnames(X))) colnames(X) <- paste0("y",seq_len(p))
  if (anyDuplicated(colnames(X))) stop("Item names must be unique.")
  if (is.null(categories)) {
    categories <- vapply(seq_len(p),function(j) {
      y <- X[,j]
      if (all(is.na(y))) stop("An entirely missing item requires removal.")
      max(y,na.rm=TRUE)
    },numeric(1))
  }
  if (length(categories)!=p || any(!is.finite(categories)) ||
      any(categories<2|categories!=floor(categories)) ||
      any(vapply(seq_len(p),function(j) any(X[,j]>categories[j],na.rm=TRUE),logical(1))))
    stop("categories must specify the number of categories for each item.")
  categories <- as.integer(categories)
  ics <- as.matrix(ics)
  if (!is.numeric(ics) || nrow(ics)!=n0 || ncol(ics)<1L || any(!is.finite(ics)))
    stop("ics must be a complete numeric design matrix, with one row per subject.")
  if (is.null(colnames(ics))) colnames(ics) <- paste0("x",seq_len(ncol(ics)))
  if (anyDuplicated(colnames(ics))) stop("Covariate names must be unique.")
  if (is.null(factor_covariates)) factor_covariates <- matrix(0,n0,0L)
  fc <- as.matrix(factor_covariates)
  if (!is.numeric(fc) || nrow(fc)!=n0 || any(!is.finite(fc)))
    stop("factor_covariates must be a complete numeric design with one row per subject.")
  if (ncol(fc)) {
    if(is.null(colnames(fc)))colnames(fc)<-paste0("x",seq_len(ncol(fc)))
    if(anyDuplicated(colnames(fc)))stop("Factor covariate names must be unique.")
    if(any(vapply(seq_len(ncol(fc)),function(j)length(unique(fc[,j]))<2L,logical(1))))
      stop("factor_covariates must exclude intercepts and constant columns.")
  }
  if (missing=="listwise") keep <- complete.cases(X) else keep <- rowSums(!is.na(X))>=2L
  X <- X[keep,,drop=FALSE]; ics <- ics[keep,,drop=FALSE]; fc <- fc[keep,,drop=FALSE]
  if (nrow(X)<2L) stop("Insufficient subjects with observed item pairs.")
  pairs <- combn(p,2L)
  pairs <- pairs[,apply(pairs,2,function(z) any(!is.na(X[,z[1]])&!is.na(X[,z[2]]))),drop=FALSE]
  if (!ncol(pairs)) stop("No observed pairs.")
  if(ncol(fc)&&qr(cbind(1,fc))$rank!=ncol(fc)+1L)
    stop("Factor covariates and an intercept must have full column rank among retained rows.")
  list(X=X,ics=ics,fc=fc,c=categories,keep=which(keep),n0=n0,pairs=pairs,missing=missing)
}

.pml_compile <- function(model,D) {
  if (!inherits(model,"pml_model")) stop("model must be a pml_model.")
  p <- ncol(D$X); categories <- D$c; ncov <- ncol(D$ics); nf <- ncol(D$fc)
  items <- colnames(D$X)
  records <- list()
  ranges <- list()
  covariance <- list()
  threshold_sequences <- list()
  add <- function(values,labels,defaults,starts,kind,names,key) {
    if (!is.numeric(values)&&!(is.logical(values)&&all(is.na(values)))) stop(key,": expected numeric values or NA.")
    values <- as.double(values)
    m <- length(values)
    if (length(defaults)!=m || length(kind)!=m || length(names)!=m)
      stop("Internal specification length mismatch: ",key)
    if (any(is.nan(values)) || any(!is.na(values)&!is.finite(values)))
      stop(key,": values must be finite or NA.")
    if (is.null(labels)) labels <- rep(NA_character_,m)
    if (length(labels)!=m) stop(key,": invalid label dimensions.")
    labels <- as.character(labels)
    if (any(!is.na(labels)&!nzchar(labels))) stop(key,": empty labels are not allowed.")
    if (is.null(starts)) starts <- defaults
    if (length(starts)!=m || any(!is.finite(starts))) stop(key,": invalid starting values.")
    idx <- seq_len(m)+sum(lengths(lapply(records,function(x) x$value)))
    records[[length(records)+1L]] <<- data.frame(value=values,label=labels,
        start=as.double(starts),kind=kind,name=names,key=key,stringsAsFactors=FALSE)
    ranges[[key]] <<- idx
    idx
  }
  # The same natural slot order is used by Julia.
  for (g in c("CFA","EFA")) {
    C <- model$classes[[g]]
    k <- ncol(C$Lambda)
    if (nrow(C$Lambda)!=p || k<1L || k>p ||
        !identical(dim(C$Phi),c(k,k)) || !identical(dim(C$Psi),c(p,p)) ||
        length(C$kappa)!=k || length(C$nu)!=p)
      stop(g,": incompatible matrix/vector dimensions.")

    mask <- is.na(C$Lambda)|C$Lambda!=0
    bifactor <- NULL
    if(g=="CFA" && any(rowSums(mask)>1L)) {
      bifactor <- .pml_bifactor_pattern(mask)
      if(is.null(bifactor))
        stop("CFA cross-loadings require an orthogonal bifactor pattern: one general factor, one specific factor per item, at least three specific factors and three indicators per specific factor.")
      if(anyNA(C$Phi)||!all(C$Phi==diag(k))||
         anyNA(C$Psi)||!all(C$Psi==diag(p))||
         anyNA(C$kappa)||any(C$kappa!=0)||
         anyNA(C$nu)||any(C$nu!=0))
        stop("Bifactor CFA requires fixed identity Phi and Psi and zero baseline factor means and item intercepts.")
    }
    if(g=="CFA" && any(colSums(mask)==0L))
      stop("CFA cannot contain empty factors.")
    fac <- colnames(C$Lambda)
    if (is.null(fac)) fac <- paste0("F",seq_len(k))
    if (anyDuplicated(fac)) stop("Factor names must be unique within class.")
    nm <- function(a,b,term) as.vector(outer(a,b,function(x,y) paste0(term,"[",g,",",x,",",y,"]")))
    vecnames <- function(a,term) paste0(term,"[",g,",",a,"]")
    lab <- function(key) C$labels[[key]]
    st <- function(key) C$start[[key]]
    L0 <- matrix(0.65,p,k)
    if (g=="EFA") for (j in seq_len(k)) for (i in seq_len(p))
      L0[i,j] <- (-1)^(i+j)*(0.25+0.07*((i+2*j)%%5))
    pos <- C$positive
    if(is.null(pos))pos<-matrix(FALSE,p,k)
    if(!is.logical(pos)||!identical(dim(pos),c(p,k))||anyNA(pos))
      stop(g,".positive must be a logical matrix matching Lambda.")
    if(any(pos&!is.na(C$Lambda)&C$Lambda<=0))
      stop(g,": positive loadings cannot be fixed to zero or negative values.")

    if(!is.null(bifactor)) {
      anchors <- pos|(!is.na(C$Lambda)&C$Lambda>0)
      if(any(colSums(anchors&mask)<1L))
        stop("Bifactor CFA requires at least one strictly positive loading anchor in every factor.")
      L0[,bifactor$general] <- seq(.6,.9,length.out=p)
      for(h in seq_along(bifactor$specific)) {
        rows <- bifactor$groups[[h]]
        L0[rows,bifactor$specific[h]] <- seq(.75,.35,length.out=length(rows))
      }
    }
    L0[pos]<-abs(L0[pos])
    add(C$Lambda,lab("Lambda"),L0,st("Lambda"),ifelse(as.vector(pos),3L,0L),
        nm(items,fac,"lambda"),paste0(g,".Lambda"))
    for (term in c("Phi","Psi")) {
      A <- C[[term]]
      m <- nrow(A)
      if ((!is.numeric(A)&&!(is.logical(A)&&all(is.na(A)))) || !isTRUE(all.equal(A,t(A),check.attributes=FALSE,tolerance=0)))
        stop(g,".",term,": matrix must be symmetric, including its fixed/free pattern.")
      labs <- lab(term)
      if (is.null(labs)) labs <- matrix(NA_character_,m,m)
      if (!identical(dim(labs),c(m,m))) stop(g,".",term,": invalid labels.")
      labs <- matrix(as.character(labs),m,m)
      for (j in seq_len(m)) for (i in seq_len(j-1L)) {
        x <- labs[i,j]; y <- labs[j,i]
        if (!is.na(x)&&!is.na(y)&&x!=y) stop("Conflicting symmetric labels in ",g,".",term)
        if (is.na(x)&&is.na(y)) {
          # Internal labels cannot collide with user labels.
          x <- paste0("\001",g,".",term,".",i,".",j)
        } else if (is.na(x)) x <- y
        labs[i,j] <- labs[j,i] <- x
      }
      if (any(!is.na(diag(A))&diag(A)<=0)) stop("Fixed variances must be positive.")
      A0 <- matrix(0,m,m);diag(A0)<-if (term=="Phi") 1 else 0.8
      A0[!is.na(A)] <- A[!is.na(A)]
      ss <- st(term)
      if (!is.null(ss) && (!identical(dim(ss),dim(A)) ||
          !isTRUE(all.equal(ss,t(ss),tolerance=0,check.attributes=FALSE))))
        stop("Covariance starting values must be symmetric matrices.")
      kind <- matrix(0L,m,m);diag(kind)<-1L
      rn <- if (term=="Phi") fac else items
      ix <- add(A,labs,A0,ss,as.vector(kind),nm(rn,rn,tolower(term)),paste0(g,".",term))
      covariance[[length(covariance)+1L]] <- list(idx=matrix(ix,m,m),name=paste0(g,".",term))
    }
    tau <- .pml_tau_list(C$Tau,categories,paste0(g,".Tau"))
    taulab <- if (is.null(lab("Tau"))) NULL else .pml_tau_list(lab("Tau"),categories,"Tau labels",TRUE)
    taustart <- if (is.null(st("Tau"))) NULL else .pml_tau_list(st("Tau"),categories,"Tau start")
    taudef <- unlist(lapply(seq_len(p),function(i) {
      count <- tabulate(D$X[!is.na(D$X[,i]),i],nbins=categories[i])+0.5
      qnorm(cumsum(count)[-categories[i]]/sum(count))
    }),use.names=FALSE)
    taunames <- unlist(lapply(seq_len(p),function(i) paste0("tau[",g,",",items[i],",",seq_len(categories[i]-1L),"]")))
    ix <- add(tau,taulab,taudef,taustart,rep(2L,length(tau)),taunames,paste0(g,".Tau"))
    offs <- c(0L,cumsum(categories-1L))
    for (i in seq_len(p)) threshold_sequences[[length(threshold_sequences)+1L]] <- ix[(offs[i]+1L):offs[i+1L]]
    add(C$kappa,lab("kappa"),rep(if(g=="CFA") 0 else .2,k),st("kappa"),rep(0L,k),
        vecnames(fac,"kappa"),paste0(g,".kappa"))
    add(C$nu,lab("nu"),rep(0,p),st("nu"),rep(0L,p),vecnames(items,"nu"),paste0(g,".nu"))
    B <- C$B
    if(is.null(B)) B<-matrix(0,k,nf)
    if(!is.matrix(B)||!identical(dim(B),c(k,nf)))stop(g,".B must be factor by factor-covariate.")
    if(nf) {
      add(B,lab("B"),matrix(0,k,nf),st("B"),rep(0L,k*nf),
          nm(fac,colnames(D$fc),"B"),paste0(g,".B"))
    } else {
      ranges[[paste0(g,".B")]]<-integer()
    }
  }
  beta <- model$beta
  if (is.null(beta)) beta <- rep(NA_real_,ncov)
  if (!is.numeric(beta)||length(beta)!=ncov) stop("beta must match the columns of ics.")
  add(beta,model$beta_labels,c(if (all(D$ics[,1]==1)) log(3) else 0,rep(0,ncov-1L)),
      model$beta_start,rep(0L,ncov),paste0("beta[",colnames(D$ics),"]"),"beta")
  tab <- do.call(rbind,records)
  tab$key_label <- ifelse(is.na(tab$label),paste0("\002",seq_len(nrow(tab))),paste0("\003",tab$label))
  # Fixed entries bearing a shared label anchor every occurrence of that label.
  for (ix in split(seq_len(nrow(tab)),tab$key_label)) {
    fixed <- unique(tab$value[ix][!is.na(tab$value[ix])])
    if (length(fixed)>1L) stop("Conflicting fixed values for label ",tab$label[ix[1L]])
    if (length(fixed)==1L) tab$value[ix] <- fixed
  }
  if (any(tab$kind%in%c(1L,3L)&!is.na(tab$value)&tab$value<=0)) stop("Fixed positive parameters must be strictly positive.")
  free <- is.na(tab$value)
  keys <- unique(tab$key_label[free])
  d <- length(keys)
  if (!d) stop("Specify at least one free parameter.")
  ids <- integer(nrow(tab));ids[free]<-match(tab$key_label[free],keys)
  tab$id <- ids
  tab$fixed <- !free
  kinds <- integer(d);target<-numeric(d); names_opt<-character(d)
  for (id in seq_len(d)) {
    ix <- which(ids==id)
    ki <- unique(tab$kind[ix])
    if (length(ki)!=1L) stop("A free label cannot combine incompatible transformation types: ",tab$label[ix[1]])
    kinds[id] <- ki
    target[id] <- mean(tab$start[ix])
    names_opt[id] <- if (!is.na(tab$label[ix[1]])&&!startsWith(tab$label[ix[1]],"\001"))
      tab$label[ix[1]] else tab$name[ix[1]]
  }
  names_opt <- make.unique(names_opt)
  fixed <- tab$value; fixed[free]<-0
  # Covariance charts: fully free off-diagonal entries use normalized Cholesky;
  # arbitrary equality/zero patterns preserve the exact covariance entries and
  # use a positive-definite feasibility check instead of changing the constraints.
  cholmode <- logical(4L)
  a <- target
  positive_ids<-kinds%in%c(1L,3L)
  if(any(target[positive_ids]<=0))stop("Positive parameters require strictly positive starting values.")
  a[kinds==1L] <- log(target[kinds==1L])
  for (h in seq_along(covariance)) {
    ix <- covariance[[h]]$idx
    m <- nrow(ix)
    idmat <- matrix(ids[ix],m,m)
    off <- idmat[lower.tri(idmat)]
    val <- matrix(fixed[ix],m,m)
    ff <- idmat>0
    val[ff] <- target[idmat[ff]]
    if (inherits(try(chol(val),silent=TRUE),"try-error"))
      stop(covariance[[h]]$name,": initial covariance not positive definite; supply admissible start matrices.")
    if (length(off)&&all(off>0)&&!anyDuplicated(off)&&all(vapply(off,function(x)sum(ids==x)==2L,logical(1)))) {
      cholmode[h] <- TRUE
      U <- t(chol(cov2cor(val)))
      U <- U/diag(U)
      a[off] <- U[lower.tri(U)]
    }
  }
  # Shared threshold labels induce a directed acyclic order graph.
  pred <- replicate(d,integer(),simplify=FALSE)
  succ <- replicate(d,integer(),simplify=FALSE)
  lo <- rep(-Inf,d);hi <- rep(Inf,d)
  for (ix in threshold_sequences) if (length(ix)>1L) {
    for (j in seq_len(length(ix)-1L)) {
      l <- ix[j];u <- ix[j+1L]; il<-ids[l];iu<-ids[u]
      if (il==0L&&iu==0L) {
        if (fixed[l]>=fixed[u]) stop("Fixed thresholds are not strictly ordered.")
      } else if (il==0L) {
        lo[iu] <- max(lo[iu],fixed[l])
      } else if (iu==0L) {
        hi[il] <- min(hi[il],fixed[u])
      } else {
        if (il==iu) stop("Adjacent thresholds cannot share a free label.")
        pred[[iu]] <- unique(c(pred[[iu]],il))
        succ[[il]] <- unique(c(succ[[il]],iu))
      }
    }
  }
  remaining <- which(kinds==2L); order <- integer()
  while (length(remaining)) {
    ready <- remaining[vapply(remaining,function(i) all(pred[[i]] %in% order),logical(1))]
    if (!length(ready)) stop("Cyclic equality/order constraints among thresholds.")
    order <- c(order,ready)
    remaining <- setdiff(remaining,ready)
  }
  for (id in rev(order)) if (length(succ[[id]])) hi[id]<-min(hi[id],hi[succ[[id]]])
  natural <- target
  for (id in order) {
    l <- max(c(lo[id],natural[pred[[id]]]))
    u <- hi[id]
    if (!(l<u)) stop("Incompatible fixed or shared threshold constraints.")
    x <- target[id]
    if (is.finite(l)&&is.finite(u)) {
      frac <- if(x>l&&x<u) (x-l)/(u-l) else .5
      frac <- min(.999,max(.001,frac))
      a[id] <- log(frac/(1-frac));natural[id]<-l+(u-l)*frac
    } else if(is.finite(l)) {
      gap <- if(x>l) x-l else 1
      a[id]<-log(gap);natural[id]<-l+gap
    } else if(is.finite(u)) {
      gap <- if(x<u) u-x else 1
      a[id]<-log(gap);natural[id]<-u-gap
    }
  }
  names(a)<-names_opt
  # Report one element of each symmetric matrix pair, all other natural slots.
  report <- rep(TRUE,nrow(tab))
  for (M in covariance) report[M$idx[upper.tri(M$idx)]]<-FALSE
  tab$report <- report
  list(tab=tab,ranges=ranges,ids=ids,fixed=fixed,kinds=kinds,lo=lo,hi=hi,
       order=order,pred=pred,cholmode=cholmode,a=a,q=ncol(model$classes$CFA$Lambda),
       K=ncol(model$classes$EFA$Lambda),covariance=covariance,
       names_opt=names_opt,model=model)
}

.pml_decode_output <- function(b,C,D) {
  p<-ncol(D$X)
  out<-list()
  for (g in c("CFA","EFA")) {
    k<-if(g=="CFA") C$q else C$K
    get <- function(key) b[C$ranges[[paste0(g,".",key)]]]
    L<-matrix(get("Lambda"),p,k)
    P<-matrix(get("Phi"),k,k)
    R<-matrix(get("Psi"),p,p)
    fac<-colnames(C$model$classes[[g]]$Lambda)
    if(is.null(fac)) fac<-paste0("F",seq_len(k))
    dimnames(L)<-list(colnames(D$X),fac)
    dimnames(P)<-list(fac,fac);dimnames(R)<-list(colnames(D$X),colnames(D$X))
    kappa<-setNames(get("kappa"),fac);nu<-setNames(get("nu"),colnames(D$X))
    Tau<-split(get("Tau"),rep(colnames(D$X),D$c-1L))
    Tau<-Tau[colnames(D$X)]
    mu<-as.vector(nu+L%*%kappa)
    Sigma<-L%*%P%*%t(L)+R
    B<-matrix(get("B"),k,ncol(D$fc),dimnames=list(fac,colnames(D$fc)))
    A<-L%*%B
    factor_mean<-sweep(D$fc%*%t(B),2,kappa,"+")
    conditional_mu<-sweep(factor_mean%*%t(L),2,nu,"+")
    out[[g]]<-list(Lambda=L,Phi=P,Psi=R,Tau=Tau,kappa=kappa,nu=nu,mu=mu,Sigma=Sigma,
                   B=B,A=A,factor_mean=factor_mean,conditional_mu=conditional_mu)
  }
  out$beta<-setNames(b[C$ranges$beta],colnames(D$ics))
  out
}
