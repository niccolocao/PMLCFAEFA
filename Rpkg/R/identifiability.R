# Numerical certificates for the sufficient conditions; not a global ID test.
.pml_rank <- function(A,tol=1e-8) {
  if(!length(A))return(0L)
  s<-svd(A,nu=0,nv=0)$d
  sum(s>tol*max(1,s[1]))
}

.pml_row_deletion <- function(L,tol=1e-8) {
  p<-nrow(L);k<-ncol(L)
  if(p-1L<2L*k)return(FALSE)
  full<-function(i).pml_rank(L[i,,drop=FALSE],tol)==k
  out<-vapply(seq_len(p),function(i) {
    r<-setdiff(seq_len(p),i)
    if(!full(r))return(FALSE)
    a<-r[qr(t(L[r,,drop=FALSE]),LAPACK=TRUE)$pivot[seq_len(k)]]
    if(full(a)&&full(setdiff(r,a)))return(TRUE)
    if(choose(length(r),k)>5000)return(NA)
    a<-combn(r,k)
    any(apply(a,2,function(z)full(z)&&full(setdiff(r,z))))
  },logical(1))
  if(any(!out,na.rm=TRUE))FALSE else if(anyNA(out))NA else TRUE
}

# A CFA representation of a correlation matrix must reproduce every entry
# under the proposed simple structure and have positive uniquenesses.
.pml_cfa_compatible <- function(R,mask,tol=1e-7) {
  p<-nrow(mask);k<-ncol(mask)
  L<-matrix(0,p,k)
  anchor<-integer(k)
  for(f in seq_len(k)){
    ix<-which(mask[,f])
    if(length(ix)<3L)return(NA)
    a<-ix[1];b<-ix[2];c<-ix[3]
    if(abs(R[b,c])<=tol)return(NA)
    v<-R[a,b]*R[a,c]/R[b,c]
    if(v < -tol || v > 1+tol)return(FALSE)
    if(v<=tol || v>=1-tol)return(NA)
    L[a,f]<-sqrt(v)
    L[ix[-1],f]<-R[a,ix[-1]]/L[a,f]
    if(any(abs(L[ix,f])<tol))return(NA)
    if(any(abs(L[ix,f])>1+tol))return(FALSE)
    anchor[f]<-a
  }
  Phi<-diag(k)
  if(k>1)for(f in seq_len(k-1L))for(h in (f+1L):k)
    Phi[f,h]<-Phi[h,f]<-R[anchor[f],anchor[h]]/(L[anchor[f],f]*L[anchor[h],h])
  V<-L%*%Phi%*%t(L)
  if(max(abs((V-R)[lower.tri(R)]))>tol)return(FALSE)
  if(min(eigen(Phi,symmetric=TRUE,only.values=TRUE)$values)<=tol)return(NA)
  TRUE
}

# Recover an admissible nondegenerate orthogonal bifactor representation from
# the correlation matrix. NA denotes an inconclusive/near-boundary result.
.pml_bifactor_compatible <- function(R,mask,tol=1e-7) {
  pat <- .pml_bifactor_pattern(mask)
  if(is.null(pat)) return(NA)
  p <- nrow(mask)
  group <- pat$membership
  triple <- function(R,ix,distinct=FALSE) {
    if(length(ix)<3L) return(integer())
    candidates <- combn(ix,3L)
    good <- apply(candidates,2L,function(z) {
      (!distinct||length(unique(group[z]))==3L) &&
        all(abs(R[z,z][lower.tri(R[z,z])])>tol)
    })
    if(!any(good)) return(integer())
    candidates[,which(good)[1L]]
  }
  z <- triple(R,seq_len(p),TRUE)
  if(!length(z)) return(NA)
  v <- R[z[1],z[2]]*R[z[1],z[3]]/R[z[2],z[3]]
  if(v < -tol || v > 1+tol) return(FALSE)
  if(v<=tol || v>=1-tol) return(NA)
  a <- numeric(p); a[z[1]] <- sqrt(v)
  other <- which(group!=group[z[1]])
  a[other] <- R[z[1],other]/a[z[1]]
  same <- setdiff(which(group==group[z[1]]),z[1])
  a[same] <- R[z[2],same]/a[z[2]]
  T <- R-tcrossprod(a)
  if(any(abs(T[outer(group,group,"!=")])>tol)) return(FALSE)
  b <- numeric(p)
  for(ix in pat$groups) {
    z <- triple(T,ix)
    if(!length(z)) return(NA)
    v <- T[z[1],z[2]]*T[z[1],z[3]]/T[z[2],z[3]]
    if(v < -tol || v > 1+tol) return(FALSE)
    if(v<=tol || v>=1-tol) return(NA)
    b[z[1]] <- sqrt(v)
    rem <- setdiff(ix,z[1])
    b[rem] <- T[z[1],rem]/b[z[1]]
    if(sum(abs(b[ix])>tol)<3L) return(NA)
  }
  if(any(a^2+b^2>1+tol)) return(FALSE)
  if(any(a^2+b^2>=1-tol)) return(NA)
  L <- matrix(0,p,ncol(mask))
  L[,pat$general] <- a
  for(h in seq_along(pat$groups)) {
    ix <- pat$groups[[h]]
    L[ix,pat$specific[h]] <- b[ix]
  }
  V <- tcrossprod(L)
  if(max(abs((V-R)[lower.tri(R)]))>tol) return(FALSE)
  if(.pml_rank(L,tol)<ncol(L)) return(NA)
  TRUE
}

# A rank-q cross-covariance between two disjoint item sets rules out the
# alternative K-factor decomposition whenever K<q.
.pml_bifactor_rank_certificate <- function(L,R,tol=1e-8) {
  p <- nrow(L); q <- ncol(L)
  if(p<2L*q||.pml_rank(L,tol)<q) return(list(rank=NA_integer_,U=integer(),V=integer()))
  full <- function(ix) .pml_rank(L[ix,,drop=FALSE],tol)==q
  check <- function(U) {
    V <- setdiff(seq_len(p),U)
    if(!full(U)||!full(V)) return(NULL)
    V <- V[qr(t(L[V,,drop=FALSE]),LAPACK=TRUE)$pivot[seq_len(q)]]
    r <- .pml_rank(R[U,V,drop=FALSE],tol)
    if(r==q) list(rank=r,U=U,V=V) else NULL
  }
  U <- qr(t(L),LAPACK=TRUE)$pivot[seq_len(q)]
  ans <- check(U)
  if(!is.null(ans)) return(ans)
  if(choose(p,q)<=5000) {
    U <- combn(p,q)
    for(j in seq_len(ncol(U))) {
      ans <- check(U[,j])
      if(!is.null(ans)) return(ans)
    }
  }
  list(rank=NA_integer_,U=integer(),V=integer())
}

.pml_theorem_conditions <- function(M,C,D,tol=1e-8) {
  if(!ncol(D$fc))return(list(applicable=FALSE,reason="No factor covariates supplied."))
  A<-M$CFA;E<-M$EFA;tab<-C$tab;p<-nrow(A$Lambda);q<-ncol(A$Lambda);k<-ncol(E$Lambda)
  ix<-function(g,t)C$ranges[[paste0(g,".",t)]]
  fixed_equal<-function(i,v)all(tab$fixed[i])&&all(tab$value[i]==v)
  la<-ix("CFA","Lambda");le<-ix("EFA","Lambda")
  active<-matrix(!tab$fixed[la]|tab$value[la]!=0,p,q)
  positive<-function(i)tab$kind[i]==3L|(tab$fixed[i]&tab$value[i]>0)
  csign<-all(colSums(matrix(positive(la),p,q)&active)>=1)
  bifactor<-.pml_bifactor_pattern(active)
  esign<-all(positive(matrix(le,p,k)[cbind(seq_len(k),seq_len(k))]))
  CT<-ix("CFA","Tau");ET<-ix("EFA","Tau")
  off<-cumsum(c(0,D$c-1L))
  anchors<-if(all(D$c>=3L))unlist(lapply(seq_len(p),function(j)off[j]+1:2))else integer()
  common<-length(anchors)==2*p&&all(vapply(anchors,function(j) {
    a<-CT[j];b<-ET[j]
    if(tab$fixed[a]&&tab$fixed[b]) return(tab$value[a]==tab$value[b])
    !tab$fixed[a]&&!tab$fixed[b]&&tab$id[a]==tab$id[b]
  },logical(1)))
  psiE<-matrix(ix("EFA","Psi"),p,p)
  phiC<-matrix(ix("CFA","Phi"),q,q)

  cfa_structure<-if(is.null(bifactor)) {
    c(CFA_simple_three=all(rowSums(active)<=1L)&&all(colSums(active)>=3L))
  } else {
    c(CFA_bifactor_three=TRUE,CFA_factor_identity=fixed_equal(ix("CFA","Phi"),as.vector(diag(q))))
  }
  structural<-c(
    categories_at_least_three=all(D$c>=3L),
    cfa_structure,
    CFA_positive_anchors=csign,
    EFA_positive_diagonal=esign,
    EFA_triangular=fixed_equal(matrix(le,p,k)[upper.tri(matrix(le,p,k))],0),
    CFA_factor_variances_one=fixed_equal(diag(phiC),1),
    CFA_residual_identity=fixed_equal(ix("CFA","Psi"),as.vector(diag(p))),
    EFA_factor_identity=fixed_equal(ix("EFA","Phi"),as.vector(diag(k))),
    EFA_residual_diagonal=fixed_equal(psiE[row(psiE)!=col(psiE)],0),
    CFA_zero_baseline=fixed_equal(ix("CFA","kappa"),0),
    zero_item_intercepts=fixed_equal(c(ix("CFA","nu"),ix("EFA","nu")),0),
    common_first_two_thresholds=common)
  same<-ncol(D$ics)==ncol(D$fc)+1L&&all(D$ics[,1]==1)&&
    isTRUE(all.equal(unname(D$ics[,-1,drop=FALSE]),unname(D$fc),tolerance=0))
  pairs<-combn(p,2L)
  beta<-if(same)unname(M$beta[-1])else numeric()
  rankup<-function(V) .pml_rank(rbind(V,beta),tol)>.pml_rank(V,tol)
  pair_table<-data.frame(i=colnames(D$X)[pairs[1,]],j=colnames(D$X)[pairs[2,]],
                          a_CFA=NA,a_EFA=NA,b=NA,passes=NA)
  if(same)for(h in seq_len(ncol(pairs))){
    i<-pairs[,h];ac<-A$A[i,,drop=FALSE];ae<-E$A[i,,drop=FALSE]
    pair_table[h,3:6]<-c(rankup(ac),rankup(ae),.pml_rank(ac-ae,tol)==2L,
     rankup(ac)||rankup(ae)||.pml_rank(ac-ae,tol)==2L)
  }

  rank_certificate<-NULL
  if(is.null(bifactor)) {
    cfaC<-.pml_cfa_compatible(cov2cor(A$Sigma),active)
    cfaE<-.pml_cfa_compatible(cov2cor(E$Sigma),active)
    # A rank-two off-block covariance is a direct incompatibility certificate.
    if(q>1L)for(j in seq_len(q-1L))for(h in (j+1L):q)
      if(.pml_rank(cov2cor(E$Sigma)[active[,j],active[,h],drop=FALSE],tol)>1L)cfaE<-FALSE
    unique_structure<-isTRUE(cfaC)&&identical(cfaE,FALSE)
  } else {
    cfaC<-.pml_bifactor_compatible(cov2cor(A$Sigma),active)
    cfaE<-.pml_bifactor_compatible(cov2cor(E$Sigma),active)
    rank_certificate<-.pml_bifactor_rank_certificate(A$Lambda,cov2cor(A$Sigma),tol)
    rank_separation<-isTRUE(rank_certificate$rank>k)
    unique_structure<-isTRUE(cfaC)&&(identical(cfaE,FALSE)||rank_separation)
  }
  marginal_thresholds_differ<-vapply(seq_len(p),function(i) {
    ac<-(A$Tau[[i]]-A$mu[i])/sqrt(A$Sigma[i,i])
    ae<-(E$Tau[[i]]-E$mu[i])/sqrt(E$Sigma[i,i])
    max(abs(ac-ae))>tol
  },logical(1))
  distinct<-max(abs(cov2cor(A$Sigma)-cov2cor(E$Sigma)))>tol ||
    max(abs(sweep(A$A,1,sqrt(diag(A$Sigma)),"/")-
            sweep(E$A,1,sqrt(diag(E$Sigma)),"/")))>tol ||
    any(marginal_thresholds_differ)
  checked<-c(
    same_covariates=same,
    full_observed_design_rank=qr(cbind(1,D$fc))$rank==ncol(D$fc)+1L,
    nonzero_mixing_slope=if(same)any(abs(beta)>tol)else NA,
    distinct_component_distributions=distinct,
    joint_rank_condition=if(same)rankup(A$A)||rankup(E$A)else NA,
    all_pairwise_rank_conditions=if(same)all(pair_table$passes)else NA,
    EFA_row_deletion=.pml_row_deletion(E$Lambda,tol),

    CFA_unique_structure=unique_structure)
  if(!is.null(bifactor)) {
    checked<-c(checked,
      CFA_bifactor_loading_rank=.pml_rank(A$Lambda,tol)==q,
      CFA_bifactor_nondegenerate=isTRUE(cfaC))
  }
  list(applicable=same,structural=structural,evaluated=checked,per_pair=pair_table,
       bifactor=if(is.null(bifactor)) NULL else list(
         general=bifactor$general,specific=bifactor$specific,
         CFA_compatible=cfaC,EFA_compatible=cfaE,
         disjoint_rank_certificate=rank_certificate,rank_separation=rank_separation),
       open_support=NA,all_numerical_certificates=all(c(structural,checked[names(checked)!="joint_rank_condition"])),
       interpretation="Finite-sample diagnostics only; continuous open support and the global theorem are not verified by a finite sample. Failure of a sufficient condition does not establish nonidentification.")
}
