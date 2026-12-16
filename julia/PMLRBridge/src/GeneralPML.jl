module GeneralPML

using LinearAlgebra, Random, Optim, ForwardDiff, Distributions
using ..PMLCFAEFA: bvnP

struct Layout
    L::UnitRange{Int}
    Phi::UnitRange{Int}
    Psi::UnitRange{Int}
    tau::UnitRange{Int}
    kappa::UnitRange{Int}
    nu::UnitRange{Int}
    q::Int
end

function layouts(p,q,K,nt,ncov)
    at=0
    function take(n)
        r=(at+1):(at+n)
        at+=n
        r
    end
    blocks=ntuple(2) do g
        k=g==1 ? q : K
        Layout(take(p*k),take(k*k),take(p*p),take(nt),take(k),take(p),k)
    end
    blocks,take(ncov),at
end

struct Plan
    p::Int
    c::Vector{Int}
    offsets::Vector{Int}
    blocks::NTuple{2,Layout}
    beta::UnitRange{Int}
    ids::Vector{Int}
    fixed::Vector{Float64}
    kinds::Vector{Int}
    order::Vector{Int}
    lo::Vector{Float64}
    hi::Vector{Float64}
    pred::Vector{Vector{Int}}
    cholmode::Vector{Bool}
end

function Plan(p,c,q::Int,K::Int,ncov::Int,ids,fixed,kinds,order,lo,hi,pred,cholmode)
    offsets=cumsum(vcat(0,c .- 1))
    blocks,beta,ns=layouts(p,q,K,offsets[end],ncov)
    length(ids)==length(fixed)==ns || error("Invalid natural parameter layout")
    d=length(kinds)
    all(i->0<=i<=d,ids) || error("Invalid parameter IDs")
    length(lo)==length(hi)==length(pred)==d || error("Invalid threshold plan")
    length(cholmode)==4 || error("Invalid covariance modes")
    Plan(p,c,offsets,blocks,beta,ids,fixed,kinds,order,lo,hi,pred,Vector{Bool}(cholmode))
end

# Stable evaluation of the existing logistic mixing link.
logistic(x)=x>=0 ? inv(1+exp(-x)) : exp(x)/(1+exp(x))
logpi(x)=x>=0 ? -log1p(exp(-x)) : x-log1p(exp(x))

# A Cholesky chart for fully free correlations, with separate fixed or free variances.
# The strict lower entries are unconstrained Cholesky coordinates; row normalization
# preserves the variances exactly, including fixed diagonals and equality labels.
function covariance_chart(A)
    m=size(A,1)
    U=Matrix{eltype(A)}(I,m,m)
    for j in 1:m, i in j+1:m
        U[i,j]=A[i,j]
    end
    for i in 1:m
        U[i,:] ./= sqrt(sum(abs2,U[i,:]))
    end
    R=U*transpose(U)
    v=diag(A)
    out=R .* (sqrt.(v)*transpose(sqrt.(v)))
    for i in 1:m
        out[i,i]=v[i]
    end
    out
end

function decode(a,pl::Plan)
    d=length(pl.kinds)
    length(a)==d || error("Incorrect optimization parameter length")
    z=similar(a,d)
    for k in 1:d
        if pl.kinds[k]==0
            z[k]=a[k]
        elseif pl.kinds[k]==1
            z[k]=exp(a[k])
        end
    end
    for k in pl.order
        l=convert(eltype(a),pl.lo[k])
        u=pl.hi[k]
        for j in pl.pred[k]
            l=max(l,z[j])
        end
        z[k]=if isfinite(l) && isfinite(u)
            l+(u-l)*logistic(a[k])
        elseif isfinite(l)
            l+exp(a[k])
        elseif isfinite(u)
            u-exp(a[k])
        else
            a[k]
        end
    end
    b=similar(a,length(pl.ids))
    for k in eachindex(b)
        id=pl.ids[k]
        b[k]=id==0 ? pl.fixed[k] : z[id]
    end
    for g in 1:2
        B=pl.blocks[g]
        for (r,m,idx) in ((B.Phi,B.q,2g-1),(B.Psi,pl.p,2g))
            if pl.cholmode[idx]
                b[r]=vec(covariance_chart(reshape(b[r],m,m)))
            end
        end
    end
    b
end

# Exact Jacobian of the permitted parameter transformations. The max of
# predecessor thresholds is piecewise smooth; ties between distinct active
# predecessors are reported separately for inference.
function decode_jacobian(a,pl)
    d=length(a)
    z=zeros(d);Dz=zeros(d,d)
    nonsmooth=false
    for k in 1:d
        if pl.kinds[k]==0
            z[k]=a[k];Dz[k,k]=1.
        elseif pl.kinds[k]==1
            z[k]=exp(a[k]);Dz[k,k]=z[k]
        end
    end
    for k in pl.order
        l=pl.lo[k];u=pl.hi[k];active=0
        for j in pl.pred[k]
            if z[j]>l
                l=z[j];active=j
            elseif z[j]==l && active!=j
                v=active==0 ? zeros(d) : Dz[active,:]
                nonsmooth |= any(v .!= Dz[j,:])
            end
        end
        dl=active==0 ? zeros(d) : Dz[active,:]
        if isfinite(l)&&isfinite(u)
            w=logistic(a[k])
            z[k]=l+(u-l)*w
            Dz[k,:]=(1-w)*dl
            Dz[k,k]+=(u-l)*w*(1-w)
        elseif isfinite(l)
            z[k]=l+exp(a[k])
            Dz[k,:]=dl;Dz[k,k]+=exp(a[k])
        elseif isfinite(u)
            z[k]=u-exp(a[k]);Dz[k,k]=-exp(a[k])
        else
            z[k]=a[k];Dz[k,k]=1.
        end
    end
    b=zeros(length(pl.ids));J=zeros(length(b),d)
    for k in eachindex(b)
        id=pl.ids[k]
        if id==0
            b[k]=pl.fixed[k]
        else
            b[k]=z[id];J[k,:]=Dz[id,:]
        end
    end
    for g in 1:2
        B=pl.blocks[g]
        for (r,m,idx) in ((B.Phi,B.q,2g-1),(B.Psi,pl.p,2g))
            pl.cholmode[idx] || continue
            A=reshape(copy(b[r]),m,m)
            E=reshape(collect(r),m,m)
            J0=copy(J[r,:])
            U=Matrix{Float64}(I,m,m)
            for j in 1:m,i in j+1:m
                U[i,j]=A[i,j]
            end
            normu=sqrt.(vec(sum(abs2,U,dims=2)))
            v=diag(A)
            C=covariance_chart(A)
            for j in 1:m,i in j+1:m
                val=C[i,j]
                scale=sqrt(v[i])*sqrt(v[j])
                rho=val/scale
                der=val/2*(J0[i+(i-1)*m,:]/v[i]+J0[j+(j-1)*m,:]/v[j])
                for k in 1:i-1
                    w=scale*(U[j,k]/(normu[i]*normu[j])-rho*U[i,k]/normu[i]^2)
                    der+=w*J0[i+(k-1)*m,:]
                end
                for k in 1:j-1
                    w=scale*(U[i,k]/(normu[i]*normu[j])-rho*U[j,k]/normu[j]^2)
                    der+=w*J0[j+(k-1)*m,:]
                end
                J[E[i,j],:]=der
                J[E[j,i],:]=der
            end
            b[r]=vec(C)
        end
    end
    # Match the value path used by all objective evaluations.
    b=decode(a,pl)
    b,J,nonsmooth
end

function natural_model(b,pl)
    p=pl.p
    models=map(pl.blocks) do B
        L=reshape(b[B.L],p,B.q)
        Phi=reshape(b[B.Phi],B.q,B.q)
        Psi=reshape(b[B.Psi],p,p)
        tau=b[B.tau]
        kappa=b[B.kappa]
        nu=b[B.nu]
        all(isfinite,L) && all(isfinite,Phi) && all(isfinite,Psi) &&
            all(isfinite,tau) && all(isfinite,kappa) && all(isfinite,nu) ||
            throw(DomainError("Nonfinite natural parameter"))
        isposdef(Symmetric(Phi)) && isposdef(Symmetric(Psi)) ||
            throw(DomainError("Non-positive-definite covariance matrix"))
        for i in 1:p
            t=@view tau[pl.offsets[i]+1:pl.offsets[i+1]]
            all(diff(t).>0) || throw(DomainError("Thresholds not strictly ordered"))
        end
        mu=nu+L*kappa
        Sigma=L*Phi*transpose(L)+Psi
        all(isfinite,mu) && all(isfinite,Sigma) && isposdef(Symmetric(Sigma)) ||
            throw(DomainError("Invalid implied covariance"))
        (;L,Phi,Psi,tau,kappa,nu,mu,Sigma)
    end
    beta=b[pl.beta]
    all(isfinite,beta) || throw(DomainError("Nonfinite mixing coefficient"))
    models,beta
end

struct PairData
    i::Int
    j::Int
    rows::Vector{Int}
    cells::Vector{Int}
end
struct Data
    X::Matrix{Int}
    ics::Matrix{Float64}
    pairs::Vector{PairData}
end

function Data(X,ics,c::AbstractVector{<:Integer})
    n,p=size(X)
    size(ics,1)==n && length(c)==p && all(isfinite,ics) || error("Invalid dimensions or covariates")
    all(j->all(x->0<=x<=c[j],X[:,j]),1:p) || error("Invalid category")
    pairs=PairData[]
    for i in 1:p-1, j in i+1:p
        rows=findall(r->X[r,i]!=0 && X[r,j]!=0,1:n)
        isempty(rows) && continue
        push!(pairs,PairData(i,j,rows,[X[r,i]+(X[r,j]-1)*c[i] for r in rows]))
    end
    isempty(pairs) && error("No observed item pairs")
    Data(Matrix{Int}(X),Matrix{Float64}(ics),pairs)
end

const N01=Normal()
const PMIN=2.2204e-16

function bounds(M,pl,i,a)
    l=a==1 ? -Inf : M.tau[pl.offsets[i]+a-1]
    u=a==pl.c[i] ? Inf : M.tau[pl.offsets[i]+a]
    v=M.Sigma[i,i]
    s=sqrt(v)
    (l-M.mu[i])/s,(u-M.mu[i])/s,s
end

function pair_bounds(M,pl,i,j,a,b)
    l,u,si=bounds(M,pl,i,a)
    m,v,sj=bounds(M,pl,j,b)
    rho=M.Sigma[i,j]/(si*sj)
    abs(rho)<1 || throw(DomainError(rho,"Invalid bivariate correlation"))
    l,u,m,v,si,sj,rho
end

function probability(M,pl,i,j,a,b)
    l,u,m,v,si,sj,rho=pair_bounds(M,pl,i,j,a,b)
    bvnP(l,u,m,v,rho,false)
end

boundary(x,l,u,r,s)=isfinite(x) ? pdf(N01,x)*(cdf(N01,(u-r*x)/s)-cdf(N01,(l-r*x)/s)) : 0.0
density2(x,y,r)=isfinite(x)&&isfinite(y) ? exp(-(x*x-2*r*x*y+y*y)/(2*(1-r*r)))/(2*pi*sqrt(1-r*r)) : 0.0
safeprod(a,b)=isfinite(b) ? a*b : 0.0

# Analytic derivatives of the rectangle probability w.r.t. four thresholds,
# two latent-response means, two variances, and the off-diagonal covariance.
function terms(M,pl,i,j,a,b)
    l,u,m,v,si,sj,r=pair_bounds(M,pl,i,j,a,b)
    P=bvnP(l,u,m,v,r,false)
    if P<=PMIN || P>=1
        return (P,0.,0.,0.,0.,0.,0.,0.,0.,0.)
    end
    s=sqrt(1-r*r)
    dl=-boundary(l,m,v,r,s)
    du=boundary(u,m,v,r,s)
    dm=-boundary(m,l,u,r,s)
    dv=boundary(v,l,u,r,s)
    dr=density2(u,v,r)-density2(l,v,r)-density2(u,m,r)+density2(l,m,r)
    dvi=-(safeprod(dl,l)+safeprod(du,u)+dr*r)/(2*M.Sigma[i,i])
    dvj=-(safeprod(dm,m)+safeprod(dv,v)+dr*r)/(2*M.Sigma[j,j])
    (P,dl/si,du/si,dm/sj,dv/sj,-(dl+du)/si,-(dm+dv)/sj,dvi,dvj,dr/(si*sj))
end

function cached_terms!(cache,seen,k,M,pl,i,j,a,b)
    if !seen[k]
        cache[k]=terms(M,pl,i,j,a,b)
        seen[k]=true
    end
    cache[k]
end

function cached_prob!(cache,seen,k,M,pl,i,j,a,b)
    if !seen[k]
        cache[k]=probability(M,pl,i,j,a,b)
        seen[k]=true
    end
    cache[k]
end

function add_terms!(m,S,t,pl,i,j,a,b,k,d,w)
    a>1 && (t[pl.offsets[i]+a-1,k]+=w*d[2])
    a<pl.c[i] && (t[pl.offsets[i]+a,k]+=w*d[3])
    b>1 && (t[pl.offsets[j]+b-1,k]+=w*d[4])
    b<pl.c[j] && (t[pl.offsets[j]+b,k]+=w*d[5])
    m[i,k]+=w*d[6]
    m[j,k]+=w*d[7]
    S[i,i,k]+=w*d[8]
    S[j,j,k]+=w*d[9]
    x=w*d[10]/2
    S[i,j,k]+=x
    S[j,i,k]+=x
    nothing
end

function chain!(out,B,M,m,S,t,k)
    v=@view m[:,k]
    A=@view S[:,:,k]
    out[B.L,k]=vec(v*transpose(M.kappa)+2*A*M.L*M.Phi)
    out[B.Phi,k]=vec(transpose(M.L)*A*M.L)
    out[B.Psi,k]=vec(A)
    out[B.tau,k]=t[:,k]
    out[B.kappa,k]=transpose(M.L)*v
    out[B.nu,k]=v
    nothing
end

# Evaluation on the natural scale, preserving per-person weights and accumulation
# order. The three caches are scoped to one pair and one parameter evaluation.
function natural_eval(b,pl,D; T=nothing, gradient=false, individual=false,
                      fast=true, fast_gradient=true, fast_estep=true, posterior=false)
    M,beta=natural_model(b,pl)
    n,p=size(D.X)
    η=D.ics*beta
    π=logistic.(η)
    lp=logpi.(η)
    lq=logpi.(-η)
    nacc=individual ? n : 1
    nt=pl.offsets[end]
    m=ntuple(_->zeros(p,nacc),2)
    S=ntuple(_->zeros(p,p,nacc),2)
    t=ntuple(_->zeros(nt,nacc),2)
    B=zeros(length(beta),nacc)
    lls=zeros(n)
    post=posterior ? fill(NaN,n,length(D.pairs)) : zeros(0,0)
    cachep=T===nothing ? fast_estep : fast
    for (idx,pair) in enumerate(D.pairs)
        i,j=pair.i,pair.j
        nc=pl.c[i]*pl.c[j]
        pc=ntuple(_->Vector{Float64}(undef,nc),2)
        ps=ntuple(_->falses(nc),2)
        gc=ntuple(_->Vector{NTuple{10,Float64}}(undef,nc),2)
        gs=ntuple(_->falses(nc),2)
        for (r,cell) in zip(pair.rows,pair.cells)
            a=D.X[r,i]; bcat=D.X[r,j]
            P1=cachep ? cached_prob!(pc[1],ps[1],cell,M[1],pl,i,j,a,bcat) : probability(M[1],pl,i,j,a,bcat)
            P2=cachep ? cached_prob!(pc[2],ps[2],cell,M[2],pl,i,j,a,bcat) : probability(M[2],pl,i,j,a,bcat)
            if T===nothing
                mass=π[r]*P1+(1-π[r])*P2
                w=π[r]*P1/mass
                lls[r]+=log(mass)
            else
                w=T[r,idx]
                lls[r]+=w*(log(P1)+lp[r])+(1-w)*(log(P2)+lq[r])
            end
            posterior && (post[r,idx]=w)
            if gradient
                k=individual ? r : 1
                d1=fast_gradient ? cached_terms!(gc[1],gs[1],cell,M[1],pl,i,j,a,bcat) : terms(M[1],pl,i,j,a,bcat)
                d2=fast_gradient ? cached_terms!(gc[2],gs[2],cell,M[2],pl,i,j,a,bcat) : terms(M[2],pl,i,j,a,bcat)
                add_terms!(m[1],S[1],t[1],pl,i,j,a,bcat,k,d1,w/P1)
                add_terms!(m[2],S[2],t[2],pl,i,j,a,bcat,k,d2,(1-w)/P2)
                for z in eachindex(beta)
                    B[z,k]+=(w-π[r])*D.ics[r,z]
                end
            end
        end
    end
    G=zeros(length(b),gradient ? nacc : 0)
    if gradient
        for k in 1:nacc, g in 1:2
            chain!(G,pl.blocks[g],M[g],m[g],S[g],t[g],k)
        end
        G[pl.beta,:]=B
    end
    (;ll=sum(lls),G,post,lls)
end

function evaluate(a,pl,D; T=nothing, gradient=false, individual=false,
                  fast=true,fast_gradient=true,fast_estep=true,posterior=false)
    b,J,nonsmooth=gradient ? decode_jacobian(a,pl) : (decode(a,pl),zeros(0,0),false)
    E=natural_eval(b,pl,D;T,gradient,individual,fast,fast_gradient,fast_estep,posterior)
    G=gradient ? transpose(J)*E.G : zeros(length(a),0)
    (;ll=E.ll,G,post=E.post,lls=E.lls,b,J,nonsmooth)
end

# Independent, differentiable quadrature reference for derivative regression tests.
# Integrate the conditional normal density over the finite central interval.
function ad_rectangle(l,u,m,v,r)
    # Plackett identity: P(r)=P(0)+integral_0^r dP/ds ds.
    normcdf(x)=isfinite(x) ? cdf(N01,x) : (x>0 ? one(x) : zero(x))
    den(x,y,s)=isfinite(x)&&isfinite(y) ? exp(-(x*x-2*s*x*y+y*y)/(2*(1-s*s)))/(2*pi*sqrt(1-s*s)) : zero(s)
    f(s)=den(u,v,s)-den(l,v,s)-den(u,m,s)+den(l,m,s)
    # Composite Simpson: independent smooth reference, used only in tests.
    N=256
    h=r/N
    acc=f(zero(r))+f(r)
    for j in 1:N-1
        acc+=(isodd(j) ? 4 : 2)*f(j*h)
    end
    (normcdf(u)-normcdf(l))*(normcdf(v)-normcdf(m))+h*acc/3
end

# Numerical differentiation of the analytic observed score (not of Q).
function sensitivity(a,pl,D; fast=true,fast_gradient=true,fast_estep=true)
    d=length(a)
    H=zeros(d,d)
    for j in 1:d
        h=cbrt(eps(Float64))*max(1.,abs(a[j]))
        ok=false
        for attempt in 1:12
            u=copy(a);v=copy(a);u[j]+=h;v[j]-=h
            try
                g1=vec(evaluate(u,pl,D;gradient=true,fast,fast_gradient,fast_estep).G)
                g2=vec(evaluate(v,pl,D;gradient=true,fast,fast_gradient,fast_estep).G)
                H[:,j]=-(g1-g2)/(2h)
                ok=all(isfinite,H[:,j])
                ok && break
            catch err
                err isa DomainError || rethrow()
            end
            h/=2
        end
        ok || return fill(NaN,d,d)
    end
    (H+transpose(H))/2
end

# Rank of gradients of pair category probabilities over the observed covariate
# support. Full column rank establishes regular local identification; a deficient
# truncated check is inconclusive. This does not claim global identification.
function identification(a,pl,D; maxrows=20000)
    b,J,_=decode_jacobian(a,pl)
    M,beta=natural_model(b,pl)
    d=length(a)
    d==0 && return (0,true,Float64[])
    profiles=unique(D.ics,dims=1)
    totalcells=sum(pl.c[p.i]*pl.c[p.j] for p in D.pairs)
    nprofiles=size(profiles,1)
    keep=min(nprofiles,max(1,div(maxrows,totalcells)))
    if keep<nprofiles
        # Spread the evaluated profiles across the observed support.
        ix=keep==1 ? [1] : unique(round.(Int,range(1,nprofiles,length=keep)))
        profiles=profiles[ix,:]
    end
    π=logistic.(profiles*beta)
    rows=Vector{Vector{Float64}}()
    complete=keep==nprofiles
    truncated=false
    for pair in D.pairs
        i,j=pair.i,pair.j
        for a1 in 1:pl.c[i], a2 in 1:pl.c[j]
            G=zeros(length(b),2)
            P=zeros(2)
            for g in 1:2
                dterms=terms(M[g],pl,i,j,a1,a2)
                P[g]=dterms[1]
                m=zeros(pl.p,1);S=zeros(pl.p,pl.p,1);t=zeros(pl.offsets[end],1)
                add_terms!(m,S,t,pl,i,j,a1,a2,1,dterms,1.)
                temp=zeros(length(b),1)
                chain!(temp,pl.blocks[g],M[g],m,S,t,1)
                G[:,g]=vec(temp)
            end
            g1=transpose(J)*G[:,1]
            g2=transpose(J)*G[:,2]
            Jbeta=J[pl.beta,:]
            for r in axes(profiles,1)
                v=π[r]*g1+(1-π[r])*g2+
                    π[r]*(1-π[r])*(P[1]-P[2])*transpose(Jbeta)*vec(profiles[r,:])
                push!(rows,v)
                if length(rows)>=maxrows
                    truncated=true
                    break
                end
            end
            truncated && break
        end
        truncated && break
    end
    complete=complete && !truncated
    A=reduce(vcat,transpose.(rows))
    s=svdvals(A)
    tol=maximum(size(A))*eps(Float64)*max(1.,maximum(s))*100
    (count(>(tol),s),complete,s)
end

function bfgs_options(inner_maxit; gtol=nothing)
    if gtol === nothing
        return Optim.Options(iterations=inner_maxit,time_limit=Inf,show_trace=false)
    end
    Optim.Options(iterations=inner_maxit,time_limit=Inf,show_trace=false,g_abstol=gtol)
end

relative_ll_change(old,new)=abs(new-old)/max(1.0,abs(old))

function one_em(a0,pl,D;tol=1e-9,maxit=1000,inner_maxit=1000,gtol=nothing,
                fast=true,fast_gradient=true,fast_estep=true,verbose=false)
    a=copy(a0)
    E=evaluate(a,pl,D;posterior=true,fast_estep)
    trace=[E.ll]; inner=Float64[]; status=1
    for it in 1:maxit
        T=E.post
        function fg!(F,G,x)
            try
                Q=evaluate(x,pl,D;T,gradient=G!==nothing,fast,fast_gradient,fast_estep)
                if !isfinite(Q.ll) || (G!==nothing && !all(isfinite,Q.G))
                    G!==nothing && fill!(G,0.)
                    return Inf
                end
                G!==nothing && (G .= -vec(Q.G))
                return F===nothing ? nothing : -Q.ll
            catch err
                if err isa DomainError || err isa PosDefException || err isa OverflowError
                    G!==nothing && fill!(G,0.)
                    return Inf
                end
                rethrow()
            end
        end
        opt=try
            optimize(Optim.NLSolversBase.only_fg!(fg!),a,BFGS(),
                bfgs_options(inner_maxit;gtol))
        catch err
            if err isa DomainError || err isa PosDefException || err isa AssertionError || occursin("LineSearch",string(typeof(err)))
                status=2
                break
            end
            rethrow()
        end
        cand=Optim.minimizer(opt)
        next=try
            evaluate(cand,pl,D;posterior=true,fast_estep)
        catch err
            err isa DomainError || rethrow()
            status=2
            break
        end
        δ=next.ll-E.ll
        dev=relative_ll_change(E.ll,next.ll)
        push!(inner,Optim.converged(opt) ? 1. : 0.)
        if !isfinite(δ) || δ < -1e-10
            status=3
            break
        end
        a=copy(cand); E=next; push!(trace,E.ll)
        verbose && println("EM iter=",it," logCL=",E.ll," delta=",δ," relative_change=",dev,
                           " BFGS converged=",Optim.converged(opt))
        if dev<=tol
            status=Optim.converged(opt) ? 0 : 4
            break
        end
    end
    (;a,status,trace,inner,ll=E.ll)
end

function fit(pl,D,a0;tol=1e-9,maxit=1000,inner_maxit=1000,gtol=nothing,
             nstarts=1,seed=-1,fast=true,fast_gradient=true,fast_estep=true,
             verbose=false,inference=true,max_id_rows=20000)
    rng=seed<0 ? Random.default_rng() : MersenneTwister(seed)
    t0=time()
    # Validate the user-supplied initial vector before attempting perturbations.
    natural_model(decode(a0,pl),pl)
    best=nothing
    attempted=0
    for s in 1:nstarts
        a=copy(a0)
        if s>1
            feasible=false
            for scale in (0.25,0.1,0.03,0.01)
                a=a0+scale*randn(rng,length(a0))
                try
                    natural_model(decode(a,pl),pl)
                    feasible=true
                    break
                catch err
                    err isa DomainError || rethrow()
                end
            end
            feasible || continue
        end
        attempted+=1
        R=one_em(a,pl,D;tol,maxit,inner_maxit,gtol,fast,fast_gradient,fast_estep,verbose)
        if best===nothing || (R.status==0 && best.status!=0) ||
             ((R.status==0)==(best.status==0) && R.ll>best.ll)
            best=merge(R,(start=s,))
        end
    end
    best===nothing && error("No admissible starting point")
    tfit=time()-t0
    a=best.a
    t1=time()
    E=evaluate(a,pl,D;gradient=true,individual=inference,posterior=true,fast,fast_gradient,fast_estep)
    d=length(a)
    gr=vec(sum(E.G,dims=2))
    rank,complete,sv=identification(a,pl,D;maxrows=max_id_rows)
    H=inference && rank==d && best.status==0 && !E.nonsmooth ? sensitivity(a,pl,D;fast,fast_gradient,fast_estep) : fill(NaN,d,d)
    scores=inference ? Matrix(transpose(E.G)) : zeros(0,d)
    (;best,a,b=E.b,J=E.J,gradient=gr,post=E.post,H,scores,rank,complete,sv,
       attempted,tfit,tinfer=time()-t1,nonsmooth=E.nonsmooth)
end

# Numeric transport keeps the compiled interface independent of R objects.
function read_request(v)
    pos=Ref(1)
    function take(n)
        n>=0 && pos[]+n-1<=length(v) || error("Truncated general model request")
        r=v[pos[]:pos[]+n-1];pos[]+=n;r
    end
    ints(n)=Int.(take(n))
    header=ints(12)
    magic,n,p,q,K,ncov,d,ns,maxit,inner,nstarts,seed=header
    magic==20200 || error("Incompatible general model request")
    controls=take(8)
    tol=controls[1]
    gtol=controls[2]==-1 ? nothing : controls[2]
    gtol === nothing || (isfinite(gtol) && gtol>0) || error("Invalid gradient tolerance override")
    fast,fg,fe,verbose,inference=Bool.(Int.(controls[3:7]))
    max_id_rows=Int(controls[8])
    c=ints(p)
    X=reshape(ints(n*p),n,p)
    ics=reshape(take(n*ncov),n,ncov)
    ids=ints(ns)
    fixed=take(ns)
    kinds=ints(d)
    lo=take(d);hi=take(d)
    order=ints(only(ints(1)))
    pred=[ints(only(ints(1))) for _ in 1:d]
    cholmode=Bool.(ints(4))
    a=take(d)
    pos[]==length(v)+1 || error("Trailing general model request data")
    pl=Plan(p,c,q,K,ncov,ids,fixed,kinds,order,lo,hi,pred,cholmode)
    D=Data(X,ics,c)
    (;pl,D,a,tol,gtol,maxit,inner_maxit=inner,nstarts,seed,fast,fast_gradient=fg,
       fast_estep=fe,verbose,inference,max_id_rows)
end

function run(v)
    R=read_request(v)
    F=fit(R.pl,R.D,R.a;tol=R.tol,gtol=R.gtol,maxit=R.maxit,inner_maxit=R.inner_maxit,
        nstarts=R.nstarts,seed=R.seed,fast=R.fast,fast_gradient=R.fast_gradient,
        fast_estep=R.fast_estep,verbose=R.verbose,inference=R.inference,max_id_rows=R.max_id_rows)
    B=F.best
    h=[20200.,B.status,B.ll,length(B.trace)-1,B.start,F.attempted,F.rank,
       F.complete,length(B.trace),length(B.inner),length(F.sv),size(F.scores,1),
       size(F.post,2),F.tfit,F.tinfer,F.nonsmooth]
    vcat(h,F.a,F.b,F.gradient,vec(F.J),vec(F.H),vec(F.scores),vec(F.post),
        B.trace,B.inner,F.sv)
end
end
