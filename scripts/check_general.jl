using PMLRBridge, LinearAlgebra, Random, ForwardDiff, Distributions, Combinatorics
const G=PMLRBridge.GeneralPML
const OLD=PMLRBridge.PMLCFAEFA
BLAS.set_num_threads(1)

@assert isapprox(G.relative_ll_change(-400000.,-399999.9996),1e-9;rtol=1e-6)
@assert G.relative_ll_change(0.,0.)==0.
@assert G.relative_ll_change(-0.5,-0.25)==0.25
@assert isapprox(G.relative_ll_change(-400.,-399.9996),G.relative_ll_change(-400000.,-399999.6);rtol=1e-6)

# Use the locked Optim defaults unless the user explicitly overrides gtol.
let default=G.Optim.Options(), actual=G.bfgs_options(1000)
    for key in (:x_abstol,:x_reltol,:f_abstol,:f_reltol,:g_abstol,:g_reltol)
        @assert getproperty(default,key)==getproperty(actual,key)
    end
    @assert actual.time_limit==Inf
    @assert G.bfgs_options(1000;gtol=1e-7).g_abstol==1e-7
    println("Verified Optim default tolerances: ",actual)
end

# Reference model with the exact natural parameter ordering of 0.1.8.
n,p,q,K,c=16,6,2,1,4
Random.seed!(413)
X=rand(1:c,n,p)
ics=hcat(ones(n),randn(n))
ncov=size(ics,2)
theta=vcat(fill(-1.3,p),fill(0.,p),fill(1.3,p),fill(.7,p),.25,
           fill(1.5,p),[.2,-.3,.4,-.2,.3,-.4],ones(p),.2,log(3.),.4)
Lstr=kron(Matrix{Float64}(I,q,q),ones(div(p,q),1))
pairs=mapreduce(permutedims,hcat,collect(combinations(1:p,2))')
indices=collect(1:p)
blocks,beta,ns=G.layouts(p,q,K,p*(c-1),ncov)
function legacy_natural(t)
    taus=reshape(t[1:3p],p,3)
    L1=t[3p+1:4p].*Lstr
    P1=[one(eltype(t)) t[4p+1];t[4p+1] one(eltype(t))]
    L2=reshape(t[5p+2:6p+1],p,1)
    tau2=hcat(taus[:,1:2],t[4p+2:5p+1])
    vcat(vec(L1),vec(P1),vec(Matrix{eltype(t)}(I,p,p)),vec(transpose(taus)),
         zeros(eltype(t),q),zeros(eltype(t),p),
         vec(L2),ones(eltype(t),1),vec(diagm(t[6p+2:7p+1])),
         vec(transpose(tau2)),t[7p+2:7p+2],zeros(eltype(t),p),t[end-ncov+1:end])
end
b=legacy_natural(theta)
ids=zeros(Int,ns);ids[beta]=1:ncov
pl=G.Plan(p,fill(c,p),q,K,ncov,ids,b,zeros(Int,ncov),Int[],
          fill(-Inf,ncov),fill(Inf,ncov),[Int[] for _ in 1:ncov],falses(4))
D=G.Data(X,ics,fill(c,p))
a=theta[end-ncov+1:end]
ref=OLD.E_stepMixlm(theta,q,K,p,n,c,X,ics,ncov,pairs,Lstr,indices,false)
ev=G.evaluate(a,pl,D;posterior=true)
@assert isapprox(ref,ev.ll;rtol=0,atol=1e-8) (ref,ev.ll)
P=OLD.E_stepMixlm(theta,q,K,p,n,c,X,ics,ncov,pairs,Lstr,indices,true)
post=P./sum(P,dims=2)
@assert isapprox(post[:,1,:],ev.post;rtol=0,atol=1e-12)
# Check measurement Q at identical parameters and responsibilities.
T=post[:,1,:]
oldgrad=zeros(length(theta)-ncov)
oldQ=OLD.fglm!(0.,oldgrad,theta[1:end-ncov],X,post,p,q,K,c,n,pairs,Lstr,indices,nothing)
Q=G.natural_eval(b,pl,D;T,gradient=true,fast=false,fast_gradient=false)
eta=ics*a
mix=sum(T.*G.logpi.(eta)+(1 .-T).*G.logpi.(-eta))
@assert isapprox(-oldQ,Q.ll-mix;rtol=0,atol=1e-8)
legacygrad=transpose(ForwardDiff.jacobian(legacy_natural,theta))*vec(Q.G)
println("0.1.8 objective reproduced; max measurement gradient difference = ",
    maximum(abs.(oldgrad+legacygrad[1:end-ncov])))
# The old and new optimizers and scale coordinates differ; a separate independent
# derivative check below, rather than bitwise agreement with old BFGS paths,
# determines correctness of the general analytic gradient.

# General free parameters: a Cholesky factor covariance, correlated residual
# covariance, shared ordered thresholds, free means, and mixing covariates.
p=3;q=2;K=1;cvec=[3,4,2];ncov=2
blocks,beta,ns=G.layouts(p,q,K,sum(cvec.-1),ncov)
function fixture()
    b=zeros(ns)
    B1,B2=blocks
    b[B1.L]=vec([.7 0.;.6 0.;0. .5])
    b[B1.Phi]=vec([1. .2;.2 1.])
    b[B1.Psi]=vec([.8 .12 0.;.12 .9 0.;0. 0. 1.])
    b[B1.tau]=[-.8,.7,-1.,0.,1.,.1]
    b[B1.kappa]=[0.,0.]
    b[B2.L]=[.25,-.35,.45]
    b[B2.Phi]=[1.]
    b[B2.Psi]=vec([1. 0. 0.;0. .8 0.;0. 0. 1.])
    b[B2.tau]=[-.8,.9,-1.,.1,1.3,.1]
    b[B2.kappa]=[.3]
    b[beta]=[.4,-.3]
    ids=zeros(Int,ns);kinds=Int[];a=Float64[]
    function free(ix,kind,val)
        push!(kinds,kind);push!(a,val)
        ids[ix].=length(a)
        length(a)
    end
    free([B1.L[1]],0,.7)
    free([B1.Phi[2],B1.Phi[3]],0,.2/sqrt(1-.2^2))
    free([B1.Psi[1]],1,log(.8))
    free([B1.Psi[2],B1.Psi[4]],0,.12)
    l=free([B1.tau[1],B2.tau[1]],2,-.8)
    u=free([B1.tau[2]],2,log(1.5))
    v=free([B2.tau[2]],2,log(1.7))
    free([B2.kappa[1]],0,.3)
    free([beta[1]],0,.4)
    free([beta[2]],0,-.3)
    d=length(a)
    pred=[Int[] for _ in 1:d];pred[u]=[l];pred[v]=[l]
    plan=G.Plan(p,cvec,q,K,ncov,ids,b,kinds,[l,u,v],fill(-Inf,d),fill(Inf,d),
                pred,Bool[true,false,false,false])
    plan,a
end
pl,a=fixture()
X=[1 1 1;2 3 2;3 4 2;1 2 1;2 2 1;3 1 0;0 4 2;2 3 1]
ics=hcat(ones(size(X,1)),[-1.,-.7,-.3,0.,.2,.5,.9,1.2])
D=G.Data(X,ics,cvec)
b,J,nsmooth=G.decode_jacobian(a,pl)
@assert !nsmooth
@assert isapprox(J,ForwardDiff.jacobian(x->G.decode(x,pl),a);rtol=1e-10,atol=1e-11)
function ad_ll(a,pl,D)
    b=G.decode(a,pl)
    models=map(pl.blocks) do B
        L=reshape(b[B.L],pl.p,B.q)
        Phi=reshape(b[B.Phi],B.q,B.q)
        Psi=reshape(b[B.Psi],pl.p,pl.p)
        (mu=b[B.nu]+L*b[B.kappa],A=L*reshape(b[B.B],B.q,pl.nfactor),Sigma=L*Phi*transpose(L)+Psi,tau=b[B.tau])
    end
    pi=G.logistic.(D.ics*b[pl.beta])
    ll=zero(eltype(a))
    for pair in D.pairs
        i,j=pair.i,pair.j
        for r in pair.rows
            x,y=D.X[r,i],D.X[r,j]
            prob=map(models) do M
                mu=pl.nfactor==0 ? M.mu : M.mu+M.A*D.fc[r,:]
                si=sqrt(M.Sigma[i,i]);sj=sqrt(M.Sigma[j,j])
                l=x==1 ? -Inf : (M.tau[pl.offsets[i]+x-1]-mu[i])/si
                u=x==pl.c[i] ? Inf : (M.tau[pl.offsets[i]+x]-mu[i])/si
                m=y==1 ? -Inf : (M.tau[pl.offsets[j]+y-1]-mu[j])/sj
                v=y==pl.c[j] ? Inf : (M.tau[pl.offsets[j]+y]-mu[j])/sj
                G.ad_rectangle(l,u,m,v,M.Sigma[i,j]/(si*sj))
            end
            ll+=log(pi[r]*prob[1]+(1-pi[r])*prob[2])
        end
    end
    ll
end
E=G.evaluate(a,pl,D;gradient=true,individual=true,posterior=true,
             fast=false,fast_gradient=false,fast_estep=false)
ad=ForwardDiff.gradient(x->ad_ll(x,pl,D),a)
@assert isapprox(vec(sum(E.G,dims=2)),ad;rtol=2e-6,atol=2e-6)
@assert isapprox(E.ll,ad_ll(a,pl,D);rtol=0,atol=2e-6)
for f in (false,true),g in (false,true),e in (false,true)
    F=G.evaluate(a,pl,D;gradient=true,individual=true,posterior=true,fast=f,fast_gradient=g,fast_estep=e)
    @assert isequal(E.ll,F.ll) && isequal(E.G,F.G) && isequal(E.post,F.post)
    Q0=G.evaluate(a,pl,D;T=E.post,gradient=true,fast=false,fast_gradient=false)
    Q=G.evaluate(a,pl,D;T=E.post,gradient=true,fast=f,fast_gradient=g)
    @assert isequal(Q0.ll,Q.ll) && isequal(Q0.G,Q.G)
end
println("General analytic gradient, transformation Jacobian, variable categories, missing pairs, and cache tests passed.")

# Subject-specific means: independent AD observed objective and Q gradients,
# positive anchor chart, repeated-profile cache and individual score accumulation.
let
    p=3;q=2;K=2;nf=2;ncov=3;cv=[3,4,3]
    blocks,be,ns=G.layouts(p,q,K,sum(cv.-1),ncov,nf)
    b=zeros(ns);C,E=blocks
    b[C.L]=vec([.75 0.;.6 0.;0. .8])
    b[E.L]=vec([.55 0.;-.4 .7;.5 -.35])
    b[C.Phi]=vec([1. .2;.2 1.]);b[E.Phi]=vec(Matrix{Float64}(I,K,K))
    b[C.Psi]=vec(Matrix{Float64}(I,p,p));b[E.Psi]=vec(diagm([.8,1.1,.9]))
    b[C.tau]=[-1.,.8,-1.2,.05,1.,-.9,.7];b[E.tau]=copy(b[C.tau]);b[E.tau[5]]=1.35
    b[E.kappa]=[.3,-.25]
    b[C.B]=vec([.30 -.25;.10 .40]);b[E.B]=vec([-.45 .20;.25 -.15])
    b[be]=[.1,.85,-.65]
    ids=zeros(Int,ns);a=Float64[];kinds=Int[]
    function free(slot,val,kind=0)
        push!(a,val);push!(kinds,kind);ids[slot]=length(a)
    end
    free(C.L[1],b[C.L[1]],3);free(C.L[2],b[C.L[2]])
    free(E.L[1],b[E.L[1]],3);free(E.L[5],b[E.L[5]],3)
    free(E.L[2],b[E.L[2]]);free(E.Psi[1],log(b[E.Psi[1]]),1)
    for slot in vcat(collect(C.B),collect(E.B),collect(E.kappa),collect(be))
        free(slot,b[slot])
    end
    d=length(a)
    pl=G.Plan(p,cv,q,K,ncov,ids,b,kinds,Int[],fill(-Inf,d),fill(Inf,d),
              [Int[] for _ in 1:d],falses(4),nf)
    xx=[1 1 1;2 3 2;3 4 3;1 2 1;2 2 2;3 1 0;0 4 2;2 3 1]
    fc=[-1. .3; .2 -.5; .9 .2; -1. .3; .2 -.5;0. .6;.4 -.8;.9 .2]
    ic=hcat(ones(size(xx,1)),fc)
    D=G.Data(xx,ic,cv,fc)
    @assert D.nprofiles==5
    @assert isapprox(G.decode_jacobian(a,pl)[2],ForwardDiff.jacobian(x->G.decode(x,pl),a);atol=1e-12)
    F=G.evaluate(a,pl,D;gradient=true,individual=true,posterior=true,
                  fast=false,fast_gradient=false,fast_estep=false)
    ad=ForwardDiff.gradient(x->ad_ll(x,pl,D),a)
    @assert isapprox(F.ll,ad_ll(a,pl,D);atol=2e-6,rtol=0)
    @assert isapprox(vec(sum(F.G,dims=2)),ad;atol=2e-6,rtol=2e-6)
    agg=G.evaluate(a,pl,D;gradient=true,individual=false)
    @assert isapprox(vec(agg.G),vec(sum(F.G,dims=2));atol=1e-10)
    Q0=G.evaluate(a,pl,D;T=F.post,gradient=true,fast=false,fast_gradient=false)
    qfd=similar(a)
    for j in eachindex(a)
        h=1e-5;u=copy(a);v=copy(a);u[j]+=h;v[j]-=h
        qfd[j]=(G.evaluate(u,pl,D;T=F.post).ll-G.evaluate(v,pl,D;T=F.post).ll)/(2h)
    end
    @assert isapprox(vec(Q0.G),qfd;atol=2e-5,rtol=2e-5)
    for f in (false,true),g in (false,true),e in (false,true)
        Z=G.evaluate(a,pl,D;gradient=true,individual=true,posterior=true,
           fast=f,fast_gradient=g,fast_estep=e)
        @assert isequal(F.ll,Z.ll)&&isequal(F.G,Z.G)&&isequal(F.post,Z.post)
        Q=G.evaluate(a,pl,D;T=F.post,gradient=true,fast=f,fast_gradient=g)
        @assert isequal(Q0.ll,Q.ll)&&isequal(Q0.G,Q.G)
    end
    rank,complete,sv=G.identification(a,pl,D;maxrows=10000)
    @assert rank==length(a)&&complete
    println("Conditional latent mean regression analytic gradient, Q, positive signs, cache and rank passed.")
end

# Verify split objective and Newton update on missing pairs.
let
    plan,a=fixture()
    D=G.Data(X,ics,cvec)
    E=G.evaluate(a,plan,D;posterior=true)
    P=G.mixing_problem(plan,D,E.post)
    Q=G.evaluate(a,plan,D;T=E.post,gradient=true)
    Qm=G.evaluate(a,plan,D;T=E.post,gradient=true,measurement_only=true)
    L=G.mixing_eval(a[P.beta],P)
    @assert isapprox(Q.ll,Qm.ll+L.ll;atol=1e-10)
    @assert isapprox(vec(Q.G)[P.beta],L.grad;atol=1e-10)
    @assert isapprox(L.grad,ForwardDiff.gradient(x->G.mixing_eval(x,P).ll,a[P.beta]);atol=1e-9)
    @assert isapprox(-L.H,ForwardDiff.jacobian(x->G.mixing_eval(x,P).grad,a[P.beta]);atol=1e-9)
    b,ok=G.mixing_update(a,plan,D,E.post;inner_maxit=100,gtol=nothing)
    @assert ok && G.mixing_eval(b[P.beta],P).ll>=L.ll
    @assert b[setdiff(eachindex(a),P.beta)]==a[setdiff(eachindex(a),P.beta)]
    println("Separated logistic objective, exact Hessian, and Newton update passed.")
end

# Observed sensitivity vs independent differentiable bivariate quadrature.
let
    plan,a=fixture()
    D=G.Data(X,ics,cvec)
    H=G.sensitivity(a,plan,D;fast=false,fast_gradient=false,fast_estep=false)
    Href=-ForwardDiff.hessian(x->ad_ll(x,plan,D),a)
    @assert isapprox(H,Href;atol=2e-3,rtol=2e-3)
    println("Observed sensitivity agrees with independent AD Hessian.")
end

# Positive loading Jacobian must not shrink when approaching the open boundary.
let
    plan,a=fixture()
    kinds=copy(plan.kinds);kinds[1]=3
    p2=G.Plan(plan.p,plan.c,plan.blocks[1].q,plan.blocks[2].q,length(plan.beta),
              plan.ids,plan.fixed,kinds,plan.order,plan.lo,plan.hi,plan.pred,plan.cholmode)
    a[1]=1e-12
    b,J,_=G.decode_jacobian(a,p2)
    @assert b[plan.blocks[1].L[1]]==1e-12
    @assert J[plan.blocks[1].L[1],1]==1.
    a[1]=0.
    rejected=false
    try G.decode(a,p2) catch err; rejected=err isa DomainError; end
    @assert rejected
    println("Natural positive anchor derivative and open boundary passed.")
end
