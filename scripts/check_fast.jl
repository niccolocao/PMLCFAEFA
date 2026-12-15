using PMLRBridge, Random, LinearAlgebra, Combinatorics

const M = PMLRBridge.PMLCFAEFA
reference_source = read(`git show a775dc9f52cd09ee506c7287f8e9256df328a3cb:julia/source/PMLCFAEFA.jl`,String)
reference_source = replace(reference_source,"module PMLCFAEFA" => "module PMLCFAEFA_reference";count=1)
reference_source = replace(reference_source,"using MixCFAEFA, Sgr," => "using ..MixCFAEFA, ..Sgr,";count=1)
reference_source = replace(reference_source,"Optim.only_fg!" => "Optim.NLSolversBase.only_fg!")
Base.include_string(PMLRBridge,reference_source,"PMLCFAEFA_reference.jl")
const REF = PMLRBridge.PMLCFAEFA_reference
REF.PML_VERBOSE[] = false
REF.PML_FAST[] = false
M.PML_VERBOSE[] = false
BLAS.set_num_threads(1)

function options!(objective, gradient, estep)
    M.PML_FAST[] = objective
    M.PML_FAST_GRADIENT[] = gradient
    M.PML_FAST_ESTEP[] = estep
end

function check_case(c,K,with_covariates)
    Random.seed!(511+c+K)
    n,p,q = 48,6,2
    z = randn(n)
    X = [searchsortedlast(collect(range(-1.3,1.3,length=c-1)),z[r]+0.8*randn())+1
         for r in 1:n, j in 1:p]
    ics = with_covariates ? hcat(ones(n),randn(n),Float64.(rand(Bool,n))) : ones(n,1)
    ncov = size(ics,2)
    L = kron(Matrix{Float64}(I,q,q),ones(div(p,q),1))
    pairs = mapreduce(permutedims,hcat,collect(combinations(1:p,2))')
    indices = [i+(j-1)*p for j in 1:K for i in j:p]
    theta = vcat(repeat(collect(range(-1.3,1.3,length=c-1)),inner=p),
                 fill(0.9,p),0.2,repeat(collect(range(0.2,1.6,length=c-1))[3:end],inner=p),
                 [(-1.0)^i*(0.15+0.03*i) for i in 1:length(indices)],
                 ones(p),fill(0.2,K),with_covariates ? [log(3.0),0.4,-0.5] : [log(3.0)])
    e(t,flag) = begin
        M.PML_FAST_ESTEP[] = flag
        M.E_stepMixlm(t,q,K,p,n,c,X,ics,ncov,pairs,L,indices,true)
    end
    options!(false,false,false)
    for t in (theta,theta .+ 0.015)
        E = e(t,false)
        @assert all(isfinite,E)
        @assert isequal(E,REF.E_stepMixlm(t,q,K,p,n,c,X,ics,ncov,pairs,L,indices,true)) "Previous E-step differs"
        @assert isequal(E,e(t,true))
        M.PML_FAST_ESTEP[] = false
        ll = M.E_stepMixlm(t,q,K,p,n,c,X,ics,ncov,pairs,L,indices,false)
        M.PML_FAST_ESTEP[] = true
        @assert isfinite(ll) && isequal(ll,M.E_stepMixlm(t,q,K,p,n,c,X,ics,ncov,pairs,L,indices,false))
        T = repeat(1 ./sum(E,dims=2),1,2).*E
        x = t[1:end-ncov]
        W = M.pml_pair_category_weights(X,T,pairs,c)
        G = zeros(length(x))
        options!(false,false,false)
        F = M.fglm!(0.0,G,x,X,T,p,q,K,c,n,pairs,L,indices,nothing)
        @assert isfinite(F) && all(isfinite,G)
        Gref = zeros(length(x))
        Fref = REF.fglm!(0.0,Gref,x,X,T,p,q,K,c,n,pairs,L,indices,nothing)
        @assert isequal(F,Fref) && isequal(G,Gref) "Previous objective or gradient differs"
        for objective in (false,true), gradient in (false,true)
            options!(objective,gradient,false)
            G2 = zeros(length(x))
            F2 = M.fglm!(0.0,G2,x,X,T,p,q,K,c,n,pairs,L,indices,objective ? W : nothing)
            @assert isequal(F,F2) "Objective differs"
            @assert isequal(G,G2) "Gradient differs"
            G3 = zeros(length(x))
            M.fglm!(nothing,G3,x,X,T,p,q,K,c,n,pairs,L,indices,objective ? W : nothing)
            @assert isequal(G,G3) "Gradient-only evaluation differs"
        end
    end
    function fit(flags,maxit,tol)
        options!(flags...)
        Random.seed!(123)
        M.EMparsMixlm(copy(theta),tol,X,p,q,K,c,ics,ncov,maxit,L,indices,pairs)
    end
    for maxit in (1,3)
        reference = fit((false,false,false),maxit,1e-2)
        @assert all(isfinite,reference)
        Random.seed!(123)
        old = REF.EMparsMixlm(copy(theta),1e-2,X,p,q,K,c,ics,ncov,maxit,L,indices,pairs)
        @assert isequal(reference,old) "Previous EM differs"
        for flags in ((true,false,false),(false,true,false),(false,false,true),(true,true,true))
            @assert isequal(reference,fit(flags,maxit,1e-2)) "EM result differs"
        end
    end
    # Compare a complete run as well, at a coarser tolerance to bound CI cost.
    if c == 4 && with_covariates
        reference = fit((false,false,false),300,0.1)
        @assert reference[end] == 1.0 "Reference EM did not converge"
        accelerated = fit((true,true,true),300,0.1)
        @assert isequal(reference,accelerated) "Converged EM differs"
    end
    println("Exact Julia checks passed: c=",c," K=",K," mixing covariates=",with_covariates)
end

check_case(4,1,false)
check_case(4,1,true)
check_case(5,2,true)
options!(false,false,false)
