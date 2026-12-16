module PMLRBridge

using Random, LinearAlgebra, Combinatorics

include("model/MixCFAEFA.jl")
include("model/Sgr.jl")
include("model/PMLCFAEFA.jl")
include("GeneralPML.jl")

const LAST_RESULT = Ref(Float64[])
const LAST_ERROR = Ref("")

Base.@ccallable function pmlr_fit_controlled(
    xp::Ptr{Int64}, covp::Ptr{Cdouble},
    n::Cint, p::Cint, q::Cint, K::Cint, c::Cint, ncov::Cint,
    tol::Cdouble, maxit::Cint, maxrest::Cint, replix::Cint,
    fixthresholds::Cdouble, latentmeans::Cdouble,
    lp::Ptr{Cdouble}, has_l::Cint, verbose::Cint, fast::Cint,
    seed::Cint, initialp::Ptr{Cdouble}, initial_len::Cint,
)::Cint
    try
        LAST_RESULT[] = Float64[]
        LAST_ERROR[] = ""
        X = copy(unsafe_wrap(Array, xp, (Int(n), Int(p)); own=false))
        covariates = copy(unsafe_wrap(Array, covp, (Int(n), Int(ncov)); own=false))
        loading_structure = has_l == 1 ? copy(unsafe_wrap(Array, lp, (Int(p), Int(q)); own=false)) : false
        seed >= -1 || throw(ArgumentError("seed must be nonnegative or -1"))
        initial_len >= 0 || throw(ArgumentError("Invalid parametr length"))
        0 <= fast <= 7 || throw(ArgumentError("Invalid fast flags"))
        fast != 0 && !(latentmeans == 1 && fixthresholds == 0) &&
            throw(ArgumentError("Fast options support latentmeans=1 and fixthrehsolds=0 only"))
        PMLCFAEFA.PML_FAST_GRADIENT[] = (fast & Cint(2)) != 0
        PMLCFAEFA.PML_FAST_ESTEP[] = (fast & Cint(4)) != 0
        fast_objective = (fast & Cint(1)) != 0
        if initial_len == 0
            seed >= 0 && Random.seed!(Int(seed))
            result = PMLCFAEFA.PMLcfaefa(
                X, Int(p), Int(q), Int(K), Int(c), covariates,
                Float64(tol), Int(maxit), Int(maxrest), Int(replix),
                Float64(fixthresholds), loading_structure, Float64(latentmeans), false, verbose != 0, fast_objective,
            )
        else
            latentmeans == 1 && fixthresholds == 0 ||
                throw(ArgumentError("Custom parametr supports latentmeans=1 and fixthrehsolds=0 only"))
            pn, qn, kn, cn, ncovn = Int(p), Int(q), Int(K), Int(c), Int(ncov)
            npar = (cn-1)*pn + pn + div(qn*(qn-1),2) + (cn-3)*pn +
                   pn*kn - div(kn*(kn-1),2) + pn + kn + ncovn
            initialp != C_NULL && initial_len == npar ||
                throw(ArgumentError("Invalid parametr length; expected $npar"))
            theta = copy(unsafe_wrap(Array, initialp, (Int(initial_len),); own=false))
            all(isfinite, theta) || throw(ArgumentError("parametr must be finite"))
            L = loading_structure === false ?
                kron(reshape(Diagonal(ones(qn)), qn, qn), ones(div(pn, qn))) : loading_structure
            pairsindex = mapreduce(permutedims, hcat, collect(combinations(1:pn, 2))')
            indices = [i + (j-1)*pn for j in 1:kn for i in j:pn]
            PMLCFAEFA.PML_VERBOSE[] = verbose != 0
            PMLCFAEFA.PML_FAST[] = fast_objective
            PMLCFAEFA.PML_RESTART[] = 1
            seed >= 0 && Random.seed!(Int(seed))
            if verbose != 0
                println("PML restart=1/1 stage=provided_parameters")
                flush(stdout)
            end
            # One EM attempt from the supplied vector, without random starts.
            fit = PMLCFAEFA.EMparsMixlm(
                theta, Float64(tol), X, pn, qn, kn, cn, covariates,
                ncovn, Int(maxit), L, indices, pairsindex,
            )
            result = vcat(fit, 0.0)
        end
        LAST_RESULT[] = Float64.(result)
        return Cint(0)
    catch err
        LAST_ERROR[] = sprint(showerror, err, catch_backtrace())
        LAST_RESULT[] = Float64[]
        return Cint(1)
    end
end

# Preserve the original C entry point for callers without initialization controls.
Base.@ccallable function pmlr_fit(
    xp::Ptr{Int64}, covp::Ptr{Cdouble},
    n::Cint, p::Cint, q::Cint, K::Cint, c::Cint, ncov::Cint,
    tol::Cdouble, maxit::Cint, maxrest::Cint, replix::Cint,
    fixthresholds::Cdouble, latentmeans::Cdouble,
    lp::Ptr{Cdouble}, has_l::Cint, verbose::Cint, fast::Cint,
)::Cint
    return pmlr_fit_controlled(xp, covp, n, p, q, K, c, ncov, tol,
        maxit, maxrest, replix, fixthresholds, latentmeans, lp,
        has_l, verbose, Cint(fast != 0), Cint(-1), Ptr{Cdouble}(C_NULL), Cint(0))
end

Base.@ccallable function pmlr_general_fit(request::Ptr{Cdouble}, n::Cint)::Cint
    try
        LAST_RESULT[] = Float64[]
        LAST_ERROR[] = ""
        n>0 && request!=C_NULL || throw(ArgumentError("Empty general model request"))
        values=copy(unsafe_wrap(Array,request,(Int(n),);own=false))
        LAST_RESULT[]=GeneralPML.run(values)
        return Cint(0)
    catch err
        LAST_ERROR[]=sprint(showerror,err,catch_backtrace())
        LAST_RESULT[]=Float64[]
        return Cint(1)
    end
end

Base.@ccallable function pmlr_result_length()::Cint
    return Cint(length(LAST_RESULT[]))
end

Base.@ccallable function pmlr_copy_result(dest::Ptr{Cdouble}, capacity::Cint)::Cint
    values = LAST_RESULT[]
    if capacity < length(values) || dest == C_NULL
        return Cint(1)
    end
    GC.@preserve values begin
        unsafe_copyto!(dest, pointer(values), length(values))
    end
    return Cint(0)
end

Base.@ccallable function pmlr_last_error(dest::Ptr{UInt8}, capacity::Cint)::Cint
    if capacity <= 0 || dest == C_NULL
        return Cint(0)
    end
    bytes = codeunits(LAST_ERROR[])
    count = min(length(bytes), Int(capacity) - 1)
    for i in 1:count
        unsafe_store!(dest, bytes[i], i)
    end
    unsafe_store!(dest, UInt8(0), count + 1)
    return Cint(count)
end

end
