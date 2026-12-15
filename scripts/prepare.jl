using Pkg

root = normpath(joinpath(@__DIR__, ".."))
sourcedir = joinpath(root, "julia", "source")
project = joinpath(root, "julia", "PMLRBridge")
targetdir = joinpath(project, "src", "model")
mkpath(targetdir)

for name in ("MixCFAEFA.jl", "Sgr.jl", "PMLCFAEFA.jl")
    source = read(joinpath(sourcedir, name), String)
    if name == "PMLCFAEFA.jl"
        dependency_import = "using MixCFAEFA, Sgr,"
        occursin(dependency_import, source) || error("Cannot find module imports")
        source = replace(source, dependency_import => "using ..MixCFAEFA, ..Sgr,"; count=1)
        source = replace(source, "Optim.only_fg!" => "Optim.NLSolversBase.only_fg!")

        restart_loop = "while code_error == 0.0\n"
        bounded_restart_loop = "while code_error == 0.0 && iter_err <= maxNumRestart\n"
        if occursin(restart_loop, source)
            source = replace(source, restart_loop => bounded_restart_loop; count=1)
        elseif !occursin(bounded_restart_loop, source)
            error("Cannot find bounded restart loop")
        end
        ending = "    return vcat(res,err_0_count)"
        occursin(ending, source) || error("Cannot find return statement")
        source = replace(source, ending => "    code_error == 0.0 && error(\"Maximum number of restarts reached\")\n" * ending; count=1)
    end
    write(joinpath(targetdir, name), source)
end

VERSION.major == 1 && VERSION.minor == 11 || error("This build requires Julia 1.11")
Pkg.activate(project)
manifest_path = joinpath(project, "Manifest.toml")
if isfile(manifest_path)
    locked_manifest = read(manifest_path, String)
    Pkg.instantiate()
    read(manifest_path, String) == locked_manifest || error("Locked model manifest changed during instantiation")
else
    # Resolve current compatible dependencies on a fresh checkout.
    Pkg.instantiate()
end
Pkg.status(; mode=Pkg.PKGMODE_MANIFEST)
println("Julia sources prepared: ", project)
