using Pkg

root = normpath(joinpath(@__DIR__, ".."))
project = joinpath(root, "julia", "PMLRBridge")
isfile(joinpath(project, "src", "model", "PMLCFAEFA.jl")) || error("Run scripts/prepare.jl first")
VERSION == v"1.11.4" || error("This build requires Julia 1.11.4")
Pkg.activate(project)
manifest_path = joinpath(project, "Manifest.toml")
locked_manifest = read(manifest_path, String)
Pkg.instantiate()
Pkg.activate(; temp=true)
Pkg.add(Pkg.PackageSpec(name="PackageCompiler", version="2.4.5"))
using PackageCompiler
Pkg.activate(project)

output = joinpath(root, "Rpkg", "inst", "julia")
mkpath(dirname(output))
PackageCompiler.create_library(
    project, output;
    lib_name="pmlr",
    force=true,
    header_files=[joinpath(root, "julia", "pmlr.h")],
    cpu_target="generic",
)
read(manifest_path, String) == locked_manifest || error("Locked model manifest changed during compilation")
println("Compiled bundle ready in: ", output)
