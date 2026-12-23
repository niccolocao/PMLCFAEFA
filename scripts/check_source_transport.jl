println("Source Julia process started"); flush(stdout)
using PMLRBridge, LinearAlgebra
BLAS.set_num_threads(1)
println("Julia module loaded"); flush(stdout)
input, output = ARGS
request = open(input) do f
    read!(f, Vector{Float64}(undef, filesize(input) ÷ sizeof(Float64)))
end
println("Request header: ", request[1:13]); flush(stdout)
G=PMLRBridge.GeneralPML
R=G.read_request(request)
println("Parsed request: ", size(R.D.X), ", free parameters: ", length(R.a)); flush(stdout)
result = G.run(request)
println("Processed request; output length: ", length(result)); flush(stdout)
open(output, "w") do f
    write(f, result)
end
