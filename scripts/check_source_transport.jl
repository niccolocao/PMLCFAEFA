using PMLRBridge
input, output = ARGS
request = open(input) do f
    read!(f, Vector{Float64}(undef, filesize(input) ÷ sizeof(Float64)))
end
result = PMLRBridge.GeneralPML.run(request)
open(output, "w") do f
    write(f, result)
end
