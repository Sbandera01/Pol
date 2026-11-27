using Test
using Pol

@testset "Pol" begin
    include("test_solomon.jl")
    include("test_feasibility.jl")
    include("test_cost.jl")
end
