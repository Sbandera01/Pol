using Test
using Pol
using Random

include("helpers.jl")

@testset "Pol" begin
    include("test_solomon.jl")
    include("test_feasibility.jl")
    include("test_cost.jl")
    include("test_construct.jl")
    include("test_moves.jl")
    include("test_search.jl")
    include("test_lns.jl")
end
