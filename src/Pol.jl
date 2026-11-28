module Pol

using Random: AbstractRNG, default_rng, shuffle!, randperm

include("core/types.jl")
include("core/cost.jl")
include("core/feasibility.jl")
include("moves/moves.jl")
include("construct/greedy.jl")
include("construct/savings.jl")
include("metaheur/common.jl")
include("metaheur/descent.jl")
include("metaheur/sa.jl")
include("metaheur/tabu.jl")
include("metaheur/lns.jl")
include("metaheur/solve.jl")
include("io/solomon.jl")

export LatLon, Instance, Solution, CostParams, DEFAULT_COST
export make_instance
export cost, route_cost, route_is_feasible, evaluate_route, total_distance, n_routes_used
export route_load, route_finish
export is_valid, is_partition, is_capacity_feasible, is_time_feasible, is_feasible
export parse_solomon, load_solomon, solomon_files, solomon_dir

export Move, Relocate, OrOpt, SwapMove, TwoOpt, TwoOptStar, MoveWorkspace
export delta, apply!, undo!, random_move, move_attributes
export construct_greedy, construct_savings, construct_singletons
export SearchResult, calibrate_t0, descent, descent!, simulated_annealing, tabu_search, lns, solve

end # module Pol
