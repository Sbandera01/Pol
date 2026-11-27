module Pol

include("core/types.jl")
include("core/cost.jl")
include("core/feasibility.jl")
include("io/solomon.jl")

export LatLon, Instance, Solution, CostParams, DEFAULT_COST
export make_instance
export cost, evaluate_route, route_load, route_finish
export is_valid, is_partition, is_capacity_feasible, is_time_feasible, is_feasible
export parse_solomon, load_solomon, solomon_files, solomon_dir

end # module Pol
