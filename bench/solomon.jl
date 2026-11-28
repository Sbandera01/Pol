# Benchmark Solomon C1/C2 contra la mejor solución conocida (BKS).
#
# Uso:
#   julia --project=. bench/solomon.jl                 # C1 + C2, 3 reinicios
#   julia --project=. bench/solomon.jl c101 r101       # instancias concretas
#   julia --project=. bench/solomon.jl --iters=20000 --restarts=4
#   julia --project=. bench/solomon.jl --check         # falla si gap medio >= 2%
#
# Objetivo jerárquico: primero vehículos, después distancia. Se consigue con
# `lambda_route = 1000` (coste fijo por vehículo usado).

using Pol
using Random
using Printf

include(joinpath(@__DIR__, "bks.jl"))

const BENCH_PARAMS = CostParams(lambda_route = 1000.0)

function run_instance(name::AbstractString; iters::Integer = 10_000,
                      restarts::Integer = 3, seed::Integer = 42)
    inst = load_solomon(name)
    rng = MersenneTwister(seed)

    t_start = time()
    res = solve(inst; rng = rng, p = BENCH_PARAMS, restarts = restarts,
                iters = iters, qmax = 50, t0 = 100.0)
    elapsed = time() - t_start

    veh = n_routes_used(res.best)
    dist = total_distance(inst, res.best)
    bveh, bdist = BKS[lowercase(name)]
    gap = 100 * (dist - bdist) / bdist
    feas = is_feasible(inst, res.best)

    @printf("%-5s  veh %2d/%2d  dist %8.2f/%8.2f  gap %6.2f%%  %5.1fs  feas=%s\n",
            name, veh, bveh, dist, bdist, gap, elapsed, feas)

    return (name = String(name), vehicles = veh, bks_vehicles = bveh,
            distance = dist, bks_distance = bdist, gap = gap,
            seconds = elapsed, feasible = feas)
end

function main(args)
    names = String[]
    iters = 10_000
    restarts = 3
    check = false

    for a in args
        if a == "--check"
            check = true
        elseif startswith(a, "--iters=")
            iters = parse(Int, split(a, "=")[2])
        elseif startswith(a, "--restarts=")
            restarts = parse(Int, split(a, "=")[2])
        else
            v = tryparse(Int, a)
            v === nothing ? push!(names, lowercase(a)) : (iters = v)
        end
    end

    if isempty(names)
        names = ["c10$i" for i in 1:9]
        append!(names, ["c20$i" for i in 1:8])
    end

    results = [run_instance(n; iters = iters, restarts = restarts) for n in names]

    println()
    mean_gap = sum(r.gap for r in results) / length(results)
    total_time = sum(r.seconds for r in results)
    all_feasible = all(r.feasible for r in results)
    @printf("gap medio: %.2f%%   tiempo total: %.1fs   factibles: %d/%d\n",
            mean_gap, total_time, count(r -> r.feasible, results), length(results))

    if check && (!all_feasible || mean_gap >= 2.0)
        println("CHECK FALLIDO: se exige gap medio < 2% y todas las soluciones factibles.")
        exit(1)
    end

    return results
end

main(ARGS)
