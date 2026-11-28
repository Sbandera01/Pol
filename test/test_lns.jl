@testset "LNS, descent y solve" begin
    inst = subinstance(load_solomon("C101"), 20)
    init = construct_greedy(inst; rng = MersenneTwister(21))
    p = CostParams(lambda_route = 1000.0)

    # LNS: factible, no empeora y respeta el número de iteraciones.
    r = lns(inst, init; rng = MersenneTwister(22), iters = 400, qmax = 10, p = p)
    @test is_feasible(inst, r.best)
    @test r.best_cost <= r.initial_cost + 1e-9
    @test r.iterations == 400

    # Determinismo.
    r2 = lns(inst, init; rng = MersenneTwister(22), iters = 400, qmax = 10, p = p)
    @test r.best == r2.best

    # Presupuesto temporal del LNS.
    timed = lns(inst, init; rng = MersenneTwister(23), iters = 10_000_000,
                qmax = 10, p = p, max_seconds = 0.02)
    @test is_feasible(inst, timed.best)
    @test timed.iterations < 10_000_000

    # Descent: monotonía y factibilidad.
    d = descent(inst, init; max_passes = 30)
    @test is_feasible(inst, d.best)
    @test d.best_cost <= d.initial_cost + 1e-9

    # solve: determinismo, factibilidad y presupuesto.
    a = solve(inst; rng = MersenneTwister(31), restarts = 2, iters = 200,
              qmax = 10, p = p)
    b = solve(inst; rng = MersenneTwister(31), restarts = 2, iters = 200,
              qmax = 10, p = p)
    @test a.best == b.best
    @test is_feasible(inst, a.best)
    @test a.best_cost <= a.initial_cost + 1e-9

    elapsed = @elapsed timed2 = solve(inst; rng = MersenneTwister(32), restarts = 50,
                                     iters = 10_000, qmax = 10, p = p,
                                     max_seconds = 0.05)
    @test is_feasible(inst, timed2.best)
    @test timed2.iterations < 50 * 10_000
    @test elapsed < 5.0
end

@testset "Casos degenerados: TSP y CVRP" begin
    # TSP: un solo vehículo, capacidad y ventanas holgadas.
    n = 12
    xy = [(0.0, 0.0)]
    for i in 1:n
        θ = 2π * i / n
        push!(xy, (10.0 * cos(θ), 10.0 * sin(θ)))
    end
    tw = [(0.0, 1.0e6) for _ in 1:(n + 1)]
    tsp = make_instance(; name = "tsp", xy = xy, demand = zeros(n + 1),
                        tw = tw, service = zeros(n + 1), cap = 1.0e9, vehicles = 1)

    sol = solve(tsp; rng = MersenneTwister(41), restarts = 2, iters = 200, qmax = 6)
    @test is_partition(tsp, sol.best)
    @test is_feasible(tsp, sol.best)
    @test n_routes_used(sol.best) == 1

    # CVRP: ventanas amplias (C2) y capacidad activa.
    cvrp = subinstance(load_solomon("C201"), 20)
    r = solve(cvrp; rng = MersenneTwister(42), restarts = 2, iters = 300,
              qmax = 10, p = CostParams(lambda_route = 1000.0))
    @test is_partition(cvrp, r.best)
    @test is_feasible(cvrp, r.best)
    @test is_capacity_feasible(cvrp, r.best)
end
