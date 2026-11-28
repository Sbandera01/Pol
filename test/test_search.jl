@testset "Búsqueda: SA y TS" begin
    inst = subinstance(load_solomon("C101"), 8)
    init = construct_greedy(inst; rng = MersenneTwister(11))
    _, oracle = oracle_solution(inst)

    sa = simulated_annealing(inst, init; rng = MersenneTwister(12), iters = 80_000)
    @test is_valid(inst, sa.best)
    @test sa.best_cost <= sa.initial_cost + 1e-9
    @test sa.best_cost <= oracle * 1.01 + 1e-6
    @test sa.t0 > 0.0

    ts = tabu_search(inst, init; rng = MersenneTwister(13), iters = 1_500, samples = 120)
    @test is_valid(inst, ts.best)
    @test ts.best_cost <= ts.initial_cost + 1e-9
    @test ts.best_cost <= oracle * 1.05 + 1e-6

    # Presupuesto temporal: debe respetarse de forma aproximada.
    timed = simulated_annealing(inst, init; rng = MersenneTwister(14),
                                iters = 10_000_000, max_seconds = 0.05)
    @test is_valid(inst, timed.best)
    @test timed.iterations < 10_000_000
end
