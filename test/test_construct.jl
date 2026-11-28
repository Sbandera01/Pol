@testset "Construcción" begin
    for name in ("C101", "R101", "RC101", "C201", "R201")
        inst = load_solomon(name)
        sol = construct_greedy(inst; rng = MersenneTwister(1))
        @test is_partition(inst, sol)
        @test is_capacity_feasible(inst, sol)
        @test is_time_feasible(inst, sol)
        @test n_routes_used(sol) >= 1
        @test isfinite(cost(inst, sol))
    end

    inst = subinstance(load_solomon("C101"), 20)
    for order in (:edd, :demand, :random)
        sol = construct_greedy(inst; rng = MersenneTwister(2), order = order)
        @test is_partition(inst, sol)
        @test is_capacity_feasible(inst, sol)
    end

    tiny = subinstance(load_solomon("C101"), 5)
    singleton = construct_singletons(tiny)
    @test is_partition(tiny, singleton)
    @test n_routes_used(singleton) == 5
end

@testset "Construcción: savings" begin
    for name in ("C101", "R101", "RC101", "C201", "R201")
        inst = load_solomon(name)
        sol = construct_savings(inst)
        @test is_partition(inst, sol)
        @test is_capacity_feasible(inst, sol)
        @test is_time_feasible(inst, sol)
        @test isfinite(cost(inst, sol))
    end
end
