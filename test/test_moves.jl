@testset "Movimientos: delta, apply, undo" begin
    inst = subinstance(load_solomon("C101"), 15)
    rng = MersenneTwister(7)
    init = construct_greedy(inst; rng = MersenneTwister(3))

    sol = deepcopy(init)
    ws = MoveWorkspace()
    seen = Set{DataType}()

    for _ in 1:3000
        before = deepcopy(sol)
        c0 = cost(inst, sol)

        m = random_move(rng, sol)
        m === nothing && continue
        push!(seen, typeof(m))

        d = delta(inst, sol, m, ws)
        apply!(sol, m, ws)
        c1 = cost(inst, sol)

        @test isapprox(d, c1 - c0; atol = 1e-6, rtol = 1e-9)
        @test is_valid(inst, sol)

        undo!(sol, m, ws)
        @test sol == before
    end

    @test Relocate in seen
    @test SwapMove in seen
    @test TwoOpt in seen
    @test TwoOptStar in seen
    @test OrOpt in seen
end

@testset "Movimientos: casos límite" begin
    inst = subinstance(load_solomon("C101"), 6)
    sol = Solution([Int32[2, 3, 4], Int32[5, 6, 7], Int32[]])
    ws = MoveWorkspace()
    base = cost(inst, sol)

    # Relocate intra-ruta con j posterior al índice de origen.
    m = Relocate(Int32(1), Int32(1), Int32(1), Int32(3))
    d = delta(inst, sol, m, ws)
    apply!(sol, m, ws)
    @test sol.routes[1] == Int32[3, 4, 2]
    @test isapprox(d, cost(inst, sol) - base; atol = 1e-9)
    undo!(sol, m, ws)
    @test sol.routes[1] == Int32[2, 3, 4]

    # Mover a una ruta vacía: entra el coste fijo de ruta.
    pk = CostParams(lambda_route = 5.0)
    base_pk = cost(inst, sol, pk)
    m2 = Relocate(Int32(1), Int32(1), Int32(3), Int32(1))
    d2 = delta(inst, sol, m2, ws, pk)
    apply!(sol, m2, ws)
    @test isapprox(d2, cost(inst, sol, pk) - base_pk; atol = 1e-9)
    @test n_routes_used(sol) == 3
    undo!(sol, m2, ws)
    @test n_routes_used(sol) == 2

    # 2-opt* es involución.
    m3 = TwoOptStar(Int32(1), Int32(1), Int32(2), Int32(2))
    snapshot = deepcopy(sol)
    apply!(sol, m3, ws)
    undo!(sol, m3, ws)
    @test sol == snapshot

    # Or-opt intra-ruta: [2,3,4,5] → mover [2,3] tras 4.
    sol2 = Solution([Int32[2, 3, 4, 5], Int32[], Int32[]])
    base2 = cost(inst, sol2)
    m4 = OrOpt(Int32(1), Int32(1), Int32(2), Int32(1), Int32(2))
    d4 = delta(inst, sol2, m4, ws)
    apply!(sol2, m4, ws)
    @test sol2.routes[1] == Int32[4, 2, 3, 5]
    @test isapprox(d4, cost(inst, sol2) - base2; atol = 1e-9)
    undo!(sol2, m4, ws)
    @test sol2.routes[1] == Int32[2, 3, 4, 5]
end

@testset "Movimientos: modo estricto" begin
    inst = subinstance(load_solomon("C101"), 12)
    sol = construct_greedy(inst; rng = MersenneTwister(5))
    ws = MoveWorkspace()
    rng = MersenneTwister(6)

    for _ in 1:500
        m = random_move(rng, sol)
        m === nothing && continue

        before = deepcopy(sol)
        c0 = cost(inst, sol)
        d = delta(inst, sol, m, ws; strict = true)
        apply!(sol, m, ws)

        if isfinite(d)
            @test is_feasible(inst, sol)
            @test isapprox(d, cost(inst, sol) - c0; atol = 1e-6, rtol = 1e-9)
        else
            @test !is_feasible(inst, sol)
        end

        undo!(sol, m, ws)
        @test sol == before
    end
end
