@testset "Factibilidad" begin
    # Depósito (0,0) + dos clientes a distancia 1.
    inst = make_instance(;
        name = "tiny",
        xy = [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0)],
        demand = [0.0, 1.0, 1.0],
        tw = [(0.0, 100.0), (0.0, 100.0), (0.0, 100.0)],
        service = [0.0, 0.0, 0.0],
        cap = 1.0,
        vehicles = 2,
    )

    @test is_valid(inst, Solution([Int32[2, 3]]))
    @test is_partition(inst, Solution([Int32[2, 3]]))
    @test !is_capacity_feasible(inst, Solution([Int32[2, 3]]))
    @test is_capacity_feasible(inst, Solution([Int32[2], Int32[3]]))
    @test is_time_feasible(inst, Solution([Int32[2, 3]]))
    @test is_feasible(inst, Solution([Int32[2], Int32[3]]))
    @test !is_feasible(inst, Solution([Int32[2, 3]]))

    # Duplicados y clientes fuera de rango.
    @test !is_valid(inst, Solution([Int32[2, 2]]))
    @test !is_valid(inst, Solution([Int32[2], Int32[2]]))
    @test !is_valid(inst, Solution([Int32[2]], Int32[2]))
    @test !is_valid(inst, Solution([Int32[7]]))
    @test !is_valid(inst, Solution([Int32[1]]))

    # Falta un cliente.
    @test is_valid(inst, Solution([Int32[2]]))
    @test !is_partition(inst, Solution([Int32[2]]))

    # Ventana dura incumplida: due = 0.5 y la llegada es 1.0.
    tight = make_instance(;
        name = "tight",
        xy = [(0.0, 0.0), (1.0, 0.0)],
        demand = [0.0, 1.0],
        tw = [(0.0, 100.0), (0.0, 0.5)],
        service = [0.0, 0.0],
        cap = 10.0,
        vehicles = 1,
    )
    @test !is_time_feasible(tight, Solution([Int32[2]]))
    @test !is_feasible(tight, Solution([Int32[2]]))
    @test evaluate_route(tight, Int32[2]).penalty > 0.0

    # Esperar hasta el ready time es factible.
    late_ready = make_instance(;
        name = "wait",
        xy = [(0.0, 0.0), (1.0, 0.0)],
        demand = [0.0, 1.0],
        tw = [(0.0, 100.0), (5.0, 10.0)],
        service = [0.0, 0.0],
        cap = 10.0,
        vehicles = 1,
    )
    @test is_time_feasible(late_ready, Solution([Int32[2]]))
    @test evaluate_route(late_ready, Int32[2]).finish ≈ 6.0
end
