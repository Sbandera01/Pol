# Validación de `cost` contra un oráculo exacto independiente.
#
# El oráculo (en helpers.jl) usa una implementación distinta y deliberadamente
# ingenua: enumera todas las permutaciones de clientes y parte cada una en rutas
# contiguas con un DP (Split). Es exacto porque cualquier conjunto de rutas puede
# concatenarse en una permutación.

@testset "cost: oráculo exacto (n ≤ 8)" begin
    # λ_late = 0: el oráculo solo modela distancia + penalización convexa.
    p0 = CostParams(lambda_late = 0.0)
    for (name, k) in (("C101", 4), ("R101", 5), ("RC101", 6), ("C201", 7), ("R201", 8))
        full = load_solomon(name)
        inst = subinstance(full, k)

        sol, oracle = oracle_solution(inst)

        @test is_partition(inst, sol)
        @test is_capacity_feasible(inst, sol)
        @test isapprox(cost(inst, sol, p0), oracle; atol = 1e-6)
    end
end

@testset "cost: penalizaciones" begin
    inst = make_instance(;
        name = "pen",
        xy = [(0.0, 0.0), (1.0, 0.0)],
        demand = [0.0, 1.0],
        tw = [(0.0, 100.0), (0.0, 100.0)],
        service = [0.0, 0.0],
        cap = 10.0,
        vehicles = 1,
    )

    # Un cliente sin asignar: solo λ_u por cliente.
    p = CostParams(lambda_u = 7.0)
    @test cost(inst, Solution(Vector{Int32}[], Int32[2]), p) == 7.0
    @test cost(inst, Solution(Vector{Int32}[]), p) == 0.0

    # Ruta ida y vuelta: 2 unidades de distancia.
    @test cost(inst, Solution([Int32[2]])) ≈ 2.0

    # Exceso de capacidad: λ_q por unidad.
    pq = CostParams(lambda_q = 3.0)
    overloaded = Solution([Int32[2]])
    inst_small = make_instance(;
        name = "small",
        xy = [(0.0, 0.0), (1.0, 0.0)],
        demand = [0.0, 5.0],
        tw = [(0.0, 100.0), (0.0, 100.0)],
        service = [0.0, 0.0],
        cap = 2.0,
        vehicles = 1,
    )
    @test cost(inst_small, overloaded, pq) ≈ 2.0 + 3.0 * 3.0

    # Coste fijo por ruta usada: solo cuentan las rutas no vacías.
    pk = CostParams(lambda_route = 10.0)
    two = Solution([Int32[2], Int32[]])
    @test cost(inst, two, pk) ≈ 2.0 + 10.0
    @test n_routes_used(two) == 1
end
