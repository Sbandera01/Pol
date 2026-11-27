# Validación de `cost` contra un oráculo exacto independiente.
#
# El oráculo usa una implementación distinta y deliberadamente ingenua:
#   1. enumera todas las permutaciones de clientes,
#   2. parte cada permutación en rutas contiguas con un DP (Split),
#   3. se queda con el mínimo.
#
# Es exacto porque cualquier conjunto de rutas puede concatenarse en una
# permutación, y el DP recupera la mejor partición en rutas de esa permutación.

function naive_route(inst::Pol.Instance, route)
    t = 0.0
    d = 0.0
    pen = 0.0
    prev = inst.depot

    for c in route
        dx = inst.xy[prev][1] - inst.xy[c][1]
        dy = inst.xy[prev][2] - inst.xy[c][2]
        step = hypot(dx, dy)
        d += step
        t += step

        ready, due = inst.tw[c]
        t = max(t, ready)
        if t > due
            pen += inst.weight[c] * ((t - due) / (inst.horizon[c] - due))^2
        end
        t += inst.service[c]
        prev = c
    end

    dx = inst.xy[prev][1] - inst.xy[inst.depot][1]
    dy = inst.xy[prev][2] - inst.xy[inst.depot][2]
    step = hypot(dx, dy)
    d += step
    t += step

    return d, pen
end

function for_each_perm!(f, v, k = 1)
    if k > length(v)
        f(v)
        return
    end
    for i in k:length(v)
        v[k], v[i] = v[i], v[k]
        for_each_perm!(f, v, k + 1)
        v[k], v[i] = v[i], v[k]
    end
    return
end

function oracle_solution(inst::Pol.Instance)
    n = inst.n
    perm = collect(Int32, 2:(n + 1))

    bestval = Ref(Inf)
    bestperm = Ref{Vector{Int32}}(Int32[])
    bestpar = Ref{Vector{Int}}(Int[])

    for_each_perm!(perm) do p
        dp = fill(Inf, n + 1)
        dp[1] = 0.0
        par = zeros(Int, n + 1)

        for i in 1:n
            load = 0.0
            for j in i:-1:1
                load += inst.demand[p[j]]
                load <= inst.cap[1] + 1e-9 || break
                d, pen = naive_route(inst, @view p[j:i])
                val = dp[j] + d + pen
                if val < dp[i + 1]
                    dp[i + 1] = val
                    par[i + 1] = j
                end
            end
        end

        if dp[n + 1] < bestval[]
            bestval[] = dp[n + 1]
            bestperm[] = copy(p)
            bestpar[] = copy(par)
        end
    end

    routes = Vector{Vector{Int32}}()
    i = n
    while i >= 1
        j = bestpar[][i + 1]
        pushfirst!(routes, bestperm[][j:i])
        i = j - 1
    end

    return Solution(routes), bestval[]
end

function subinstance(inst::Pol.Instance, k::Integer)
    idx = 1:(k + 1)
    return make_instance(;
        name = "$(inst.name)-sub$k",
        xy = inst.xy[idx],
        demand = inst.demand[idx],
        tw = inst.tw[idx],
        service = inst.service[idx],
        cap = inst.cap[1],
        vehicles = inst.vehicles,
    )
end

@testset "cost: oráculo exacto (n ≤ 8)" begin
    for (name, k) in (("C101", 4), ("R101", 5), ("RC101", 6), ("C201", 7), ("R201", 8))
        full = load_solomon(name)
        inst = subinstance(full, k)

        sol, oracle = oracle_solution(inst)

        @test is_partition(inst, sol)
        @test is_capacity_feasible(inst, sol)
        @test isapprox(cost(inst, sol), oracle; atol = 1e-6)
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
end
