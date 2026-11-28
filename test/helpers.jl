# Helpers de test: oráculo exacto independiente y subinstancias.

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
