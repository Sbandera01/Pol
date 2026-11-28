# Large Neighborhood Search (ruin & recreate).
#
# Motivación: el SA con movimientos locales no puede vaciar una ruta, porque
# sacar al último cliente exige una cadena de movimientos que empeora mucho el
# coste intermedio. LNS sí: destruye una vecindad grande (incluida una ruta
# entera) y la reconstruye de golpe, de modo que el número de vehículos puede
# bajar en una sola iteración.
#
# Operadores de destrucción:
#   - random: clientes al azar.
#   - related (Shaw): clientes cercanos en espacio, tiempo y carga.
#   - worst: clientes con mayor contribución al coste de su ruta.
#   - route: una ruta completa (el mecanismo de reducción de flota).
#
# Reparación: inserción voraz con capacidad dura y ventanas duras. Si un cliente
# no cabe en ninguna ruta existente se abre una ruta vacía; como el número de
# vehículos de Solomon es una cota holgada, la reparación siempre termina en una
# solución factible.
#
# Aceptación: Metropolis-Hastings con enfriamiento geométrico. El incumbente
# factible se guarda aparte.

"""
    lns(inst, init; kwargs...) -> SearchResult

Búsqueda de gran vecindad. Palabras clave:

- `iters`: iteraciones de destroy/repair.
- `qmin`, `qmax`: tamaño de la vecindad destruida.
- `p`: `CostParams` (usar `lambda_route > 0` para minimizar flota).
- `t0`, `t_end`: temperatura inicial y final.
- `max_seconds`: presupuesto de reloj monotónico.
"""
function lns(inst::Instance, init::Solution;
    rng::AbstractRNG = default_rng(),
    iters::Integer = 3_000,
    p::CostParams = DEFAULT_COST,
    qmin::Integer = 5,
    qmax::Integer = 30,
    t0::Float64 = 100.0,
    t_end::Float64 = 0.5,
    reheat_after::Integer = 0,
    max_seconds::Union{Nothing,Float64} = nothing,
)
    cur = deepcopy(init)
    cur_cost = cost(inst, cur, p)
    init_cost = cur_cost

    best = deepcopy(cur)
    best_cost = cur_cost
    best_feas = is_feasible(inst, cur) ? deepcopy(cur) : nothing
    best_feas_cost = best_feas === nothing ? Inf : cur_cost

    n = Int(inst.n)
    qmin = clamp(qmin, 1, n)
    qmax = clamp(qmax, qmin, n)

    T = t0
    alpha = t_end < t0 ? (t_end / t0)^(1 / max(iters, 1)) : 1.0
    t_start = time_ns()
    accepted = 0
    done = 0
    last_improve = 0

    for it in 1:iters
        if max_seconds !== nothing && (it == 1 || (it & 31) == 0)
            (time_ns() - t_start) / 1e9 >= max_seconds && break
        end

        cand = deepcopy(cur)
        q = rand(rng, qmin:qmax)
        removed = _destroy!(inst, cand, q, rng, p)
        _repair!(inst, cand, removed, rng, p)

        cand_cost = cost(inst, cand, p)
        d = cand_cost - cur_cost

        if isempty(cand.unassigned) && (d <= 0.0 || rand(rng) < exp(-d / T))
            cur = cand
            cur_cost = cand_cost
            accepted += 1

            if cur_cost < best_cost - 1e-9
                best = deepcopy(cur)
                best_cost = cur_cost
                last_improve = it
            end

            if cur_cost < best_feas_cost - 1e-9 && is_feasible(inst, cur)
                best_feas = deepcopy(cur)
                best_feas_cost = cur_cost
            end
        end

        T = max(T * alpha, t_end)

        if reheat_after > 0 && it - last_improve >= reheat_after
            T = t0
            cur = deepcopy(best)
            cur_cost = best_cost
            last_improve = it
        end

        done = it
    end

    if best_feas !== nothing
        return SearchResult(best_feas, best_feas_cost, init_cost, done, accepted, t0)
    end
    return SearchResult(best, best_cost, init_cost, done, accepted, t0)
end

# ---------------------------------------------------------------------------
# Destrucción
# ---------------------------------------------------------------------------

@inline function _random_active(rng::AbstractRNG, routes::Vector{Vector{Int32}})
    k = length(routes)
    for _ in 1:16
        r = rand(rng, 1:k)
        isempty(routes[r]) || return r
    end
    return findfirst(!isempty, routes) === nothing ? 0 : findfirst(!isempty, routes)
end

function _destroy!(inst::Instance, sol::Solution, q::Integer, rng::AbstractRNG,
                   p::CostParams)
    u = rand(rng)
    if u < 0.30
        return _destroy_random!(sol, q, rng)
    elseif u < 0.60
        return _destroy_related!(inst, sol, q, rng)
    elseif u < 0.85
        return _destroy_worst!(inst, sol, q, rng, p)
    else
        return _destroy_route!(sol, rng)
    end
end

function _destroy_random!(sol::Solution, q::Integer, rng::AbstractRNG)
    removed = Int32[]
    sizehint!(removed, q)
    for _ in 1:q
        r = _random_active(rng, sol.routes)
        r == 0 && break
        route = sol.routes[r]
        i = rand(rng, 1:length(route))
        push!(removed, route[i])
        deleteat!(route, i)
    end
    return removed
end

function _destroy_related!(inst::Instance, sol::Solution, q::Integer, rng::AbstractRNG)
    r = _random_active(rng, sol.routes)
    r == 0 && return Int32[]
    route = sol.routes[r]
    i = rand(rng, 1:length(route))
    seed = route[i]
    removed = Int32[seed]
    deleteat!(route, i)

    while length(removed) < q
        ref = removed[rand(rng, 1:length(removed))]
        best_c = Int32(0)
        best_r = 0
        best_i = 0
        best_s = Inf

        for (rr, rt) in enumerate(sol.routes)
            isempty(rt) && continue
            for (ii, c) in enumerate(rt)
                s = inst.dist[ref, c] +
                    0.5 * (abs(inst.tw[c][1] - inst.tw[ref][1]) +
                           abs(inst.tw[c][2] - inst.tw[ref][2])) +
                    10.0 * abs(inst.demand[c] - inst.demand[ref])
                if s < best_s
                    best_s = s
                    best_c = c
                    best_r = rr
                    best_i = ii
                end
            end
        end

        best_c == 0 && break
        push!(removed, best_c)
        deleteat!(sol.routes[best_r], best_i)
    end

    return removed
end

function _destroy_worst!(inst::Instance, sol::Solution, q::Integer, rng::AbstractRNG,
                         p::CostParams)
    removed = Int32[]
    sizehint!(removed, q)

    for _ in 1:q
        worst_c = Int32(0)
        worst_r = 0
        worst_i = 0
        worst_gain = -Inf

        for (r, route) in enumerate(sol.routes)
            isempty(route) && continue
            before = route_cost(inst, route, r, p)
            for (i, c) in enumerate(route)
                deleteat!(route, i)
                gain = before - route_cost(inst, route, r, p)
                insert!(route, i, c)
                if gain > worst_gain
                    worst_gain = gain
                    worst_c = c
                    worst_r = r
                    worst_i = i
                end
            end
        end

        worst_c == 0 && break
        push!(removed, worst_c)
        deleteat!(sol.routes[worst_r], worst_i)
    end

    return removed
end

function _destroy_route!(sol::Solution, rng::AbstractRNG)
    active = findall(!isempty, sol.routes)
    isempty(active) && return Int32[]
    r = active[rand(rng, 1:length(active))]
    removed = copy(sol.routes[r])
    empty!(sol.routes[r])
    return removed
end

# ---------------------------------------------------------------------------
# Reparación
# ---------------------------------------------------------------------------

"""
    _best_insertion(inst, routes, c, p) -> (delta, route, pos)

Mejor inserción factible (capacidad + ventanas) de `c`. Devuelve
`(Inf, 0, 0)` si no existe.
"""
function _best_insertion(inst::Instance, routes::Vector{Vector{Int32}}, c::Int32,
                         p::CostParams)
    best_d = Inf
    best_r = 0
    best_pos = 0

    for (r, route) in enumerate(routes)
        q = inst.cap[min(r, length(inst.cap))]
        route_load(inst, route) + inst.demand[c] <= q + 1e-9 || continue

        before = route_cost(inst, route, r, p)
        for pos in 1:(length(route) + 1)
            insert!(route, pos, c)
            if route_is_feasible(inst, route, r)
                d = route_cost(inst, route, r, p) - before
                if d < best_d
                    best_d = d
                    best_r = r
                    best_pos = pos
                end
            end
            deleteat!(route, pos)
        end
    end

    return (best_d, best_r, best_pos)
end

function _repair!(inst::Instance, sol::Solution, removed::Vector{Int32},
                  rng::AbstractRNG, p::CostParams)
    shuffle!(rng, removed)

    for c in removed
        _, r, pos = _best_insertion(inst, sol.routes, c, p)
        if r != 0
            insert!(sol.routes[r], pos, c)
            continue
        end

        # Sin inserción factible: abrir una ruta vacía (siempre factible para un
        # cliente individual en Solomon). Si no quedan, forzar la mejor posición
        # con capacidad dura; la solución queda infactible y el incumbente no se
        # actualiza.
        empty_r = findfirst(isempty, sol.routes)
        q = inst.cap[min(empty_r === nothing ? 1 : empty_r, length(inst.cap))]
        if empty_r !== nothing && inst.demand[c] <= q + 1e-9
            push!(sol.routes[empty_r], c)
        else
            _force_insert!(inst, sol, c, p)
        end
    end

    return sol
end

function _force_insert!(inst::Instance, sol::Solution, c::Int32, p::CostParams)
    routes = sol.routes
    best_d = Inf
    best_r = 0
    best_pos = 1

    for (r, route) in enumerate(routes)
        q = inst.cap[min(r, length(inst.cap))]
        route_load(inst, route) + inst.demand[c] <= q + 1e-9 || continue

        before = route_cost(inst, route, r, p)
        for pos in 1:(length(route) + 1)
            insert!(route, pos, c)
            d = route_cost(inst, route, r, p) - before
            deleteat!(route, pos)
            if d < best_d
                best_d = d
                best_r = r
                best_pos = pos
            end
        end
    end

    if best_r == 0
        # Flota insuficiente: el cliente queda sin asignar y el candidato se
        # descarta en `lns` (nunca se acepta una solución no particionada).
        push!(sol.unassigned, c)
    else
        insert!(routes[best_r], best_pos, c)
    end
    return nothing
end
