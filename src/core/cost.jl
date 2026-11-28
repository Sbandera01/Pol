# Función de coste F(S) y evaluación de rutas.
#
# F(S) = Σ_rutas (distancia + servicio + violación de ventana + coste fijo)
#      + λ_u · clientes no asignados
#
# Términos:
#   - distancia: metros (o unidades de la instancia).
#   - servicio:  penalización convexa y nula dentro de ventana,
#                λ_tw · w_i · (lateness_i / holgura_i)^kp.
#   - violación: penalización lineal λ_late · Σ lateness. Es el mecanismo que
#                permite al solver atravesar regiones infactibles; con λ_late
#                grande, la mejor solución termina siendo factible.
#   - λ_q: exceso de capacidad (se mantiene además como control duro en los
#          movimientos, ver `hard_cap`).
#
# Nota de modelado: la normalización por holgura (horizon - due) hace que el
# término convexo no castigue entregas puntuales, solo el retraso relativo.

Base.@kwdef struct CostParams
    kp::Float64 = 2.0
    lambda_tw::Float64 = 1.0
    lambda_late::Float64 = 100.0
    lambda_q::Float64 = 1.0e6
    lambda_u::Float64 = 1.0e6
    lambda_route::Float64 = 0.0
end

const DEFAULT_COST = CostParams()

"""
    evaluate_route(inst, route, p = DEFAULT_COST) -> NamedTuple

Recorre una ruta desde el depósito y devuelve
`(dist, finish, penalty, load, lateness, total_late)`.
`lateness` es el máximo retraso; `total_late` la suma de retrasos.
"""
function evaluate_route(
    inst::Instance,
    route::AbstractVector{<:Integer},
    p::CostParams = DEFAULT_COST,
)
    t = 0.0
    dist = 0.0
    pen = 0.0
    load = 0.0
    late = 0.0
    total_late = 0.0
    prev = inst.depot

    for c in route
        dist += inst.dist[prev, c]
        t += inst.time[prev, c]

        ready, due = inst.tw[c]
        if t < ready
            t = ready
        elseif t > due
            v = t - due
            v > late && (late = v)
            total_late += v
            slack = inst.horizon[c] - due
            pen += p.lambda_tw * inst.weight[c] * (v / slack)^p.kp
        end

        t += inst.service[c]
        load += inst.demand[c]
        prev = c
    end

    dist += inst.dist[prev, inst.depot]
    t += inst.time[prev, inst.depot]

    return (dist = dist, finish = t, penalty = pen, load = load,
            lateness = late, total_late = total_late)
end

"""
    _route_eval(inst, route, k, p) -> (cost, cap_ok, tw_ok)

Coste de ruta y factibilidad dura (capacidad y ventanas) en una sola pasada.
`tw_ok` es estructural: no depende de las penalizaciones.
"""
@inline function _route_eval(inst::Instance, route::AbstractVector{<:Integer},
                             k::Integer, p::CostParams = DEFAULT_COST)
    isempty(route) && return (0.0, true, true)

    m = evaluate_route(inst, route, p)
    q = inst.cap[min(k, length(inst.cap))]
    c = m.dist + m.penalty + p.lambda_route + p.lambda_late * m.total_late
    cap_ok = m.load <= q + 1e-9
    cap_ok || (c += p.lambda_q * (m.load - q))

    return (c, cap_ok, m.lateness <= 1e-9)
end

"""
    route_cost(inst, route, k, p = DEFAULT_COST) -> Float64

Coste de una ruta concreta (índice de vehículo `k`, para capacidades
heterogéneas). Una ruta vacía cuesta 0: no consume vehículo.
"""
function route_cost(inst::Instance, route::AbstractVector{<:Integer}, k::Integer,
                    p::CostParams = DEFAULT_COST)
    return _route_eval(inst, route, k, p)[1]
end

"""
    route_is_feasible(inst, route, k) -> Bool

Factibilidad dura de una ruta: capacidad y ventanas.
"""
function route_is_feasible(inst::Instance, route::AbstractVector{<:Integer}, k::Integer)
    _, cap_ok, tw_ok = _route_eval(inst, route, k, DEFAULT_COST)
    return cap_ok && tw_ok
end

"""
    cost(inst, sol, p = DEFAULT_COST) -> Float64

Valor de la función objetivo `F(S)`.
"""
function cost(inst::Instance, sol::Solution, p::CostParams = DEFAULT_COST)
    total = 0.0
    for (k, route) in enumerate(sol.routes)
        total += route_cost(inst, route, k, p)
    end
    total += p.lambda_u * length(sol.unassigned)
    return total
end

"""
    total_distance(inst, sol) -> Float64

Distancia total recorrida, sin penalizaciones. Útil para reportar benchmarks.
"""
function total_distance(inst::Instance, sol::Solution)
    total = 0.0
    for route in sol.routes
        total += evaluate_route(inst, route).dist
    end
    return total
end

n_routes_used(sol::Solution) = count(!isempty, sol.routes)

route_load(inst::Instance, route::AbstractVector{<:Integer}) =
    sum(inst.demand[c] for c in route; init = 0.0)

route_finish(inst::Instance, route::AbstractVector{<:Integer}) =
    evaluate_route(inst, route).finish
