# Función de coste F(S) y evaluación de rutas.
#
# F(S) = Σ_rutas (distancia + penalización de retraso)
#      + λ_q · exceso de capacidad
#      + λ_u · clientes no asignados
#
# La penalización de retraso es convexa y nula dentro de la ventana:
#
#   C_i(t) = λ_tw · w_i · (max(0, t - due_i) / (horizon_i - due_i))^kp
#
# Nota: se normaliza por la holgura (horizon - due) en lugar de por el tiempo
# absoluto para que el término no castigue entregas puntuales.

Base.@kwdef struct CostParams
    kp::Float64 = 2.0
    lambda_tw::Float64 = 1.0
    lambda_q::Float64 = 1.0e6
    lambda_u::Float64 = 1.0e6
end

const DEFAULT_COST = CostParams()

"""
    evaluate_route(inst, route, p = DEFAULT_COST) -> NamedTuple

Recorre una ruta desde el depósito y devuelve `(dist, finish, penalty, load)`.
`finish` es el instante de regreso al depósito.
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
    prev = inst.depot

    for c in route
        dist += inst.dist[prev, c]
        t += inst.time[prev, c]

        ready, due = inst.tw[c]
        if t < ready
            t = ready
        elseif t > due
            slack = inst.horizon[c] - due
            pen += p.lambda_tw * inst.weight[c] * ((t - due) / slack)^p.kp
        end

        t += inst.service[c]
        load += inst.demand[c]
        prev = c
    end

    dist += inst.dist[prev, inst.depot]
    t += inst.time[prev, inst.depot]

    return (dist = dist, finish = t, penalty = pen, load = load)
end

"""
    cost(inst, sol, p = DEFAULT_COST) -> Float64

Valor de la función objetivo `F(S)`.
"""
function cost(inst::Instance, sol::Solution, p::CostParams = DEFAULT_COST)
    total = 0.0

    for (k, route) in enumerate(sol.routes)
        m = evaluate_route(inst, route, p)
        total += m.dist + m.penalty

        q = inst.cap[min(k, length(inst.cap))]
        if m.load > q
            total += p.lambda_q * (m.load - q)
        end
    end

    total += p.lambda_u * length(sol.unassigned)
    return total
end

route_load(inst::Instance, route::AbstractVector{<:Integer}) =
    sum(inst.demand[c] for c in route; init = 0.0)

route_finish(inst::Instance, route::AbstractVector{<:Integer}) =
    evaluate_route(inst, route).finish
