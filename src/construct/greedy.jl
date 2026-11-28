# Construcción de la solución inicial.
#
# Inserción secuencial por coste mínimo (regret-1) con capacidad dura y ventanas
# blandas. El orden por due date (EDD) es barato y funciona bien en Solomon;
# el orden aleatorio queda disponible para reinicios.

"""
    construct_greedy(inst; rng, p, order=:edd) -> Solution

Inserta cada cliente en la posición de mínimo coste marginal. La capacidad se
respeta siempre que exista alguna ruta con hueco; si no, se elige el mejor
inserto posible y la penalización `lambda_q` se encarga de corregirlo.
"""
function construct_greedy(inst::Instance;
    rng::AbstractRNG = default_rng(),
    p::CostParams = DEFAULT_COST,
    order::Symbol = :edd,
)
    k = Int(inst.vehicles)
    routes = [Int32[] for _ in 1:k]
    for r in routes
        sizehint!(r, inst.n)
    end

    cust = collect(Int32, 2:(inst.n + 1))
    if order === :edd
        sort!(cust; by = c -> inst.tw[c][2])
    elseif order === :demand
        sort!(cust; by = c -> -inst.demand[c])
    elseif order === :random
        shuffle!(rng, cust)
    else
        throw(ArgumentError("orden desconocido: $order"))
    end

    for c in cust
        best_feas_d = Inf
        best_feas_r = 0
        best_feas_pos = 0
        best_any_d = Inf
        best_any_r = 0
        best_any_pos = 0

        for r in 1:k
            route = routes[r]
            before = route_cost(inst, route, r, p)

            for pos in 1:(length(route) + 1)
                insert!(route, pos, c)
                d = route_cost(inst, route, r, p) - before
                ok = route_is_feasible(inst, route, r)
                deleteat!(route, pos)

                if d < best_any_d
                    best_any_d = d
                    best_any_r = r
                    best_any_pos = pos
                end
                if ok && d < best_feas_d
                    best_feas_d = d
                    best_feas_r = r
                    best_feas_pos = pos
                end
            end
        end

        if best_feas_r != 0
            insert!(routes[best_feas_r], best_feas_pos, c)
        else
            # Ningún inserto respeta capacidad + ventanas: ruta nueva.
            r = findfirst(isempty, routes)
            if r !== nothing
                insert!(routes[r], 1, c)
            else
                insert!(routes[best_any_r], best_any_pos, c)
            end
        end
    end

    return Solution(routes, Int32[])
end

"""
    construct_singletons(inst) -> Solution

Una ruta por cliente. Sirve como inicial trivial y para tests.
"""
function construct_singletons(inst::Instance)
    routes = [Int32[c] for c in 2:(inst.n + 1)]
    return Solution(routes, Int32[])
end
