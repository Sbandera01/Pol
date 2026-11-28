# Fachada de resolución: portfolio de construcciones + LNS + pulido.
#
# Es el punto de entrada de producto para P1. No introduce un modelo nuevo: orquesta
# piezas ya validadas (greedy, LNS, descent) y reparte un presupuesto de reloj
# monotónico entre reinicios. La reproducibilidad es total: misma instancia,
# mismos parámetros y misma semilla ⇒ misma solución.

const SOLVE_ORDERS = (:edd, :demand, :random)

"""
    solve(inst; kwargs...) -> SearchResult

Resuelve una instancia CVRPTW con un portfolio determinista.

Palabras clave:
- `restarts`: número de cadenas independientes (mínimo 1).
- `iters`: iteraciones de LNS por cadena.
- `qmin`, `qmax`: tamaño de la vecindad destruida.
- `t0`, `t_end`: temperaturas de aceptación del LNS.
- `polish`: aplica `descent!` al final de cada cadena.
- `max_seconds`: presupuesto total de reloj monotónico. Se reparte entre las
  cadenas restantes; al agotarse, se devuelve el mejor incumbente.

Para minimizar flota, pasar `p = CostParams(lambda_route = 1000.0)` (o el coste
fijo de vehículo que corresponda a la escala de la instancia).
"""
function solve(inst::Instance;
    rng::AbstractRNG = default_rng(),
    p::CostParams = DEFAULT_COST,
    restarts::Integer = 4,
    iters::Integer = 10_000,
    qmin::Integer = 5,
    qmax::Integer = 50,
    t0::Float64 = 100.0,
    t_end::Float64 = 0.5,
    polish::Bool = true,
    max_seconds::Union{Nothing,Float64} = nothing,
)
    restarts >= 1 || throw(ArgumentError("restarts debe ser >= 1"))
    iters >= 0 || throw(ArgumentError("iters debe ser >= 0"))

    t_start = time_ns()
    best = nothing
    best_cost = Inf
    total_iters = 0
    total_accepted = 0
    initial_cost = NaN

    for r in 1:restarts
        budget = nothing
        if max_seconds !== nothing
            elapsed = (time_ns() - t_start) / 1e9
            r > 1 && elapsed >= max_seconds && break
            budget = max(0.0, (max_seconds - elapsed) / (restarts - r + 1))
        end

        order = SOLVE_ORDERS[mod1(r, length(SOLVE_ORDERS))]
        init = construct_greedy(inst; rng = rng, p = p, order = order)
        r == 1 && (initial_cost = cost(inst, init, p))

        res = lns(inst, init; rng = rng, iters = iters, p = p,
                  qmin = qmin, qmax = qmax, t0 = t0, t_end = t_end,
                  max_seconds = budget)

        sol = res.best
        if polish
            descent!(inst, sol, p)
        end

        total_iters += res.iterations
        total_accepted += res.accepted

        c = cost(inst, sol, p)
        if c < best_cost - 1e-9
            best = deepcopy(sol)
            best_cost = c
        end
    end

    if best === nothing
        # Presupuesto nulo o `iters = 0`: se devuelve al menos la construcción.
        order = SOLVE_ORDERS[1]
        best = construct_greedy(inst; rng = rng, p = p, order = order)
        best_cost = cost(inst, best, p)
        initial_cost = best_cost
        polish && descent!(inst, best, p)
        best_cost = cost(inst, best, p)
    end

    return SearchResult(best, best_cost, initial_cost, total_iters, total_accepted, t0)
end
