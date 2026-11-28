# Simulated Annealing con calibración automática de temperatura.
#
# El espacio de búsqueda mantiene la capacidad como restricción dura
# (`hard_cap = true`) y las ventanas como penalización lineal. Así el solver
# puede atravesar regiones con retraso para reorganizar rutas, pero nunca
# sobrecarga un vehículo. La mejor solución *factible* se rastrea por separado.

"""
    simulated_annealing(inst, init; kwargs...) -> SearchResult

Palabras clave:
- `iters`: iteraciones máximas.
- `t0`: temperatura inicial; si es `nothing` se calibra con `calibrate_t0`.
- `t_end`: temperatura final; por defecto `t0 · 1e-6`.
- `reheat_after`: iteraciones sin mejora antes de recalentar (0 = desactivado).
- `max_seconds`: presupuesto de reloj monotónico.
"""
function simulated_annealing(inst::Instance, init::Solution;
    rng::AbstractRNG = default_rng(),
    iters::Integer = 200_000,
    p::CostParams = DEFAULT_COST,
    t0::Union{Nothing,Float64} = nothing,
    t_end::Union{Nothing,Float64} = nothing,
    p0::Float64 = 0.5,
    reheat_after::Integer = 0,
    max_seconds::Union{Nothing,Float64} = nothing,
)
    cur = deepcopy(init)
    cur_cost = cost(inst, cur, p)
    init_cost = cur_cost

    best = deepcopy(cur)
    best_cost = cur_cost
    feasible_start = is_feasible(inst, cur)
    best_feas = feasible_start ? deepcopy(cur) : nothing
    best_feas_cost = feasible_start ? cur_cost : Inf

    ws = MoveWorkspace()
    T0 = t0 === nothing ? calibrate_t0(inst, cur, rng, p; p0 = p0) : t0
    Tend = t_end === nothing ? max(T0 * 1e-6, 1e-9) : t_end
    alpha = Tend < T0 ? (Tend / T0)^(1 / max(iters, 1)) : 1.0

    T = T0
    accepted = 0
    last_improve = 0
    done = 0
    t_start = time_ns()

    for it in 1:iters
        if max_seconds !== nothing && (it & 255) == 0
            (time_ns() - t_start) / 1e9 >= max_seconds && break
        end

        m = random_move(rng, cur)
        m === nothing && break

        d = delta(inst, cur, m, ws, p; hard_cap = true)
        if isfinite(d) && (d <= 0.0 || rand(rng) < exp(-d / T))
            apply!(cur, m, ws)
            cur_cost += d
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

        T *= alpha
        T < Tend && (T = Tend)

        if reheat_after > 0 && it - last_improve >= reheat_after
            T = max(T, 0.5 * T0)
            last_improve = it
        end

        # Resincronización periódica: evita la deriva del coste acumulado.
        if (it & 8191) == 0
            cur_cost = cost(inst, cur, p)
        end

        done = it
    end

    if best_feas !== nothing
        return SearchResult(best_feas, best_feas_cost, init_cost, done, accepted, T0)
    end
    return SearchResult(best, best_cost, init_cost, done, accepted, T0)
end
