# Tabu Search con memoria por cliente y criterio de aspiración.
#
# Vecindario muestreado con best-improvement: se evalúan `samples` movimientos
# aleatorios por iteración y se aplica el mejor permitido. La memoria tabú
# prohíbe tocar durante `tenure` iteraciones los clientes implicados en el
# último movimiento; se permite si el movimiento mejora el mejor global.

"""
    tabu_search(inst, init; kwargs...) -> SearchResult
"""
function tabu_search(inst::Instance, init::Solution;
    rng::AbstractRNG = default_rng(),
    iters::Integer = 20_000,
    p::CostParams = DEFAULT_COST,
    tenure::Integer = 15,
    samples::Integer = 150,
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
    tabu = zeros(Int, inst.n + 1)
    t_start = time_ns()
    done = 0

    for it in 1:iters
        if max_seconds !== nothing && (it & 255) == 0
            (time_ns() - t_start) / 1e9 >= max_seconds && break
        end

        best_m = nothing
        best_d = Inf
        best_tabu_m = nothing
        best_tabu_d = Inf

        for _ in 1:samples
            m = random_move(rng, cur)
            m === nothing && continue
            d = delta(inst, cur, m, ws, p; hard_cap = true)
            isfinite(d) || continue

            is_tabu = false
            for a in move_attributes(m, cur)
                if a > 0 && tabu[a] > it
                    is_tabu = true
                    break
                end
            end

            if is_tabu
                if d < best_tabu_d
                    best_tabu_d = d
                    best_tabu_m = m
                end
            elseif d < best_d
                best_d = d
                best_m = m
            end
        end

        # Sin movimientos permitidos: se toma el mejor tabú (diversificación).
        if best_m === nothing
            best_m = best_tabu_m
            best_d = best_tabu_d
        end
        best_m === nothing && break

        attrs = move_attributes(best_m, cur)
        apply!(cur, best_m, ws)
        cur_cost += best_d

        for a in attrs
            a > 0 && (tabu[a] = it + tenure)
        end

        if cur_cost < best_cost - 1e-9
            best = deepcopy(cur)
            best_cost = cur_cost
        end

        if cur_cost < best_feas_cost - 1e-9 && is_feasible(inst, cur)
            best_feas = deepcopy(cur)
            best_feas_cost = cur_cost
        end

        if (it & 8191) == 0
            cur_cost = cost(inst, cur, p)
        end

        done = it
    end

    if best_feas !== nothing
        return SearchResult(best_feas, best_feas_cost, init_cost, done, 0, 0.0)
    end
    return SearchResult(best, best_cost, init_cost, done, 0, 0.0)
end
