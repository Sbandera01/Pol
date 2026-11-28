# Búsqueda local determinista (best-improvement) sobre el vecindario completo.
#
# Se usa como pulido final del incumbente de LNS/SA. Solo acepta movimientos
# estrictamente factibles (capacidad + ventanas) y estrictamente mejores, así que
# nunca degrada una solución factible. Es O(n² · L) por pasada, barato para
# n ≤ 200 y suficiente para cerrar los últimos puntos porcentuales.

"""
    descent!(inst, sol, p = DEFAULT_COST; ws, max_passes = 100) -> Solution

Aplica el mejor movimiento de `Relocate`, `Swap`, `2-opt` y `2-opt*` hasta que
no haya mejora. Modifica `sol` in situ.
"""
function descent!(inst::Instance, sol::Solution, p::CostParams = DEFAULT_COST;
                  ws::MoveWorkspace = MoveWorkspace(), max_passes::Integer = 100)
    k = length(sol.routes)

    for _ in 1:max_passes
        best_d = -1e-9
        kind = 0
        a1 = a2 = a3 = a4 = a5 = Int32(0)

        # Relocate
        for r1 in 1:k
            n1 = length(sol.routes[r1])
            n1 == 0 && continue
            for i in 1:n1
                for r2 in 1:k
                    n2 = length(sol.routes[r2])
                    jmax = r2 == r1 ? n1 : n2 + 1
                    for j in 1:jmax
                        r2 == r1 && j == i && continue
                        d = delta(inst, sol, Relocate(Int32(r1), Int32(i), Int32(r2), Int32(j)),
                                  ws, p; strict = true)
                        if d < best_d
                            best_d = d
                            kind = 1
                            a1, a2, a3, a4 = Int32(r1), Int32(i), Int32(r2), Int32(j)
                        end
                    end
                end
            end
        end

        # Or-opt: segmentos de 2-3 clientes
        for r1 in 1:k
            n1 = length(sol.routes[r1])
            n1 < 2 && continue
            for len in 2:min(3, n1)
                for i in 1:(n1 - len + 1)
                    for r2 in 1:k
                        n2 = length(sol.routes[r2])
                        jmax = r2 == r1 ? (n1 - len + 1) : (n2 + 1)
                        for j in 1:jmax
                            r2 == r1 && j == i && continue
                            d = delta(inst, sol,
                                      OrOpt(Int32(r1), Int32(i), Int32(len),
                                            Int32(r2), Int32(j)),
                                      ws, p; strict = true)
                            if d < best_d
                                best_d = d
                                kind = 5
                                a1, a2, a3, a4, a5 =
                                    Int32(r1), Int32(i), Int32(len), Int32(r2), Int32(j)
                            end
                        end
                    end
                end
            end
        end

        # Swap
        for r1 in 1:k
            n1 = length(sol.routes[r1])
            n1 == 0 && continue
            for r2 in r1:k
                n2 = length(sol.routes[r2])
                n2 == 0 && continue
                for i in 1:n1
                    jstart = r2 == r1 ? i + 1 : 1
                    for j in jstart:n2
                        d = delta(inst, sol, SwapMove(Int32(r1), Int32(i), Int32(r2), Int32(j)),
                                  ws, p; strict = true)
                        if d < best_d
                            best_d = d
                            kind = 2
                            a1, a2, a3, a4 = Int32(r1), Int32(i), Int32(r2), Int32(j)
                        end
                    end
                end
            end
        end

        # 2-opt intra-ruta
        for r in 1:k
            n = length(sol.routes[r])
            n < 3 && continue
            for i in 1:(n - 1)
                for j in (i + 1):n
                    d = delta(inst, sol, TwoOpt(Int32(r), Int32(i), Int32(j)),
                              ws, p; strict = true)
                    if d < best_d
                        best_d = d
                        kind = 3
                        a1, a2, a3, a4 = Int32(r), Int32(i), Int32(0), Int32(0)
                    end
                end
            end
        end

        # 2-opt* inter-ruta
        for r1 in 1:(k - 1)
            n1 = length(sol.routes[r1])
            n1 == 0 && continue
            for r2 in (r1 + 1):k
                n2 = length(sol.routes[r2])
                n2 == 0 && continue
                for i in 1:n1, j in 1:n2
                    (i == n1 && j == n2) && continue
                    d = delta(inst, sol, TwoOptStar(Int32(r1), Int32(i), Int32(r2), Int32(j)),
                              ws, p; strict = true)
                    if d < best_d
                        best_d = d
                        kind = 4
                        a1, a2, a3, a4 = Int32(r1), Int32(i), Int32(r2), Int32(j)
                    end
                end
            end
        end

        kind == 0 && break

        if kind == 1
            apply!(sol, Relocate(a1, a2, a3, a4), ws)
        elseif kind == 2
            apply!(sol, SwapMove(a1, a2, a3, a4), ws)
        elseif kind == 3
            apply!(sol, TwoOpt(a1, a2, a3), ws)
        elseif kind == 4
            apply!(sol, TwoOptStar(a1, a2, a3, a4), ws)
        else
            apply!(sol, OrOpt(a1, a2, a3, a4, a5), ws)
        end
    end

    return sol
end

"""
    descent(inst, init, p = DEFAULT_COST; kwargs...) -> SearchResult

Copia `init` y aplica `descent!`.
"""
function descent(inst::Instance, init::Solution, p::CostParams = DEFAULT_COST;
                 max_passes::Integer = 100)
    sol = deepcopy(init)
    before = cost(inst, sol, p)
    descent!(inst, sol, p; max_passes = max_passes)
    after = cost(inst, sol, p)
    return SearchResult(sol, after, before, 0, 0, 0.0)
end
