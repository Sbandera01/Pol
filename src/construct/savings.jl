# Construcción por ahorros (Clarke-Wright) adaptada a ventanas.
#
# Es la construcción estándar para CVRP y da un punto de partida mucho mejor que
# la inserción por coste en instancias agrupadas. Cada par de clientes tiene un
# ahorro s(i,j) = d(0,i) + d(0,j) - d(i,j); se fusionan rutas de mayor a menor
# ahorro siempre que la ruta resultante sea factible (capacidad + ventanas).

"""
    construct_savings(inst; p = DEFAULT_COST) -> Solution

Clarke-Wright con comprobación de factibilidad. Las rutas resultantes son
siempre factibles; las que no se pueden fusionar quedan como rutas separadas.
"""
function construct_savings(inst::Instance; p::CostParams = DEFAULT_COST)
    n = Int(inst.n)
    cust = collect(Int32, 2:(n + 1))

    routes = Vector{Vector{Int32}}()
    owner = zeros(Int32, n + 1)
    for c in cust
        push!(routes, Int32[c])
        owner[c] = Int32(length(routes))
    end

    pairs = Tuple{Float64,Int32,Int32}[]
    for a in 1:n, b in (a + 1):n
        i = cust[a]
        j = cust[b]
        s = inst.dist[1, i] + inst.dist[1, j] - inst.dist[i, j]
        s > 0.0 && push!(pairs, (s, i, j))
    end
    sort!(pairs; by = first, rev = true)

    for (_, i, j) in pairs
        ri = owner[i]
        rj = owner[j]
        (ri == 0 || rj == 0 || ri == rj) && continue

        a = routes[ri]
        b = routes[rj]
        ia = findfirst(==(i), a)
        ib = findfirst(==(j), b)
        ia === nothing && continue
        ib === nothing && continue

        (ia == 1 || ia == length(a)) || continue
        (ib == 1 || ib == length(b)) || continue

        a2 = ia == length(a) ? a : reverse(a)
        b2 = ib == 1 ? b : reverse(b)
        merged = vcat(a2, b2)

        route_is_feasible(inst, merged, ri) || continue

        routes[ri] = merged
        routes[rj] = Int32[]
        for c in merged
            owner[c] = ri
        end
    end

    return Solution(routes, Int32[])
end
