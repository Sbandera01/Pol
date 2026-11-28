# Movimientos de vecindario, delta y apply/undo.
#
# Decisión de diseño (simplificación deliberada):
#   `delta` recalcula solo las rutas afectadas, no la solución completa. Para
#   instancias Solomon (rutas de ~10 paradas) esto es O(10) por movimiento, más
#   barato que el bookkeeping de momentos prefijados y, sobre todo, imposible de
#   romper por un `undo` mal escrito.
#
#   El delta O(1) puro (momentos + slack) se añadirá cuando el perfil lo pida,
#   validado contra esta implementación, que actúa de oráculo.
#
# Convención: los índices de posición son 1-based y se refieren al vector
# *antes* de aplicar el movimiento, salvo en `Relocate` intra-ruta, donde `j`
# se interpreta tras eliminar el elemento (igual que `deleteat!` + `insert!`).
#
# `hard_cap=true` devuelve `Inf` si el movimiento rompe la capacidad. Es el
# modo que usan SA y TS: la capacidad es dura, las ventanas se penalizan.

abstract type Move end

"""Mueve `routes[from][i]` a la posición `j` de `routes[to]`."""
struct Relocate <: Move
    from::Int32
    i::Int32
    to::Int32
    j::Int32
end

"""
    OrOpt(r1, i, len, r2, j)

Mueve el segmento `routes[r1][i:i+len-1]` (len = 2 o 3) a la posición `j` de
`routes[r2]`. En movimientos intra-ruta, `j` es la posición **tras** eliminar el
segmento, igual que en `Relocate`.
"""
struct OrOpt <: Move
    r1::Int32
    i::Int32
    len::Int32
    r2::Int32
    j::Int32
end

"""Intercambia `routes[r1][i]` con `routes[r2][j]`."""
struct SwapMove <: Move
    r1::Int32
    i::Int32
    r2::Int32
    j::Int32
end

"""Invierte el segmento `i:j` de la ruta `r` (2-opt intra-ruta)."""
struct TwoOpt <: Move
    r::Int32
    i::Int32
    j::Int32
end

"""Intercambia las colas de dos rutas a partir de `i` y `j` (2-opt*)."""
struct TwoOptStar <: Move
    r1::Int32
    i::Int32
    r2::Int32
    j::Int32
end

"""
    MoveWorkspace()

Buffers reutilizables para que `delta`/`apply!` no asignen memoria en el bucle
caliente. Un workspace por tarea de solver.
"""
struct MoveWorkspace
    a::Vector{Int32}
    b::Vector{Int32}
    ta::Vector{Int32}
    tb::Vector{Int32}
end

function MoveWorkspace()
    ws = MoveWorkspace(Int32[], Int32[], Int32[], Int32[])
    sizehint!(ws.a, 64)
    sizehint!(ws.b, 64)
    sizehint!(ws.ta, 64)
    sizehint!(ws.tb, 64)
    return ws
end

@inline function _copy!(dest::Vector{Int32}, src::AbstractVector{Int32})
    empty!(dest)
    append!(dest, src)
    return dest
end

# ---------------------------------------------------------------------------
# Delta
# ---------------------------------------------------------------------------

function delta(inst::Instance, sol::Solution, m::Relocate, ws::MoveWorkspace,
               p::CostParams = DEFAULT_COST; hard_cap::Bool = false,
               strict::Bool = false)
    a = sol.routes[m.from]
    b = sol.routes[m.to]
    before = route_cost(inst, a, m.from, p)
    m.from == m.to || (before += route_cost(inst, b, m.to, p))

    c = a[m.i]
    if m.from == m.to
        _copy!(ws.a, a)
        deleteat!(ws.a, m.i)
        insert!(ws.a, m.j, c)
        ca, capa, twa = _route_eval(inst, ws.a, m.from, p)
        hard_cap && !capa && return Inf
        strict && !(capa && twa) && return Inf
        after = ca
    else
        _copy!(ws.a, a)
        deleteat!(ws.a, m.i)
        _copy!(ws.b, b)
        insert!(ws.b, m.j, c)
        ca, capa, twa = _route_eval(inst, ws.a, m.from, p)
        cb, capb, twb = _route_eval(inst, ws.b, m.to, p)
        hard_cap && !(capa && capb) && return Inf
        strict && !(capa && twa && capb && twb) && return Inf
        after = ca + cb
    end

    return after - before
end

function delta(inst::Instance, sol::Solution, m::OrOpt, ws::MoveWorkspace,
               p::CostParams = DEFAULT_COST; hard_cap::Bool = false,
               strict::Bool = false)
    a = sol.routes[m.r1]
    b = sol.routes[m.r2]
    before = route_cost(inst, a, m.r1, p)
    m.r1 == m.r2 || (before += route_cost(inst, b, m.r2, p))

    seg = view(a, m.i:(m.i + m.len - 1))
    span = m.i:(m.i + m.len - 1)

    if m.r1 == m.r2
        _copy!(ws.a, a)
        deleteat!(ws.a, span)
        splice!(ws.a, m.j:(m.j - 1), seg)
        ca, capa, twa = _route_eval(inst, ws.a, m.r1, p)
        hard_cap && !capa && return Inf
        strict && !(capa && twa) && return Inf
        after = ca
    else
        _copy!(ws.a, a)
        deleteat!(ws.a, span)
        _copy!(ws.b, b)
        splice!(ws.b, m.j:(m.j - 1), seg)
        ca, capa, twa = _route_eval(inst, ws.a, m.r1, p)
        cb, capb, twb = _route_eval(inst, ws.b, m.r2, p)
        hard_cap && !(capa && capb) && return Inf
        strict && !(capa && twa && capb && twb) && return Inf
        after = ca + cb
    end

    return after - before
end

function delta(inst::Instance, sol::Solution, m::SwapMove, ws::MoveWorkspace,
               p::CostParams = DEFAULT_COST; hard_cap::Bool = false,
               strict::Bool = false)
    a = sol.routes[m.r1]
    b = sol.routes[m.r2]

    if m.r1 == m.r2
        before = route_cost(inst, a, m.r1, p)
        _copy!(ws.a, a)
        ws.a[m.i], ws.a[m.j] = ws.a[m.j], ws.a[m.i]
        ca, capa, twa = _route_eval(inst, ws.a, m.r1, p)
        hard_cap && !capa && return Inf
        strict && !(capa && twa) && return Inf
        after = ca
    else
        before = route_cost(inst, a, m.r1, p) + route_cost(inst, b, m.r2, p)
        _copy!(ws.a, a)
        _copy!(ws.b, b)
        ws.a[m.i], ws.b[m.j] = ws.b[m.j], ws.a[m.i]
        ca, capa, twa = _route_eval(inst, ws.a, m.r1, p)
        cb, capb, twb = _route_eval(inst, ws.b, m.r2, p)
        hard_cap && !(capa && capb) && return Inf
        strict && !(capa && twa && capb && twb) && return Inf
        after = ca + cb
    end

    return after - before
end

function delta(inst::Instance, sol::Solution, m::TwoOpt, ws::MoveWorkspace,
               p::CostParams = DEFAULT_COST; hard_cap::Bool = false,
               strict::Bool = false)
    a = sol.routes[m.r]
    before = route_cost(inst, a, m.r, p)
    _copy!(ws.a, a)
    reverse!(ws.a, m.i, m.j)
    ca, capa, twa = _route_eval(inst, ws.a, m.r, p)
    hard_cap && !capa && return Inf
    strict && !(capa && twa) && return Inf
    return ca - before
end

function delta(inst::Instance, sol::Solution, m::TwoOptStar, ws::MoveWorkspace,
               p::CostParams = DEFAULT_COST; hard_cap::Bool = false,
               strict::Bool = false)
    m.r1 == m.r2 && return 0.0

    a = sol.routes[m.r1]
    b = sol.routes[m.r2]
    before = route_cost(inst, a, m.r1, p) + route_cost(inst, b, m.r2, p)

    empty!(ws.a)
    append!(ws.a, view(a, 1:m.i))
    append!(ws.a, view(b, (m.j + 1):length(b)))

    empty!(ws.b)
    append!(ws.b, view(b, 1:m.j))
    append!(ws.b, view(a, (m.i + 1):length(a)))

    ca, capa, twa = _route_eval(inst, ws.a, m.r1, p)
    cb, capb, twb = _route_eval(inst, ws.b, m.r2, p)
    hard_cap && !(capa && capb) && return Inf
    strict && !(capa && twa && capb && twb) && return Inf

    return (ca + cb) - before
end

"""Conveniencia: crea un workspace temporal. No usar en el bucle caliente."""
delta(inst::Instance, sol::Solution, m::Move; hard_cap::Bool = false,
      strict::Bool = false) =
    delta(inst, sol, m, MoveWorkspace(), DEFAULT_COST;
          hard_cap = hard_cap, strict = strict)

# ---------------------------------------------------------------------------
# Apply / undo
# ---------------------------------------------------------------------------

function apply!(sol::Solution, m::Relocate, ws::MoveWorkspace = MoveWorkspace())
    c = sol.routes[m.from][m.i]
    deleteat!(sol.routes[m.from], m.i)
    insert!(sol.routes[m.to], m.j, c)
    return sol
end

function undo!(sol::Solution, m::Relocate, ws::MoveWorkspace = MoveWorkspace())
    c = sol.routes[m.to][m.j]
    deleteat!(sol.routes[m.to], m.j)
    insert!(sol.routes[m.from], m.i, c)
    return sol
end

function apply!(sol::Solution, m::OrOpt, ws::MoveWorkspace = MoveWorkspace())
    a = sol.routes[m.r1]
    b = sol.routes[m.r2]
    seg = a[m.i:(m.i + m.len - 1)]
    deleteat!(a, m.i:(m.i + m.len - 1))
    splice!(b, m.j:(m.j - 1), seg)
    return sol
end

function undo!(sol::Solution, m::OrOpt, ws::MoveWorkspace = MoveWorkspace())
    a = sol.routes[m.r1]
    b = sol.routes[m.r2]
    seg = b[m.j:(m.j + m.len - 1)]
    deleteat!(b, m.j:(m.j + m.len - 1))
    splice!(a, m.i:(m.i - 1), seg)
    return sol
end

function apply!(sol::Solution, m::SwapMove, ws::MoveWorkspace = MoveWorkspace())
    a = sol.routes[m.r1]
    b = sol.routes[m.r2]
    a[m.i], b[m.j] = b[m.j], a[m.i]
    return sol
end

undo!(sol::Solution, m::SwapMove, ws::MoveWorkspace = MoveWorkspace()) =
    apply!(sol, m, ws)

function apply!(sol::Solution, m::TwoOpt, ws::MoveWorkspace = MoveWorkspace())
    reverse!(sol.routes[m.r], m.i, m.j)
    return sol
end

undo!(sol::Solution, m::TwoOpt, ws::MoveWorkspace = MoveWorkspace()) =
    apply!(sol, m, ws)

function apply!(sol::Solution, m::TwoOptStar, ws::MoveWorkspace = MoveWorkspace())
    a = sol.routes[m.r1]
    b = sol.routes[m.r2]

    empty!(ws.ta)
    append!(ws.ta, view(a, (m.i + 1):length(a)))
    empty!(ws.tb)
    append!(ws.tb, view(b, (m.j + 1):length(b)))

    resize!(a, m.i)
    append!(a, ws.tb)
    resize!(b, m.j)
    append!(b, ws.ta)

    return sol
end

# 2-opt* es una involución: aplicarlo dos veces restaura la solución.
undo!(sol::Solution, m::TwoOptStar, ws::MoveWorkspace = MoveWorkspace()) =
    apply!(sol, m, ws)

# ---------------------------------------------------------------------------
# Generación aleatoria de movimientos
# ---------------------------------------------------------------------------

@inline function _rand_active(rng::AbstractRNG, routes::Vector{Vector{Int32}})
    k = length(routes)
    for _ in 1:16
        r = rand(rng, 1:k)
        isempty(routes[r]) || return r
    end
    for r in 1:k
        isempty(routes[r]) || return r
    end
    return 0
end

"""
    random_move(rng, sol) -> Union{Move,Nothing}

Muestrea un movimiento válido. Devuelve `nothing` si no hay clientes.
"""
function random_move(rng::AbstractRNG, sol::Solution)
    routes = sol.routes
    k = length(routes)
    k == 0 && return nothing

    for _ in 1:8
        r1 = _rand_active(rng, routes)
        r1 == 0 && return nothing
        n1 = length(routes[r1])
        t = rand(rng)

        if t < 0.30
            r2 = rand(rng, 1:k)
            i = rand(rng, 1:n1)
            jmax = r2 == r1 ? n1 : length(routes[r2]) + 1
            j = rand(rng, 1:jmax)
            return Relocate(Int32(r1), Int32(i), Int32(r2), Int32(j))

        elseif t < 0.55
            r2 = _rand_active(rng, routes)
            i = rand(rng, 1:n1)
            j = rand(rng, 1:length(routes[r2]))
            return SwapMove(Int32(r1), Int32(i), Int32(r2), Int32(j))

        elseif t < 0.70
            n1 >= 3 || continue
            i = rand(rng, 1:(n1 - 1))
            j = rand(rng, (i + 1):n1)
            return TwoOpt(Int32(r1), Int32(i), Int32(j))

        elseif t < 0.85
            n1 >= 2 || continue
            len = rand(rng, 2:min(3, n1))
            i = rand(rng, 1:(n1 - len + 1))
            r2 = rand(rng, 1:k)
            jmax = r2 == r1 ? (n1 - len + 1) : (length(routes[r2]) + 1)
            j = rand(rng, 1:jmax)
            r2 == r1 && j == i && continue
            return OrOpt(Int32(r1), Int32(i), Int32(len), Int32(r2), Int32(j))

        else
            r2 = _rand_active(rng, routes)
            r2 == r1 && continue
            n2 = length(routes[r2])
            (n1 == 0 || n2 == 0) && continue
            i = rand(rng, 1:n1)
            j = rand(rng, 1:n2)
            return TwoOptStar(Int32(r1), Int32(i), Int32(r2), Int32(j))
        end
    end

    # Fallback determinista: mover el primer cliente de la primera ruta activa.
    r1 = _rand_active(rng, routes)
    r1 == 0 && return nothing
    return Relocate(Int32(r1), Int32(1), Int32(r1), Int32(length(routes[r1])))
end

"""
    move_attributes(m, sol) -> Tuple

Clientes implicados en el movimiento. Se evalúa **antes** de aplicar `m`; se usa
para la memoria tabú.
"""
move_attributes(m::Relocate, sol::Solution) = (sol.routes[m.from][m.i],)

move_attributes(m::OrOpt, sol::Solution) =
    (sol.routes[m.r1][m.i], sol.routes[m.r1][m.i + m.len - 1])

move_attributes(m::SwapMove, sol::Solution) =
    (sol.routes[m.r1][m.i], sol.routes[m.r2][m.j])

move_attributes(m::TwoOpt, sol::Solution) =
    (sol.routes[m.r][m.i], sol.routes[m.r][m.j])

move_attributes(m::TwoOptStar, sol::Solution) =
    (sol.routes[m.r1][m.i], sol.routes[m.r2][m.j])
