# Chequeos de factibilidad y validez estructural.
#
# Ojo con la distinción:
#   - `is_valid`: cada cliente aparece como mucho una vez y los índices son legales.
#   - `is_partition`: además, todos los clientes están asignados.
#   - `is_feasible`: partición + capacidad + ventanas duras.

"""
    is_valid(inst, sol) -> Bool

Comprueba que los índices son legales y que ningún cliente aparece dos veces
(entre rutas o entre rutas y `unassigned`).
"""
function is_valid(inst::Instance, sol::Solution)
    seen = falses(inst.n)

    for route in sol.routes, c in route
        (2 <= c <= inst.n + 1) || return false
        seen[c - 1] && return false
        seen[c - 1] = true
    end

    for c in sol.unassigned
        (2 <= c <= inst.n + 1) || return false
        seen[c - 1] && return false
        seen[c - 1] = true
    end

    return true
end

"""
    is_partition(inst, sol) -> Bool

`is_valid` y además todos los clientes están asignados exactamente una vez.
"""
function is_partition(inst::Instance, sol::Solution)
    is_valid(inst, sol) || return false
    isempty(sol.unassigned) || return false
    seen = falses(inst.n)
    for route in sol.routes, c in route
        seen[c - 1] = true
    end
    return all(seen)
end

"""
    is_capacity_feasible(inst, sol) -> Bool
"""
function is_capacity_feasible(inst::Instance, sol::Solution)
    for (k, route) in enumerate(sol.routes)
        q = inst.cap[min(k, length(inst.cap))]
        route_load(inst, route) <= q + 1e-9 || return false
    end
    return true
end

"""
    is_time_feasible(inst, sol) -> Bool

Ventanas duras: ninguna llegada puede superar `due`.
"""
function is_time_feasible(inst::Instance, sol::Solution)
    for route in sol.routes
        evaluate_route(inst, route).lateness <= 1e-9 || return false
    end
    return true
end

"""
    is_feasible(inst, sol) -> Bool
"""
function is_feasible(inst::Instance, sol::Solution)
    return is_partition(inst, sol) &&
           is_capacity_feasible(inst, sol) &&
           is_time_feasible(inst, sol)
end
