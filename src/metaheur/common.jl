# Piezas comunes de los metaheurísticos.

struct SearchResult
    best::Solution
    best_cost::Float64
    initial_cost::Float64
    iterations::Int
    accepted::Int
    t0::Float64
end

Base.show(io::IO, r::SearchResult) = print(
    io,
    "SearchResult(best=$(round(r.best_cost; digits = 2)), init=$(round(r.initial_cost; digits = 2)), iters=$(r.iterations), accepted=$(r.accepted))",
)

"""
    calibrate_t0(inst, sol, rng, p; samples=1000, p0=0.5) -> Float64

Temperatura inicial de Boltzmann.

La fórmula clásica `T0 = -mean(ΔE⁺) / ln(p0)` usa la media de los incrementos
positivos. En VRPTW esa distribución tiene cola muy pesada (un movimiento malo
puede violar decenas de ventanas), así que la media queda dominada por valores
de 10⁵ y produce una temperatura que convierte el SA en una caminata aleatoria.

Usamos la escala del paisaje: la magnitud media de los movimientos **de
mejora**, `mean(|ΔE⁻|)`. Es estable, se adapta a la escala de la instancia y
sitúa `T0` en el mismo orden que las ganancias típicas (≈ 10–20 unidades en
Solomon), que es el régimen donde el SA funciona.
"""
function calibrate_t0(inst::Instance, sol::Solution, rng::AbstractRNG,
                      p::CostParams = DEFAULT_COST;
                      samples::Integer = 1000, p0::Float64 = 0.5)
    ws = MoveWorkspace()
    total = 0.0
    n = 0

    for _ in 1:samples
        m = random_move(rng, sol)
        m === nothing && continue
        d = delta(inst, sol, m, ws, p; hard_cap = true)
        if isfinite(d) && d < -1e-12
            total += -d
            n += 1
        end
    end

    n == 0 && return 1.0
    return (total / n) / -log(p0)
end
