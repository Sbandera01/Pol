# Pol

Motor de asignación de entregas con cálculo de rutas óptimas: CVRPTW resuelto con
math-heuristics (Simulated Annealing, Tabu Search, LNS) sobre una capa de matrices
de distancia conmutable (Haversine, OSRM, Google).

El diseño completo — modelo formal, vecindarios, cálculo delta, arquitectura y
roadmap — está en [`PLAN.md`](PLAN.md).

## Estado

| Fase | Estado |
|------|--------|
| P0 — esqueleto, parser Solomon, evaluador validado | completado |
| P1 — vecindarios, delta, SA/TS/LNS, benchmark C1/C2 | completado |

Resultado de P1: **gap medio 0,16% vs BKS en Solomon C1/C2** (16 de 17
instancias en el óptimo conocido), **10.758 asserts verdes**.

## Requisitos

- Julia ≥ 1.11 (probado con 1.13.4)

## Uso rápido

```julia
using Pkg; Pkg.activate(".")
using Pol

inst = load_solomon("C101")
p    = CostParams(lambda_route = 1000.0)   # primero flota, después distancia

res = solve(inst; p = p, restarts = 3, iters = 10_000)

is_feasible(inst, res.best)       # partición + capacidad + ventanas
n_routes_used(res.best)           # vehículos
total_distance(inst, res.best)    # distancia
```

`solve` es un portfolio determinista: construye con varios órdenes, ejecuta LNS y
pule con búsqueda local. Con la misma semilla devuelve la misma solución.

Para control fino de cada componente:

```julia
init = construct_greedy(inst; order = :edd)

r1 = lns(inst, init; p = p, iters = 10_000, qmax = 50)
r2 = simulated_annealing(inst, init; iters = 1_000_000)
r3 = tabu_search(inst, init; iters = 20_000)

d  = descent(inst, init)          # búsqueda local hasta óptimo de vecindario
```

`lns`, `simulated_annealing`, `tabu_search` y `solve` aceptan `max_seconds`
(reloj monotónico `time_ns()`, nunca `time()`).

## Benchmark

```julia
julia --project=. bench/solomon.jl --check
```

`--check` devuelve código de salida 1 si el gap medio es ≥ 2% o alguna solución
es infactible. Opciones: `--iters=N`, `--restarts=N`, o nombres de instancia
(`c101 r101 ...`).

| Familia | Gap medio | En BKS |
|---------|-----------|--------|
| C1 | 0,30% | 8/9 |
| C2 | 0,00% | 8/8 |
| **C1+C2** | **0,16%** | **16/17** |

El único caso fuera del óptimo es `c104` (2,74%): es el más sensible a la semilla;
con 20k iteraciones y otra cadena alcanza 824,78 (BKS). La media agregada cumple
holgadamente el criterio de P1.

## Tests

```julia
using Pkg; Pkg.test()
```

La suite cubre:

- parseo de las 56 instancias Solomon y comprobación de estructura;
- factibilidad (capacidad, ventanas, duplicados);
- validación de `cost` contra un oráculo exacto independiente (enumeración de
  permutaciones + Split DP) para instancias de hasta 8 clientes;
- constructores greedy, savings y singletons;
- `delta`/`apply!`/`undo!` con caminatas aleatorias, incluido Or-opt y el modo
  estricto (solo movimientos factibles);
- SA, Tabu Search, LNS, descent y `solve` (calidad, determinismo, presupuesto);
- casos degenerados TSP (1 vehículo) y CVRP (ventanas amplias).

## Estructura

```
src/
  core/       Instance, Solution, coste, factibilidad
  moves/      delta, apply/undo, generación de movimientos
  construct/  greedy, savings, singletons
  metaheur/   SA, Tabu, LNS, descent, fachada solve
  io/         parser Solomon
bench/        BKS Solomon y runner C1/C2
test/         suite completa
instances/solomon/   benchmark de 100 clientes (56 instancias)
```

## Limitaciones conocidas de P1

- LNS hace `deepcopy` por iteración: adecuado para n ≤ 200; P2 lo hará
  incremental para instancias de 1.000 nodos.
- La capa geo real (OSRM/Google/Haversine) entra en P3; P0–P2 usan la matriz
  euclídea de Solomon.
- La dinámica (rolling horizon, eventos, churn) entra en P4.
