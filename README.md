# Pol

Motor de asignación de entregas con cálculo de rutas óptimas: CVRPTW resuelto con
math-heuristics (Simulated Annealing, Tabu Search, LNS) sobre una capa de matrices
de distancia conmutable (Haversine, OSRM, Google).

El diseño completo — modelo formal, vecindarios, cálculo delta, arquitectura y
roadmap — está en [`PLAN.md`](PLAN.md).

## Estado

| Fase | Estado |
|------|--------|
| P0 — esqueleto, parser Solomon, evaluador validado | ✅ completado |
| P1 — vecindarios, delta, SA/TS | pendiente |

## Requisitos

- Julia ≥ 1.11 (probado con 1.13.4)

## Uso rápido

```julia
using Pkg; Pkg.activate(".")
using Pol

inst = load_solomon("C101")
sol  = Solution([collect(Int32, 2:11)])   # una ruta de ejemplo
cost(inst, sol)                            # F(S)
is_feasible(inst, sol)                     # partición + capacidad + ventanas
```

## Tests

```julia
using Pkg; Pkg.test()
```

La suite incluye:

- parseo de las 56 instancias Solomon y comprobación de estructura;
- factibilidad (capacidad, ventanas, duplicados);
- validación de `cost` contra un oráculo exacto independiente (enumeración de
  permutaciones + Split DP) para instancias de hasta 8 clientes.

## Estructura

```
src/
  core/   Instance, Solution, coste, factibilidad
  io/     parser Solomon
test/     suite de P0
instances/solomon/   benchmark de 100 clientes (56 instancias)
```
