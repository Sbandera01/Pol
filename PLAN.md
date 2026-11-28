# Pol — Motor de asignación de entregas con rutas óptimas

**Plan de diseño y modelado formal**
Versión 0.1 · Estado: P0 en curso

---

## Índice

1. [Problema y alcance](#1-problema-y-alcance)
2. [Decisiones de arquitectura (ADR)](#2-decisiones-de-arquitectura-adr)
3. [Modelo formal](#3-modelo-formal)
4. [Capa geo: matriz primero](#4-capa-geo-matriz-primero)
5. [Representación y cálculo delta](#5-representación-y-cálculo-delta)
6. [Vecindarios](#6-vecindarios)
7. [Metaheurísticas](#7-metaheurísticas)
8. [Dinámica y anytime](#8-dinámica-y-anytime)
9. [Concurrencia y UI](#9-concurrencia-y-ui)
10. [Estructura del repositorio](#10-estructura-del-repositorio)
11. [Validación](#11-validación)
12. [Roadmap](#12-roadmap)
13. [Riesgos](#13-riesgos)
14. [P0: checklist de arranque](#14-p0-checklist-de-arranque)

---

## 1. Problema y alcance

Dado un depósito, una flota heterogénea y un conjunto de direcciones de entrega sin
orden predefinido, se busca asignar entregas a vehículos y secuenciar cada ruta
minimizando coste de desplazamiento y penalizaciones de servicio, respetando
capacidad, ventanas horarias y prioridades.

El motor se construye por **niveles de complejidad** sobre la misma base de código;
cada nivel añade restricciones sin reescribir el núcleo.

| Nivel | Problema | Restricciones activas | Uso |
|-------|----------|-----------------------|-----|
| 0 | TSP / TSP-path | ninguna | validar vecindarios y delta |
| 1 | CVRP | capacidad, flota | benchmarks base |
| 2 | **CVRPTW** | + ventanas, servicio | **núcleo del producto** |
| 3 | CVRPTW-P | + prioridades, penalizaciones convexas | entregas reales |
| 4 | D-VRPTW | + eventos, rolling horizon | operación en vivo |

**Fuera de alcance (v0):** pickup & delivery con precedencias (PDPTW), flota con
turnos múltiples, y ruteo multi-depósito. La arquitectura los admite, pero no se
implementan hasta que el nivel 3 esté validado.

### Correcciones de rumbo respecto al planteamiento inicial

1. **Waze no es un proveedor de rutas.** No existe API pública de routing ni de
   matrices; `Waze for Cities` es un programa de intercambio de datos para socios y
   las notificaciones de tráfico son *partner-only*. Waze queda como fuente opcional
   de **eventos de tráfico** en el nivel 4, nunca como motor de costes.
2. **La API de mapas no entra en el bucle del solver.** Una instancia de 60 paradas
   tiene 3.600 pares; un SA calibrado evalúa del orden de 10^5–10^6 movimientos por
   minuto. El patrón obligatorio es: **una matriz N×N por replanificación →
   optimización local sobre la matriz → una llamada de geometría al final para
   dibujar**.
3. **ΔF ∈ O(1) exacto no es gratis con ventanas ni con penalizaciones convexas.**
   Ver §5.3 para la derivación y sus límites.
4. **Julia para el solver, Julia para la UI.** Ver ADR-001.

---

## 2. Decisiones de arquitectura (ADR)

### ADR-001 — UI con Bonito.jl + WGLMakie

Backend y frontend en el mismo proceso Julia, servido al navegador. El snapshot del
plan se renderiza sin serialización ni puente FFI, y el mapa se dibuja con MapLibre
GL JS embebido.

- **Ventaja:** iteración rápida, cero empaquetado nativo, un solo lenguaje.
- **Riesgo asumido:** el acabado visual es inferior al de una app nativa. Mitigación:
  el backend se aísla tras una API HTTP/WS desde el principio, de modo que un cambio
  a Tauri sea incremental y no reescritura.

### ADR-002 — Capa geo tras `MatrixProvider` conmutable

Se empieza con `HaversineProvider` (great-circle × factor de rodeo 1.35) para no
bloquear P0/P1 en infraestructura. OSRM y Google entran en P3 como implementaciones
del mismo contrato, más un `CachedProvider` que envuelve a cualquiera.

- **Ventaja:** el solver nunca depende de la red; los tests son deterministas.
- **Riesgo asumido:** las distancias Haversine no reflejan la red vial. Mitigación:
  el factor de rodeo se calibra contra OSRM en P3 y los benchmarks usan distancias
  euclídeas de Solomon, que es el estándar de la literatura.

### ADR-003 — CVRPTW estático antes que dinámico

Ningún componente de rolling horizon hasta que el delta sea demostrablemente exacto
bajo test aleatorio. La dinámica se construye encima de un solver que no miente.

### ADR-004 — Rutas explícitas, no *giant tour + split*

`Solution` es un vector de rutas. El split de Prins simplifica vecindarios pero
complica ventanas y hace opaco el delta; con rutas explícitas `apply`/`undo` son
push/pop y el estado auxiliar se actualiza por sufijo.

---

## 3. Modelo formal

### 3.1 Conjuntos y parámetros

- $C = \{1,\dots,n\}$ clientes; depósito $0$; $V = C \cup \{0\}$.
- Flota $K$; vehículo $k$ con capacidad $q_k$ y coste fijo $f_k$.
- Arcos $A = V \times V$ con coste $c_{ij}$ y tiempo $t_{ij}$.
- Demanda $d_i \ge 0$, servicio $s_i \ge 0$, ventana $[a_i, b_i]$.
- Prioridad $w_i > 0$, horizonte de castigo $T_{\max,i} > a_i$, exponente $k_p \ge 2$.

### 3.2 Variables

$$
x_{ijk} \in \{0,1\}, \quad y_{ik} \in \{0,1\}, \quad
T_i \ge 0,\ W_i \ge 0,\ L_i \ge 0,\ Q_k \ge 0
$$

$T_i$ llegada, $W_i$ espera, $L_i$ retraso, $Q_k$ carga del vehículo.

### 3.3 Objetivo

$$
\min \; \sum_{(i,j)\in A}\sum_{k\in K} c_{ij}\,x_{ijk}
\;+\; \sum_{k\in K} f_k\,[\,\text{ruta } k \text{ usada}\,]
\;+\; \sum_{i\in C} w_i\left(\frac{\max(0,\,T_i - b_i)}{T_{\max,i} - b_i}\right)^{k_p}
\;+\; \lambda_u\,|U|
\;+\; \lambda_q \sum_{k\in K}\max(0, Q_k - q_k)
$$

con $U$ el conjunto de clientes no asignados. El término convexo ($k_p \ge 2$)
penaliza el retraso de forma superlineal y evita que el solver concentre todo el
castigo en las mismas paradas.

### 3.4 Restricciones

**Flujo y visita única**

$$
\sum_{j \in V} x_{ijk} = \sum_{j \in V} x_{jik} = y_{ik}
\quad \forall i \in C,\ k \in K
$$

$$
\sum_{k \in K} y_{ik} + u_i = 1 \quad \forall i \in C
$$

**Capacidad** (con carga acumulada)

$$
Q_k = \sum_{i \in C} d_i\, y_{ik} \le q_k \quad \forall k
$$

**Propagación temporal**

$$
T_j \ge T_i + s_i + t_{ij} - M\,(1 - x_{ijk})
\quad \forall (i,j) \in A,\ k \in K
$$

$$
T_i \ge a_i,\quad L_i \ge T_i - b_i
$$

**Eliminación de subtours:** MTZ para el MILP de referencia; en la metaheurística
no es necesaria porque las rutas son listas.

### 3.5 Versión para la metaheurística

El solver no resuelve el MILP; evalúa una función escalar:

$$
F(S) = \underbrace{\sum_{k}\sum_{(i,j)\in R_k} c_{ij}}_{\text{distancia}}
\;+\; \underbrace{\sum_{i \in C} w_i\left(\frac{\max(0,\,T_i(S) - b_i)}{T_{\max,i} - b_i}\right)^{k_p}}_{\text{servicio}}
\;+\; \lambda_u\,|U|
\;+\; \lambda_q \sum_k \max(0, Q_k - q_k)
$$

Los multiplicadores $\lambda$ se adaptan entre reinicios (penalización adaptativa),
no dentro de una evaluación de vecindario.

### 3.6 Anti-inanición

El *aging* **no** entra en $F$: rompe la estacionariedad del delta. Se actualiza el
peso entre iteraciones de LNS:

$$
w_i \leftarrow w_i\left(1 + \alpha\,\frac{\max(0,\, \tau - r_i)}{\tau_0}\right)
$$

donde $r_i$ es el instante en que la tarea entró en la cola. Así, durante toda la
evaluación de un vecindario los pesos son constantes y el delta sigue siendo válido.

### 3.7 Teoría de colas como señal de admisión

Para estimar si una zona admite más trabajo se usa $M/M/c$:

$$
\rho = \frac{\lambda}{c\,\mu}, \qquad P_{\text{espera}} = \frac{(c\rho)^c}{c!\,(1-\rho)}\left[\sum_{j=0}^{c-1}\frac{(c\rho)^j}{j!} + \frac{(c\rho)^c}{c!\,(1-\rho)}\right]^{-1}
$$

$\rho \to 1$ indica saturación: el horizonte de replanificación debe acortarse y la
penalización convexa subir. Es una señal de admisión, no un término del objetivo.

---

## 4. Capa geo: matriz primero

### 4.1 Contrato

```julia
abstract type MatrixProvider end

matrix(p::MatrixProvider, pts::Vector{LatLon}; profile=:car, depart=now())
    ::Tuple{Matrix{Float64}, Matrix{Float64}}      # (dist_m, time_s)

geometry(p::MatrixProvider, seq::Vector{Int32}; profile=:car)
    ::Vector{LatLon}
```

Implementaciones previstas: `HaversineProvider`, `OSRMProvider`, `GoogleProvider`,
`CachedProvider{<:MatrixProvider}`, `CompositeProvider` (OSRM con fallback Google).

### 4.2 Caché

- Clave: `hash(round.(coords, 5), provider, profile, ventana_de_salida)`.
- Almacenamiento: SQLite, una fila por par ordenado.
- Invalidación incremental: un evento sobre la parada $i$ invalida solo la fila y la
  columna $i$, no la matriz completa.
- TTL dependiente del perfil: 24 h para distancias, 5–15 min para tiempos con
  tráfico.

### 4.3 Presupuesto de llamadas

| Proveedor | Coste | Tráfico | Papel |
|-----------|-------|---------|-------|
| Haversine | 0 | no | desarrollo y tests |
| OSRM self-hosted | 0 | no | producción por defecto |
| Valhalla / GraphHopper | infraestructura | sí (si se configura) | alternativa OSM |
| Google Routes API | por elemento | sí | validación y modo premium |
| Google Route Optimization | por vehículo/parada | sí | oráculo de calidad, nunca en bucle |
| Waze | — | eventos | solo nivel 4, si hay convenio |

**Regla dura:** ninguna llamada de red dentro de `delta`, `apply!` o el bucle SA/TS.
La capa geo se invoca solo en la construcción de instancia y en el snapshot final.

### 4.4 Geocoding

Direcciones → coordenadas por lotes (`Nominatim` con rate limit, o Google
Geocoding en modo premium). Toda geocodificación pasa por una pantalla de
confirmación manual antes de entrar al solver: una coordenada mal puesta arruina el
plan y es indistinguible de un mal solver.

---

## 5. Representación y cálculo delta

### 5.1 Estado

```julia
struct Instance
    n::Int32; depot::Int32
    xy::Vector{NTuple{2,Float64}}
    dist::Matrix{Float64}; time::Matrix{Float64}
    demand::Vector{Float64}; cap::Vector{Float64}
    tw::Vector{NTuple{2,Float64}}; service::Vector{Float64}
    weight::Vector{Float64}; horizon::Vector{Float64}
end

struct Solution                       # fuente de verdad: solo las rutas
    routes::Vector{Vector{Int32}}
    unassigned::Vector{Int32}
end

struct Workspace                      # estado derivado, reconstruible
    load::Vector{Float64}
    earliest::Vector{Vector{Float64}}
    latest::Vector{Vector{Float64}}
    slack::Vector{Float64}
    moments::Vector{Matrix{Float64}}  # M_0..M_{k_p} por ruta
end
```

El `Solution` nunca contiene estado derivado; el `Workspace` se recalcula en
`apply!`. Un `undo` mal escrito no puede dejar la solución inconsistente, solo el
workspace, y el test de invariantes lo detecta.

### 5.2 Movimientos reversibles

```julia
abstract type Move end
struct Relocate <: Move; from::Int32; i::Int32; to::Int32; j::Int32; end
struct OrOpt    <: Move; r1::Int32; i::Int32; len::Int32; r2::Int32; j::Int32; end
struct Swap     <: Move; r1::Int32; i::Int32; r2::Int32; j::Int32; end
struct TwoOpt   <: Move; r::Int32; i::Int32; j::Int32; end
struct TwoOptStar <: Move; r1::Int32; i::Int32; r2::Int32; j::Int32; end

apply!(s::Solution, m::Move, w::MoveWorkspace)::Nothing
undo!(s::Solution, m::Move, w::MoveWorkspace)::Nothing
delta(inst::Instance, s::Solution, m::Move, w::MoveWorkspace)::Float64
```

> **Implementación P1.** `delta` recalcula únicamente las rutas afectadas
> (`O(L)` con `L ≈ 10`), no la solución completa. Es más barato que el
> bookkeeping de momentos y, sobre todo, imposible de romper por un `undo` mal
> escrito. El delta `O(1)` con momentos prefijados y *slack* se añadirá cuando el
> perfil lo exija, usando esta implementación como oráculo.

### 5.3 Derivación del delta para el término convexo

Con $C_i(t) = w_i\,(\max(0,t-b_i)/(T_{\max,i}-b_i))^{k_p}$ y un desplazamiento
uniforme $\delta$ sobre un sufijo de la ruta (desplazando $t_i - b_i$):

$$
\sum_i w_i\,(t_i+\delta)^{k_p}
= \sum_{j=0}^{k_p} \binom{k_p}{j} \delta^{\,k_p-j} \underbrace{\sum_i w_i\,t_i^{\,j}}_{M_j}
$$

Con los momentos prefijados $M_0,\dots,M_{k_p}$ el delta es $O(k_p)$, es decir
$O(1)$ para $k_p$ fijo. **Límite:** la fórmula solo vale mientras $\delta$ sea
uniforme. En cuanto una parada entra en espera o alcanza un *release date*, el sufijo
se resetea y el desplazamiento deja de ser constante.

**Solución:** estructura de Savelsbergh. Se mantienen `earliest`/`latest` y *forward
time slack*; el delta se propaga solo hasta el primer punto de reset y la
factibilidad se verifica en $O(1)$ amortizado. Para movimientos que invierten un
segmento (2-opt) el delta de distancia sigue siendo $O(1)$ pero el de tiempo es
$O(k)$: se acepta con $k \le 30$ o se restringe la reversión a rutas cortas.

**Invariante de oro:** para todo movimiento,

```
delta(S, m) == F(apply(S, m)) - F(S)      (tolerancia 1e-9)
undo(apply(S, m)) == S
```

Se testea con caminatas aleatorias de 10.000 movimientos antes de escribir el SA.

---

## 6. Vecindarios

| Movimiento | Alcance | Δ distancia | Δ tiempo | Reversible |
|------------|---------|-------------|----------|------------|
| Relocate 1–3 (Or-opt) | intra/inter | O(1) | O(1) hasta reset | trivial |
| Swap | intra/inter | O(1) | O(1) | trivial |
| 2-opt | intra | O(1) | O(k) | sí (re-invertir) |
| 2-opt\* | inter | O(1) | O(1) con slack | sí |
| Cross-exchange | inter | O(1) | O(k) | sí |
| Segment reversal | intra | O(1) | O(k) | sí |
| Ejection chain | inter | O(1) amort. | O(k) | requiere pila |

**Regla:** solo los movimientos con delta exacto y `undo` probado entran al SA/TS
caliente. Los caros se reservan para LNS, donde ya se paga un repair.

> **Implementados en P1:** `Relocate`, `OrOpt` (segmentos 2–3), `Swap`, `2-opt` y
> `2-opt*`, todos con `delta`, `apply!` y `undo!` validados por caminata aleatoria.
> Cross-exchange y ejection chains quedan para P2.

Orden de implementación: `Relocate` → `Swap` → `2-opt` → `2-opt*`.

---

## 7. Metaheurísticas

No compiten en paralelo por el mismo presupuesto; se orquestan en capas.

### 7.1 Construcción

Savings de Clarke-Wright o *regret-2* con ventanas. Debe producir una solución
factible (o casi) para no arrancar el SA desde el inframundo.

### 7.2 Calibración de temperatura

La fórmula clásica

$$
T_0 = -\frac{\overline{\Delta E}_+}{\ln P_0}, \qquad P_0 \approx 0.5
$$

se implementó y se descartó: en VRPTW la distribución de $\Delta E_+$ tiene cola
muy pesada (un movimiento malo puede violar decenas de ventanas), la media queda
dominada por valores de $10^5$ y el SA se convierte en una caminata aleatoria.

Calibración usada en P1: la escala del paisaje, es decir la magnitud media de los
movimientos **de mejora**:

$$
T_0 = \frac{\overline{|\Delta E_-|}}{-\ln P_0}
$$

Es estable, se adapta a la escala de la instancia y sitúa $T_0$ en el orden de las
ganancias típicas (≈ 10–20 unidades en Solomon). Se muestrean ~1.000 movimientos
sin aplicarlos.

Enfriamiento geométrico $T_{t+1} = \alpha T_t$ con $\alpha \in [0.995, 0.9995]$,
recalentamiento al estancarse y criterio de Metropolis-Hastings:

$$
P(\text{aceptar}) = \min\left(1, \exp\left(-\frac{\Delta F}{T}\right)\right)
$$

### 7.3 Bucle principal: LNS con aceptación SA (*LNS-SA*)

> **Estado P1.** Implementado en `src/metaheur/lns.jl`: destroy random, Shaw
> (related), worst y **route removal**; repair voraz con capacidad y ventanas
> duras; aceptación Metropolis-Hastings con enfriamiento. La eliminación de una
> ruta completa es el mecanismo que permite bajar el número de vehículos, algo
> que un SA de movimientos locales no puede hacer sin empeorar mucho el coste
> intermedio. `descent` (relocate, Or-opt, swap, 2-opt, 2-opt*) pule el
> incumbente y `solve` orquesta varias cadenas con presupuesto monotónico.

**Destroy:** random, worst, Shaw (relatedness
$R_{ij} = 1/(c_{ij} + |t_i - t_j| + |d_i - d_j|)$), *string removal* (SISR) y
route removal. SISR es barato y estado del arte en CVRP.

**Repair:** greedy, regret-3, y exacto para subconjuntos pequeños.

> **Matiz importante.** El Método Húngaro resuelve *asignación de tareas a
> vehículos* (relajación del GAP), no la secuencia dentro de cada ruta. Para la
> secuencia exacta se necesita Held-Karp $O(k^2 2^k)$ sobre el subconjunto liberado
> ($k \le 12$–15) o un DP de inserción óptima $O(n)$ por parada en una ruta fija.
> El Húngaro entra como cota inferior y asignación; el DP, como reparación real.

### 7.4 Intensificación: Tabu Search

Sobre el incumbente, con memoria por atributo (arco o cliente), tenure
$\approx 0.1$–$0.2 \times |\mathcal{N}|$, criterio de aspiración si mejora el mejor
global, y diversificación por hash de solución. La lista tabú se reinicia al cambiar
de vecindario.

> **Estado P1.** Implementado con muestreo del vecindario por iteración
> (`samples` movimientos), memoria tabú por cliente y criterio de aspiración.

### 7.5 Élite pool

10–20 soluciones diversas (no solo la mejor). El reinicio muestrea del pool y aplica
perturbación; evita que el SA converja al mismo óptimo local tras cada recalentón.

---

## 8. Dinámica y anytime

- **Rolling horizon:** ventana congelada (paradas comprometidas), ventana de
  replanificación, ventana de previsión. Al llegar un evento: congelar, reconstruir
  la matriz solo de los pares afectados, re-optimizar con *warm start*.
- **Anytime:** el solver publica el mejor snapshot cada $X$ ms. El presupuesto se
  controla con `time_ns()` (reloj monotónico), nunca con `time()`.
- **Estabilidad:** *churn* = fracción de paradas que cambian de vehículo o posición
  entre replanes. Se penaliza explícitamente; un plan óptimo que cambia todo cada
  30 s es inoperable.
- **Eventos:** nueva entrega, cancelación, avería, retraso de tráfico, llegada en
  ráfaga. Cada uno tiene un handler que decide congelar/replanificar/no hacer nada.

---

## 9. Concurrencia y UI

- Solver en una `Task` fijada a un hilo; publica **snapshots inmutables**.
- **Triple buffering:** 3 buffers preasignados + `Threads.Atomic{Int}` para el swap
  de índice. El escritor llena el *back* y hace swap atómico; el lector toma el
  *front*. Nunca bloquea, nunca asigna.
- Canal de comandos UI→solver con capacidad 1 y semántica *latest-wins*.
- Bucle caliente: `@inbounds`, tipos concretos, cero asignaciones, `GC.enable(false)`
  acotado por iteración si el *pause* duele.
- Mapas: MapLibre GL JS + tiles OSM/OSRM. Google Maps JS solo si el cliente lo exige.

---

## 10. Estructura del repositorio

```
Pol/
├─ PLAN.md
├─ Project.toml
├─ src/
│  ├─ Pol.jl
│  ├─ core/        # Instance, Solution, cost, feasibility, invariants
│  ├─ geo/         # MatrixProvider (OSRM|Google|Haversine), cache, geocoding
│  ├─ moves/       # apply/undo, delta, prefix moments, slack
│  ├─ metaheur/    # SA, Tabu, LNS, destroy/repair, elite pool
│  ├─ exact/       # Hungarian, Held-Karp, insertion DP
│  ├─ dynamic/     # rolling horizon, event bus, churn
│  ├─ io/          # Solomon, CVRPLIB, JSON3, config
│  └─ ui/          # server, snapshots, triple buffer
├─ test/           # unit + property (delta == recálculo) + differential
├─ bench/          # BenchmarkTools, perfiles anytime
├─ instances/      # Solomon, Gehring-Homberger, Li&Lim
└─ ui/             # Bonito
```

Dependencias núcleo: `JuMP` + `HiGHS` (subproblemas exactos y baseline MILP),
`HTTP`/`Downloads`, `JSON3`, `StableRNGs` (reproducibilidad), `BenchmarkTools`,
`Test`, `SQLite` o `JLD2` para caché de matrices. Empaquetado final con
`PackageCompiler.jl`/`juliac` para evitar el *time-to-first-plot*.

---

## 11. Validación

1. **Invariante crítico:** `delta == F(apply) - F(apply)` para 10.000 movimientos
   aleatorios, exacto a 1e-9. Sin esto, todo lo demás es fe.
2. **Referencia exacta:** enumeración de rutas para $n \le 8$; `cost` debe coincidir
   con el mínimo.
3. **Benchmarks:** Solomon (100 nodos), Gehring-Homberger (200–1000), CVRPLIB X,
   Li&Lim para PDPTW. Métricas: *gap* vs BKS, tiempo-a-objetivo, perfil anytime.
4. **Baselines:** OR-Tools y Google Route Optimization API como oráculos de calidad,
   nunca en el bucle.
5. **Dinámico:** no hay benchmark estándar → trazas de eventos sintéticas
   reproducibles por semilla.
6. **Propiedades:** factibilidad, conservación de carga, reversibilidad
   `undo(apply(S,m)) == S`.

---

## 12. Roadmap

| Fase | Entregable | Criterio de salida |
|------|------------|--------------------|
| P0 | `juliaup`, esqueleto, CI, loader Solomon, evaluador validado | ✅ 398 tests verdes; `F(S)` coincide con oráculo exacto (n ≤ 8) |
| P1 | TSP + CVRP, vecindarios con delta, SA y TS | ✅ gap medio 0,16% vs BKS en C1/C2 (16/17 en BKS); 10.758 tests verdes |
| P2 | CVRPTW + prioridades + LNS con repair exacto | gap < 3% en Solomon R1/RC1 |
| P3 | Capa geo real (matriz, caché, OSRM), geocoding por lotes | plan sobre direcciones reales |
| P4 | Rolling horizon + anytime + eventos | replan < 2 s, churn < 15% |
| P5 | UI + mapa + editor de paradas | demo end-to-end |
| P6 | Hardening, empaquetado, benchmarks finales | binario instalable Win/mac/Linux |

---

## 13. Riesgos

| Riesgo | Impacto | Mitigación |
|--------|---------|------------|
| Coste de Google si se cuela una llamada de routing en el bucle | alto | arquitectura matriz-primero + regla dura en §4.3 |
| Delta sutilmente incorrecto con ventanas | alto | property tests desde P1, no al final |
| OSRM self-hosted como infraestructura | medio | decidir si es requisito o *nice to have* |
| Empaquetado cross-platform de UI nativa | alto | Bonito elimina el problema (ADR-001) |
| Waze como proveedor de rutas | alto | eliminado del diseño |
| Geocoding erróneo | alto | pantalla de confirmación manual obligatoria |

---

## 14. P0: checklist de arranque

- [x] Instalar Julia 1.13.4 vía `juliaup`.
- [x] `Pkg.generate("Pol")` y dependencias núcleo.
- [x] Loader de Solomon (`C1`, `R1`, `RC1`, `C2`, `R2`, `RC2`) → `Instance`.
- [x] `cost(inst, sol)` e `is_feasible(inst, sol)` sin metaheurística.
- [x] Test de referencia: enumeración exhaustiva para $n \le 8$ en 5 instancias.
- [x] CI en Windows / macOS / Linux (workflow añadido; pendiente de subir a GitHub).

**Criterio de salida:** `Pkg.test()` verde en los tres SO y una tabla de costes que
cuadra con el oráculo exacto.

Estado local: **398 tests verdes en 2.4 s** (Windows, Julia 1.13.4). El CI queda
listo para ejecutarse en cuanto el repo se publique.
