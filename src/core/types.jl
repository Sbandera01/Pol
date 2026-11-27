# Tipos base del motor.
#
# Convención de índices (1-based, como Julia):
#   nodo 1        = depósito
#   nodos 2..n+1  = clientes
#   inst.n        = número de clientes (sin contar el depósito)

"""
    LatLon(lat, lon)

Coordenada geográfica en grados WGS84.
"""
struct LatLon
    lat::Float64
    lon::Float64
end

"""
    Instance

Instancia de VRPTW. `dist` y `time` son matrices `(n+1)×(n+1)` en metros y
segundos. `tw[i] = (ready, due)`; `cap[k]` es la capacidad del vehículo `k`.
"""
struct Instance
    name::String
    n::Int32
    depot::Int32
    xy::Vector{NTuple{2,Float64}}
    dist::Matrix{Float64}
    time::Matrix{Float64}
    demand::Vector{Float64}
    cap::Vector{Float64}
    tw::Vector{NTuple{2,Float64}}
    service::Vector{Float64}
    weight::Vector{Float64}
    horizon::Vector{Float64}
    vehicles::Int32
end

"""
    Solution(routes, unassigned = Int32[])

Solución como conjunto de rutas explícitas. Es la única fuente de verdad: no
contiene estado derivado (carga, tiempos, slack), que vive en un `Workspace`
reconstruible.
"""
struct Solution
    routes::Vector{Vector{Int32}}
    unassigned::Vector{Int32}
end

Solution(routes::Vector{Vector{Int32}}) = Solution(routes, Int32[])
Solution(routes::AbstractVector{<:AbstractVector{<:Integer}}) =
    Solution(Vector{Int32}[Int32.(r) for r in routes])
Solution() = Solution(Vector{Vector{Int32}}(), Int32[])

Base.:(==)(a::Solution, b::Solution) =
    a.routes == b.routes && a.unassigned == b.unassigned

Base.show(io::IO, inst::Instance) =
    print(io, "Instance(\"$(inst.name)\", n=$(inst.n), K=$(inst.vehicles), cap=$(inst.cap[1]))")

Base.show(io::IO, sol::Solution) =
    print(io, "Solution($(length(sol.routes)) rutas, $(length(sol.unassigned)) sin asignar)")

"""
    make_instance(; name, xy, demand, tw, service, cap, vehicles, weight, horizon, scale)

Construye una instancia a partir de datos crudos. Las distancias son euclídeas
multiplicadas por `scale`; el tiempo de viaje se inicializa igual a la distancia
(convención Solomon). `horizon[i]` es el tiempo de referencia para normalizar la
penalización convexa de retraso.
"""
function make_instance(;
    name::AbstractString = "instance",
    xy::AbstractVector{<:NTuple{2,<:Real}},
    demand::AbstractVector{<:Real},
    tw::AbstractVector{<:NTuple{2,<:Real}},
    service::AbstractVector{<:Real},
    cap::Union{Real,AbstractVector{<:Real}},
    vehicles::Integer = length(demand) - 1,
    weight::Union{Nothing,AbstractVector{<:Real}} = nothing,
    horizon::Union{Nothing,AbstractVector{<:Real}} = nothing,
    scale::Real = 1.0,
)

    m = length(xy)
    m >= 2 || throw(ArgumentError("se necesita al menos depósito y un cliente"))
    length(demand) == m || throw(ArgumentError("demand debe tener $m entradas"))
    length(tw) == m || throw(ArgumentError("tw debe tener $m entradas"))
    length(service) == m || throw(ArgumentError("service debe tener $m entradas"))
    vehicles >= 1 || throw(ArgumentError("vehicles debe ser >= 1"))

    n = m - 1
    xyf = NTuple{2,Float64}[(Float64(p[1]), Float64(p[2])) for p in xy]
    dem = Float64.(demand)
    twf = NTuple{2,Float64}[(Float64(t[1]), Float64(t[2])) for t in tw]
    srv = Float64.(service)

    dist = Matrix{Float64}(undef, m, m)
    for j in 1:m, i in 1:m
        dx = xyf[i][1] - xyf[j][1]
        dy = xyf[i][2] - xyf[j][2]
        dist[i, j] = Float64(scale) * hypot(dx, dy)
    end

    caps = cap isa Real ? fill(Float64(cap), Int(vehicles)) : Float64.(cap)
    length(caps) == vehicles ||
        throw(ArgumentError("cap debe tener $vehicles entradas o ser un escalar"))

    w = weight === nothing ? ones(m) : Float64.(weight)
    length(w) == m || throw(ArgumentError("weight debe tener $m entradas"))

    h = if horizon === nothing
        depot_due = twf[1][2]
        Float64[max(depot_due, twf[i][2] + 1.0) for i in 1:m]
    else
        Float64.(horizon)
    end
    length(h) == m || throw(ArgumentError("horizon debe tener $m entradas"))

    return Instance(
        String(name),
        Int32(n),
        Int32(1),
        xyf,
        dist,
        copy(dist),
        dem,
        caps,
        twf,
        srv,
        w,
        h,
        Int32(vehicles),
    )
end
