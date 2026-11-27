# Lectura del benchmark de Solomon (formato de texto original, 100 clientes).
#
# Estructura del fichero:
#
#   C101
#
#   VEHICLE
#   NUMBER     CAPACITY
#     25         200
#
#   CUSTOMER
#   CUST NO.  XCOORD.   YCOORD.    DEMAND   READY TIME  DUE DATE   SERVICE   TIME
#
#     0      40         50          0          0       1236          0
#     1      45         68         10        912        967         90
#     ...

"""
    solomon_dir() -> String

Directorio con las instancias Solomon. Funciona tanto con el paquete
desarrollado (`Pkg.develop`) como con el repo clonado.
"""
function solomon_dir()
    d = joinpath(pkgdir(@__MODULE__), "instances", "solomon")
    isdir(d) && return d
    return joinpath(@__DIR__, "..", "..", "instances", "solomon")
end

"""
    solomon_files() -> Vector{String}

Rutas de todos los ficheros `.txt` de instancias Solomon, ordenadas.
"""
function solomon_files()
    dir = solomon_dir()
    isdir(dir) || return String[]
    return sort([joinpath(dir, f) for f in readdir(dir) if endswith(lowercase(f), ".txt")])
end

"""
    parse_solomon(path) -> Instance
"""
function parse_solomon(path::AbstractString)
    isfile(path) || throw(ArgumentError("no existe la instancia: $path"))
    lines = readlines(path)
    isempty(lines) && throw(ArgumentError("instancia vacía: $path"))

    name = strip(lines[1])

    # --- bloque VEHICLE -----------------------------------------------------
    vstart = findfirst(l -> occursin("VEHICLE", uppercase(l)), lines)
    vstart === nothing && throw(ArgumentError("falta la sección VEHICLE en $path"))

    vehicles = 0
    capacity = 0
    for l in lines[(vstart + 1):end]
        toks = split(strip(l))
        length(toks) == 2 || continue
        a = tryparse(Int, toks[1])
        b = tryparse(Int, toks[2])
        (a === nothing || b === nothing) && continue
        vehicles, capacity = a, b
        break
    end
    vehicles > 0 || throw(ArgumentError("no se pudo leer la flota en $path"))

    # --- bloque CUSTOMER ----------------------------------------------------
    cstart = findfirst(l -> occursin("CUSTOMER", uppercase(l)), lines)
    cstart === nothing && throw(ArgumentError("falta la sección CUSTOMER en $path"))

    rows = NTuple{7,Int}[]
    for l in lines[(cstart + 1):end]
        toks = split(strip(l))
        length(toks) == 7 || continue
        vals = tryparse.(Int, toks)
        any(isnothing, vals) && continue
        push!(rows, (vals[1], vals[2], vals[3], vals[4], vals[5], vals[6], vals[7]))
    end

    length(rows) >= 2 || throw(ArgumentError("no se pudieron leer clientes en $path"))
    rows[1][1] == 0 || throw(ArgumentError("la primera fila debe ser el depósito (0)"))

    m = length(rows)
    xy = NTuple{2,Float64}[(Float64(r[2]), Float64(r[3])) for r in rows]
    demand = Float64[r[4] for r in rows]
    tw = NTuple{2,Float64}[(Float64(r[5]), Float64(r[6])) for r in rows]
    service = Float64[r[7] for r in rows]

    return make_instance(;
        name = name,
        xy = xy,
        demand = demand,
        tw = tw,
        service = service,
        cap = Float64(capacity),
        vehicles = vehicles,
    )
end

"""
    load_solomon(name) -> Instance

Carga `"C101"`, `"r101"`, etc. desde el directorio de instancias.
"""
function load_solomon(name::AbstractString)
    path = joinpath(solomon_dir(), lowercase(name) * ".txt")
    return parse_solomon(path)
end
