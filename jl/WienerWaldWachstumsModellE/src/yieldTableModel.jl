using TOML, Roots

abstract type HeightModel end
struct LevakovicP3    <: HeightModel; p::NTuple{4, Float64}; end
struct LevakovicP2    <: HeightModel; p::NTuple{4, Float64}; end
struct LevakovicConst <: HeightModel; p::NTuple{3, Float64}; end

const H_MODELS = Dict{String, Any}(
    "p3"    => LevakovicP3,
    "p2"    => LevakovicP2,
    "const" => LevakovicConst
)

abstract type RatioModel end
struct HyperbolicRatio <: RatioModel; p::NTuple{2, Float64}; end
struct LogitRatio      <: RatioModel; p::NTuple{2, Float64}; end
struct WeibullRatio    <: RatioModel; p::NTuple{3, Float64}; end
struct CloglogRatio    <: RatioModel; p::NTuple{2, Float64}; end
struct ExpRatio        <: RatioModel; p::NTuple{2, Float64}; end

const RATIO_MODELS = Dict{String, Any}(
    "none"       => Returns(nothing),
    "hyperbolic" => HyperbolicRatio,
    "logit"      => LogitRatio,
    "weibull"    => WeibullRatio,
    "cloglog"    => CloglogRatio,
    "exp"        => ExpRatio
)

struct SpeciesMeta
    species::String
    source::String
end

struct TreeSpecies{H <: Union{HeightModel, Nothing}, R <: Union{RatioModel, Nothing}}
    code::Symbol
    meta::SpeciesMeta
    h100::H
    h_ratio::R
    gwl::Union{NTuple{2, Float64}, Nothing}
    vol::Union{NTuple{2, Float64}, Nothing}
    dbh::Union{NTuple{3, Float64}, Nothing}
end
Base.broadcastable(s::TreeSpecies) = Ref(s)

function parse_meta(raw::Dict)
    m = get(raw, "meta", nothing)
    isnothing(m) && return SpeciesMeta("", "")
    return SpeciesMeta(
        string(get(m, "species", "")),
        string(get(m, "source", ""))
    )
end

# Optionales NTuple: gibt `nothing` zurück, wenn der Schlüssel im TOML fehlt
function parse_ntuple(code::Symbol, key::String, subdict::Dict, ::Val{N}) where N
    haskey(subdict, "p") || error("Fehlender Schlüssel 'p' unter '$key' bei $code")
    v = subdict["p"]
    length(v) == N || error("Bei $code unter '$key' werden $N Parameter erwartet, gefunden: $(length(v))")
    return NTuple{N, Float64}(v)
end
parse_ntuple(::Symbol, ::String, ::Nothing, ::Val) = nothing

# Generischer Modell-Parser (gibt `nothing` zurück, wenn subdict == nothing)
function parse_model(code::Symbol, key::String, subdict::Dict, models::Dict)
    haskey(subdict, "type") || error("Fehlender Schlüssel 'type' unter '$key' bei $code")
    m_type = subdict["type"]
    ctor = get(models, m_type, nothing)
    isnothing(ctor) && error("Unbekannter $key-Typ '$m_type' bei $code")

    p = Tuple(Float64.(get(subdict, "p", Float64[])))
    try
        return ctor(p)
    catch e
        e isa MethodError && error("Falsche Parameteranzahl ($(length(p))) für $key-Typ '$m_type' bei $code")
        rethrow()
    end
end
parse_model(::Symbol, ::String, ::Nothing, ::Dict) = nothing

function parse_species(code::Symbol, raw::Dict)
    return TreeSpecies(
        code,
        parse_meta(raw),
        parse_model(code,  "h",     get(raw, "h",     nothing), H_MODELS),
        parse_model(code,  "hm",    get(raw, "hm",    nothing), RATIO_MODELS),
        parse_ntuple(code, "gwl",   get(raw, "gwl",   nothing), Val(2)),
        parse_ntuple(code, "stock", get(raw, "stock", nothing), Val(2)),
        parse_ntuple(code, "d",     get(raw, "d",     nothing), Val(3))
    )
end

load_species(code::Symbol, file::String = default_params_path()) =
    parse_species(code, TOML.parsefile(file)[string(code)])

function load_all_species(file::String = default_params_path())
    raw_all = TOML.parsefile(file)
    return Dict{Symbol, TreeSpecies}(Symbol(k) => parse_species(Symbol(k), v) for (k, v) in raw_all)
end

#default_params_path()  = joinpath(@__DIR__, "..", "data", "paramsYieldTableMode.toml")
#default_params_path() = joinpath(pkgdir(parentmodule(@__MODULE__)), "data", "paramsYieldTableMode.toml")
function default_params_path()
  root = pkgdir(parentmodule(@__MODULE__))
  base = isnothing(root) ? joinpath(@__DIR__, "..") : root
  return joinpath(base, "data", "paramsYieldTableMode.toml")
end

const PARAMS = Dict{Symbol, TreeSpecies}()

function initParamsYieldTableModel!(file::String = default_params_path())
    merge!(empty!(PARAMS), load_all_species(file))
end

const PARAMS_LOCK = ReentrantLock()

function ensure_params!()
    isempty(PARAMS) || return
    lock(PARAMS_LOCK) do
        isempty(PARAMS) && initParamsYieldTableModel!()
    end
end

# 1. Zentrale Funktion für das gesamte Dictionary (nur hier steht ensure_params!)
function get_params(params = PARAMS)
    params === PARAMS && ensure_params!()
    return params
end

# 2. Baut direkt auf get_params auf
"""
    get_species(code::Union{Symbol, AbstractString}) -> TreeSpecies

Returns the `TreeSpecies` parameter record for the given species code (e.g. `:PiAb` or `"PiAb"`).
"""
function get_species(code::Symbol; params = PARAMS)
    p = get_params(params)
    haskey(p, code) || error("Unbekannte Baumart :$code. Verfügbar: $(join(sort!(collect(keys(p))), ", "))")
    return p[code]
end

get_species(code::AbstractString; params = PARAMS) =
    get_species(Symbol(strip(code)); params)


# --- Oberhöhe & Zuwachs (ageScale jetzt einheitlich 100.0!) ---
hAddP1(SI, p2, p3, p4; tRef = 100.0, ageScale = 100.0) =
    (SI / (1.0 + p2 * (tRef / ageScale)^p3)^p4, p2, p3, p4)

hGetCoef(m::LevakovicP3, SI; kwargs...)    = hAddP1(SI, m.p[1], m.p[2] * SI^m.p[3], m.p[4]; kwargs...)
hGetCoef(m::LevakovicP2, SI; kwargs...)    = hAddP1(SI, m.p[1] * SI^m.p[2], m.p[3], m.p[4]; kwargs...)
hGetCoef(m::LevakovicConst, SI; kwargs...) = hAddP1(SI, m.p[1], m.p[2], m.p[3]; kwargs...)
hGetCoef(::Nothing, SI; kwargs...) = error("Keine Höhenparameter ('h') für diese Baumart definiert")

heightAtAge(c::NTuple{4}, age; ageScale = 100.0) = c[1] * (1.0 + c[2] * (age / ageScale)^c[3])^c[4]

function ageAtHeight(c::NTuple{4}, height; ageScale = 100.0)
    c0, c1, c2, c3 = c
    if c3 >= 0 || height < c0
        return (((height / c0)^(1.0 / c3) - 1.0) / c1)^(1.0 / c2) * ageScale
    else
        return Inf
    end
end

vAtHeight(c::NTuple{2}, height) = c[1] * height^c[2]

uDgzMax(ch::NTuple{4}, cv::NTuple{2}; ageScale = 100.0) =
    (1.0 / (ch[2] * (ch[3] * ch[4] * cv[2] - 1.0)))^(1.0 / ch[3]) * ageScale

tLfzMax(ch::NTuple{4}, cv::NTuple{2}; ageScale = 100.0) =
    ((1.0 - ch[3]) / (ch[2] * (ch[3] * ch[4] * cv[2] - 1.0)))^(1.0 / ch[3]) * ageScale

# --- Mittelhöhen-Verhältnis (alle 5 Modelltypen + Fallback) ---
calc_h_avg(h100::Real, m::HyperbolicRatio) = h100 * (1.0 - m.p[1] / (1.0 + m.p[2] * h100))
calc_h_avg(h100::Real, m::LogitRatio)      = h100 / (1.0 + exp(-(m.p[1] + m.p[2] * h100)))
calc_h_avg(h100::Real, m::WeibullRatio)    = h100 * (1.0 - (1.0 - m.p[1]) * exp(-m.p[2] * h100^m.p[3]))
calc_h_avg(h100::Real, m::CloglogRatio)    = h100 * (1.0 - exp(-exp(m.p[1] + m.p[2] * h100)))
calc_h_avg(h100::Real, m::ExpRatio)        = h100 * (1.0 - m.p[1] * exp(-m.p[2] * h100))
calc_h_avg(h100::Real, ::Nothing) = float(h100)

# --- BHD & Simulation ---
calc_dbh(age::Real, si::Real, p::NTuple{3}) = max(0.0, p[1] * age^p[2] * si^p[3] - 1.3)
calc_dbh(::Real, ::Real, ::Nothing)         = NaN

calc_dr(age::Real, si::Real, p::NTuple{3}) = max(0.0, p[1] * age^p[2] * si^p[3])
calc_dr(::Real, ::Real, ::Nothing)         = NaN

"""
    SiteSpec(sp::TreeSpecies, si::Real; tRef = 100.0, ageScale = 100.0)
    SiteSpec(code::Union{Symbol, AbstractString}, si::Real; kwargs...)

Precomputes site-specific growth parameters for a given tree species and site index `si`
(dominant height [m] at reference age `tRef`, default `100.0` years).

Passing a pre-loaded `TreeSpecies` (`sp = get_species(:PiAb)`) avoids dictionary lookups
and dynamic dispatch inside simulation loops.
"""
struct SiteSpec{R <: Union{RatioModel, Nothing}} <: AbstractGrowthModel
    code::Symbol
    si::Float64
    h_coef::NTuple{4, Float64}
    h_ratio::R
    gwl::Union{NTuple{2, Float64}, Nothing}
    vol::Union{NTuple{2, Float64}, Nothing}
    dbh_coef::Union{NTuple{2, Float64}, Nothing}
end

# Ermöglicht Broadcasting wie heightAtAge.(site, 10:10:100) ohne Ref()
Base.broadcastable(s::SiteSpec) = Ref(s)

# 1. Konstruktor direkt aus TreeSpecies (ohne Dict-Lookup)
function SiteSpec(sp::TreeSpecies, si::Real; kwargs...)
    si_f = Float64(si)
    h_c = hGetCoef(sp.h100, si_f; kwargs...)
    dbh_c = isnothing(sp.dbh) ? nothing : (sp.dbh[1] * si_f^sp.dbh[3], sp.dbh[2])
    return SiteSpec(sp.code, si_f, h_c, sp.h_ratio, sp.gwl, sp.vol, dbh_c)
end

# 2. Komfort-Wrapper für den einmaligen Einstieg per Symbol
SiteSpec(code::Union{Symbol, AbstractString}, si::Real; params = PARAMS, kwargs...) =
    SiteSpec(get_species(code; params), si; kwargs...)

"""
    heightAtAge(s::SiteSpec, age::Real; ageScale = 100.0) -> Float64

Calculates dominant stand height (`h100`) [m] at a given stand `age` [years].
"""
heightAtAge(s::SiteSpec, age::Real; ageScale = 100.0) = 
    heightAtAge(s.h_coef, age; ageScale)

"""
    ageAtHeight(s::SiteSpec, height::Real; ageScale = 100.0) -> Float64

Inverts the dominant height curve to return the stand age [years] at a given dominant `height` [m].
"""
ageAtHeight(s::SiteSpec, height::Real; ageScale = 100.0) = 
    ageAtHeight(s.h_coef, height; ageScale)

"""
    gwlAtHeight(s::SiteSpec, height::Real) -> Float64

Calculates total volume yield (`GWL`) [m³/ha] as a function of dominant stand `height` [m].
"""
gwlAtHeight(s::SiteSpec, height::Real) = vAtHeight(s.gwl, height)
"""
    volAtHeight(s::SiteSpec, height::Real) -> Float64

Calculates standing merchantable/stem volume [m³/ha] as a function of dominant stand `height` [m].
"""
volAtHeight(s::SiteSpec, height::Real) = vAtHeight(s.vol, height)

uDgzMax(s::SiteSpec; ageScale = 100.0) = uDgzMax(s.h_coef, s.gwl; ageScale)
tLfzMax(s::SiteSpec; ageScale = 100.0) = tLfzMax(s.h_coef, s.gwl; ageScale)

"""
    calc_h_avg(s::SiteSpec, h100::Real) -> Float64

Calculates mean stand height (`hm`) [m] from dominant height `h100` [m].
"""
calc_h_avg(s::SiteSpec, h100::Real) = calc_h_avg(h100, s.h_ratio)

"""
    calc_dbh(s::SiteSpec, age::Real) -> Float64

Calculates mean diameter at breast height (`DBH`) [cm] at a given stand `age` [years].
"""
calc_dbh(s::SiteSpec, age::Real) = 
    isnothing(s.dbh_coef) ? NaN : max(0.0, s.dbh_coef[1] * age^s.dbh_coef[2] - 1.3)

"""
    calc_dr(s::SiteSpec, age::Real) -> Float64

Calculates the continuous reference diameter (`d_r`) [cm] at a given stand `age` [years].
"""
calc_dr(s::SiteSpec, age::Real) =
    isnothing(s.dbh_coef) ? NaN : max(0.0, s.dbh_coef[1] * age^s.dbh_coef[2])

vAtHeight(::Nothing, height) = NaN

"""
    uDgzMax(s::SiteSpec; ageScale = 100.0) -> Float64

Returns the rotation age [years] that maximizes mean annual volume increment (`dGz`).
"""
uDgzMax(ch::NTuple{4}, ::Nothing; ageScale = 100.0) = NaN

"""
    tLfzMax(s::SiteSpec; ageScale = 100.0) -> Float64

Returns the stand age [years] at which current annual volume increment (`lFz`) peaks.
"""
tLfzMax(ch::NTuple{4}, ::Nothing; ageScale = 100.0) = NaN


# 1. Analytische Lösung für LevakovicConst
function siteIndex(m::LevakovicConst, age::Real, height::Real; tRef = 100.0, ageScale = 100.0)
    p2, p3, p4 = m.p
    num = 1.0 + p2 * (tRef / ageScale)^p3
    den = 1.0 + p2 * (age / ageScale)^p3
    return Float64(height) * (num / den)^p4
end

# 2. Numerische Lösung mit Roots.jl
function siteIndex(m::Union{LevakovicP2, LevakovicP3}, age::Real, height::Real; 
                   tRef = 100.0, ageScale = 100.0, bracket = (1.0, 80.0))
    age == tRef && return Float64(height)
    
    f(si) = heightAtAge(hGetCoef(m, si; tRef, ageScale), age; ageScale) - height
    return find_zero(f, bracket)
end

# 3. Wrapper für Baumarten-Code & Fehlerbehandlung
siteIndex(::Nothing, age::Real, height::Real; kwargs...) = 
    error("Keine Höhenparameter ('h') für diese Baumart definiert")

siteIndex(sp::TreeSpecies, age::Real, height::Real; kwargs...) =
    siteIndex(sp.h100, age, height; kwargs...)

"""
    siteIndex(sp::TreeSpecies, age::Real, height::Real; tRef = 100.0, ageScale = 100.0) -> Float64
    siteIndex(code::Union{Symbol, AbstractString}, age::Real, height::Real; kwargs...) -> Float64

Determines the site index (dominant height [m] at reference age `tRef`) from an observed
stand `age` [years] and dominant `height` [m].
"""
siteIndex(code::Union{Symbol, AbstractString}, age::Real, height::Real; params = PARAMS, kwargs...) =
    siteIndex(get_species(code; params), age, height; kwargs...)


# Tabellarische Übersicht aller geladenen Baumarten für den Anwender
"""
    list_species(; io::IO = stdout)

Prints a formatted table of all available yield table species codes, scientific names, and data sources.
"""
function list_species(; params = PARAMS, io::IO = stdout)
    p = get_params(params)
    
    codes = sort!(collect(keys(p)))
    w_code = max(4, maximum(length(string(c)) for c in codes; init=4))
    w_spec = max(7, maximum(length(p[c].meta.species) for c in codes; init=7))
    
    println(io, rpad("Code", w_code), " | ", rpad("Baumart", w_spec), " | Datenquelle")
    println(io, "-"^(w_code + w_spec + 20))
    for c in codes
        sp = p[c]
        println(io, rpad(string(c), w_code), " | ", rpad(sp.meta.species, w_spec), " | ", sp.meta.source)
    end
end
