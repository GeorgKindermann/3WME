using TOML

if !@isdefined(SpeciesMeta)
    struct SpeciesMeta
        species::String
        source::String
    end

    function parse_meta(raw::Dict)
        m = get(raw, "meta", nothing)
        isnothing(m) && return SpeciesMeta("", "")
        return SpeciesMeta(string(get(m, "species", "")), string(get(m, "source", "")))
    end
end

# ==============================================================================
# 1. ALLOMETRIE-MODELLTYPEN (Multiple Dispatch)
# ==============================================================================

abstract type BiomassFormula end

struct ZeroBiomass       <: BiomassFormula end
struct ExpansionBiomass  <: BiomassFormula end
struct AllometricDB      <: BiomassFormula; p::NTuple{2, Float64}; end # c0 * d^c1
struct AllometricDH      <: BiomassFormula; p::NTuple{3, Float64}; end # c0 * d^c1 * h^c2
struct AlbrektsonBiomass <: BiomassFormula; p::NTuple{3, Float64}; end # exp(c0 * (1+d)^c1 * (h-hka)^c2)
struct CrownLogBiomass   <: BiomassFormula; p::NTuple{6, Float64}; end # exp(c0 + c1*ln(d) + c2*ln(h) + c3*ln(cr) + c4*h/d + c5*(1-cr))
struct WirthNeedles      <: BiomassFormula; p::NTuple{9, Float64}; end
struct WirthBranches     <: BiomassFormula; p::NTuple{7, Float64}; end
struct WirthDryBranches  <: BiomassFormula; p::NTuple{4, Float64}; end
struct WirthRoots        <: BiomassFormula; p::NTuple{7, Float64}; end

const BIOMASS_FORMULAS = Dict{String, Any}(
    "zero"           => _ -> ZeroBiomass(),
    "expansion"      => _ -> ExpansionBiomass(),
    "allometric_d"   => p -> AllometricDB(NTuple{2, Float64}(p)),
    "allometric"     => p -> AllometricDH(NTuple{3, Float64}(p)),
    "albrektson"     => p -> AlbrektsonBiomass(NTuple{3, Float64}(p)),
    "crown_log"      => p -> CrownLogBiomass(NTuple{6, Float64}(p)),
    "wirth_needles"  => p -> WirthNeedles(NTuple{9, Float64}(p)),
    "wirth_branches" => p -> WirthBranches(NTuple{7, Float64}(p)),
    "wirth_dry"      => p -> WirthDryBranches(NTuple{4, Float64}(p)),
    "wirth_roots"    => p -> WirthRoots(NTuple{7, Float64}(p)),
)

struct CompartmentModels
    default::Symbol
    models::Dict{Symbol, BiomassFormula}
end

struct BiomassSpecies
    code::Symbol
    meta::SpeciesMeta
    wood_density::Float64           # [kg dry mass / m³ fresh volume]
    bark_density::Float64           # [kg dry mass / m³ fresh volume]
    carbon_fraction::Float64        # [kg C / kg dry mass]
    crown_base::NTuple{3, Float64}  # Pretzsch (2002) [c0, c1, c2]
    root_expansion::NTuple{2, Float64} # [stem2coarse, leaf2fine]
    leaf::CompartmentModels
    branch::CompartmentModels
    branch_dry::CompartmentModels
    root::CompartmentModels
end
Base.broadcastable(s::BiomassSpecies) = Ref(s)

# ==============================================================================
# 2. TOML-PARSER MIT REKURSIVER `inherits`- UND KOMPARTIMENT-AUFLÖSUNG
# ==============================================================================

function _resolve_raw_species(code::Symbol, raw_all::Dict, visited::Set{Symbol} = Set{Symbol}())
    code in visited && error("Circular inheritance detected in biomass TOML for :$code")
    push!(visited, code)

    raw = get(raw_all, string(code), nothing)
    isnothing(raw) && error("Referenced biomass species :$code not found in TOML")

    if haskey(raw, "inherits")
        parent_code = Symbol(strip(string(raw["inherits"])))
        base = _resolve_raw_species(parent_code, raw_all, visited)
        merged = copy(base)
        for (k, v) in raw
            k == "inherits" && continue
            merged[k] = v
        end
        return merged
    end
    return copy(raw)
end

function _resolve_compartment(code::Symbol, comp_key::String, resolved::Dict, raw_all::Dict, visited::Set{Symbol} = Set{Symbol}())
    code in visited && error("Circular compartment reference for :$code -> '$comp_key'")
    push!(visited, code)

    val = get(resolved, comp_key, nothing)
    isnothing(val) && error("Missing compartment '$comp_key' for biomass species :$code")

    if val isa AbstractString
        target_code = Symbol(strip(val))
        target_raw = _resolve_raw_species(target_code, raw_all)
        return _resolve_compartment(target_code, comp_key, target_raw, raw_all, visited)
    end

    val isa Dict || error("Invalid '$comp_key' definition for :$code")
    models = Dict{Symbol, BiomassFormula}()
    for (m_name, m_def) in val
        m_name == "default" && continue
        m_def isa Dict || error("Invalid model '$m_name' under '$comp_key' for :$code")
        f_type = get(m_def, "type", "")
        ctor = get(BIOMASS_FORMULAS, f_type, nothing)
        isnothing(ctor) && error("Unknown biomass formula type '$f_type' in :$code.$comp_key.$m_name")
        p = Float64.(get(m_def, "p", Float64[]))
        models[Symbol(m_name)] = ctor(p)
    end

    isempty(models) && error("No models defined under '$comp_key' for :$code")
    def_sym = haskey(val, "default") ? Symbol(strip(string(val["default"]))) : first(keys(models))
    haskey(models, def_sym) || error("Default model :$def_sym not found under '$comp_key' for :$code")

    return CompartmentModels(def_sym, models)
end

function parse_biomass_species(code::Symbol, raw_all::Dict)
    res = _resolve_raw_species(code, raw_all)
    return BiomassSpecies(
        code,
        parse_meta(res),
        Float64(res["wood_density"]),
        Float64(res["bark_density"]),
        Float64(get(res, "carbon_fraction", 0.5)),
        NTuple{3, Float64}(res["crown_base"]),
        NTuple{2, Float64}(res["root_expansion"]),
        _resolve_compartment(code, "leaf", res, raw_all),
        _resolve_compartment(code, "branch", res, raw_all),
        _resolve_compartment(code, "branch_dry", res, raw_all),
        _resolve_compartment(code, "root", res, raw_all)
    )
end

function default_biomass_params_path()
    root = pkgdir(parentmodule(@__MODULE__))
    base = isnothing(root) ? joinpath(@__DIR__, "..") : root
    return joinpath(base, "data", "paramsBiomass.toml")
end

const BIOMASS_PARAMS = Dict{Symbol, BiomassSpecies}()

function initBiomassParams!(file::String = default_biomass_params_path())
    raw_all = TOML.parsefile(file)
    parsed = Dict{Symbol, BiomassSpecies}(
        Symbol(k) => parse_biomass_species(Symbol(k), raw_all) for k in keys(raw_all)
    )
    return merge!(empty!(BIOMASS_PARAMS), parsed)
end

"""
    get_biomass_species(code::Union{Symbol, AbstractString}) -> BiomassSpecies

Returns the `BiomassSpecies` record (densities, carbon fraction, crown base parameters,
and selectable compartment allometries) for the given species code.
"""
function get_biomass_species(code::Symbol; params = BIOMASS_PARAMS)
    params === BIOMASS_PARAMS && isempty(params) && initBiomassParams!()
    haskey(params, code) || error("Unknown biomass species :$code. Available: $(join(sort!(collect(keys(params))), ", "))")
    return params[code]
end

get_biomass_species(code::AbstractString; params = BIOMASS_PARAMS) =
    get_biomass_species(Symbol(strip(code)); params)

"""
    list_biomass_species(; io::IO = stdout)

Prints a formatted table of all available biomass species, wood/bark densities [kg/m³],
and carbon fractions.
"""
function list_biomass_species(; params = BIOMASS_PARAMS, io::IO = stdout)
    params === BIOMASS_PARAMS && isempty(params) && initBiomassParams!()
    codes = sort!(collect(keys(params)))
    w_code = max(4, maximum(length(string(c)) for c in codes; init=4))
    w_spec = max(7, maximum(length(params[c].meta.species) for c in codes; init=7))
    println(io, rpad("Code", w_code), " | ", rpad("Species", w_spec), " | ρ_wood | ρ_bark | C-frac")
    println(io, "-"^(w_code + w_spec + 34))
    for c in codes
        sp = params[c]
        println(io, rpad(string(c), w_code), " | ", rpad(sp.meta.species, w_spec), " | ",
                rpad(sp.wood_density, 6), " | ", rpad(sp.bark_density, 6), " | ", sp.carbon_fraction)
    end
end

# ==============================================================================
# 3. KRONENANSATZHÖHE & FORMEL-AUSWERTUNG (Multiple Dispatch)
# ==============================================================================

# Kronenansatzhöhe [m] nach Pretzsch (2002)
"""
    crown_base_height(sp::BiomassSpecies, h::Real, d::Real) -> Float64

Estimates height to crown base [m] from total height `h` [m] and DBH `d` [cm] (Pretzsch 2002).
"""
function crown_base_height(sp::BiomassSpecies, h::Real, d::Real)
    (h <= 0.0 || d <= 0.0) && return 0.0
    c0, c1, c2 = sp.crown_base
    return Float64(h) * (1.0 - exp(c0 + c1 * (h / d) + c2 * d))
end

# Auswertung der einzelnen Biomasse-Formeltypen [kg Trockenmasse / Baum]
eval_biomass(::ZeroBiomass, d, h, age, cl, stem_bm, leaf_bm, exp_factors) = 0.0

function eval_biomass(::ExpansionBiomass, d, h, age, cl, stem_bm, leaf_bm, exp_factors)
    # Grobwurzeln (stem2coarse * Schaftbiomasse) + Feinwurzeln (leaf2fine * Blattbiomasse)
    return exp_factors[1] * stem_bm + exp_factors[2] * leaf_bm
end

eval_biomass(f::AllometricDB, d, h, age, cl, stem_bm, leaf_bm, exp_factors) =
    d > 0.0 ? f.p[1] * d^f.p[2] : 0.0

eval_biomass(f::AllometricDH, d, h, age, cl, stem_bm, leaf_bm, exp_factors) =
    (d > 0.0 && h > 0.0) ? f.p[1] * d^f.p[2] * h^f.p[3] : 0.0

function eval_biomass(f::AlbrektsonBiomass, d, h, age, cl, stem_bm, leaf_bm, exp_factors)
    (d <= 0.0 || cl <= 0.0) && return 0.0
    return exp(f.p[1] * (1.0 + d)^f.p[2] * cl^f.p[3])
end

function eval_biomass(f::CrownLogBiomass, d, h, age, cl, stem_bm, leaf_bm, exp_factors)
    (d <= 0.0 || h <= 0.0) && return 0.0
    cr = clamp(cl / h, 1e-4, 1.0)
    c0, c1, c2, c3, c4, c5 = f.p
    return exp(c0 + c1 * log(d) + c2 * log(h) + c3 * log(cr) + c4 * (h / d) + c5 * (1.0 - cr))
end

function eval_biomass(f::WirthNeedles, d, h, age, cl, stem_bm, leaf_bm, exp_factors)
    (d <= 0.0 || h <= 0.0 || age <= 0.0 || cl <= 0.0) && return 0.0
    cf1, cf2, b0, b1, b2, b3, b4, b5, b6 = f.p
    return cf1 * cf2 * exp(b0 + b1 * log(d) + b2 * log(d)^2 + b3 * log(h) + b4 * log(h)^2 + b5 * log(age) + b6 * log(cl))
end

function eval_biomass(f::WirthBranches, d, h, age, cl, stem_bm, leaf_bm, exp_factors)
    (d <= 0.0 || h <= 0.0 || cl <= 0.0) && return 0.0
    cf1, cf2, b0, b1, b2, b3, b4 = f.p
    return cf1 * cf2 * exp(b0 + b1 * log(d) + b2 * log(h) + b3 * log(h)^2 + b4 * log(cl))
end

function eval_biomass(f::WirthDryBranches, d, h, age, cl, stem_bm, leaf_bm, exp_factors)
    d <= 0.0 && return 0.0
    cf1, cf2, b0, b1 = f.p
    return cf1 * cf2 * exp(b0 + b1 * log(d))
end

function eval_biomass(f::WirthRoots, d, h, age, cl, stem_bm, leaf_bm, exp_factors)
    (d <= 0.0 || age <= 0.0 || cl <= 0.0) && return 0.0
    cf1, cf2, b0, b1, b2, b3, b4 = f.p
    return cf1 * cf2 * exp(b0 + b1 * log(d) + b2 * log(d)^2 + b3 * log(age) + b4 * log(cl))
end

# Hilfsfunktion zum Auswählen des Teilmodells (Default oder benannte Alternative)
function _get_formula(cm::CompartmentModels, model::Union{Symbol, Nothing})
    key = isnothing(model) ? cm.default : model
    haskey(cm.models, key) || error("Unknown submodel :$key. Available: $(join(sort!(collect(keys(cm.models))), ", "))")
    return cm.models[key]
end

# ==============================================================================
# 4. EINZELBAUM-BIOMASSE & KOHLENSTOFF [kg / Baum]
# ==============================================================================

"""
    TreeBiomass(stem, bark, leaf, branch, branch_dry, root)

Container storing dry mass or carbon stocks across tree compartments:
`stem`, `bark`, `leaf`, `branch`, `branch_dry`, and `root`.
"""
struct TreeBiomass
    stem::Float64        # Schaftholz ohne Rinde [kg]
    bark::Float64        # Rinde [kg]
    leaf::Float64        # Nadeln / Blätter [kg]
    branch::Float64      # Lebende Äste [kg]
    branch_dry::Float64  # Totäste [kg]
    root::Float64        # Wurzeln [kg]
end

"""
    total_biomass(b::TreeBiomass) -> Float64

Returns total biomass (sum of aboveground and belowground compartments).
"""
total_biomass(b::TreeBiomass)       = b.stem + b.bark + b.leaf + b.branch + b.branch_dry + b.root

"""
    aboveground_biomass(b::TreeBiomass) -> Float64

Returns total aboveground biomass (`stem + bark + leaf + branch + branch_dry`).
"""
aboveground_biomass(b::TreeBiomass) = b.stem + b.bark + b.leaf + b.branch + b.branch_dry

# Umrechnung in Kohlenstoff [kg C] (alle Kompartimente als NamedTuple oder Gesamt-C)
"""
    carbon(b::TreeBiomass, sp::BiomassSpecies) -> TreeBiomass

Converts dry biomass compartments into carbon mass using the species `carbon_fraction`.
"""
function carbon(b::TreeBiomass, sp::BiomassSpecies)
    cf = sp.carbon_fraction
    return TreeBiomass(b.stem * cf, b.bark * cf, b.leaf * cf, b.branch * cf, b.branch_dry * cf, b.root * cf)
end

"""
    total_carbon(b::TreeBiomass, sp::BiomassSpecies) -> Float64

Returns total carbon mass across all compartments.
"""
total_carbon(b::TreeBiomass, sp::BiomassSpecies) = total_biomass(b) * sp.carbon_fraction

# 1. Hauptmethode aus BHD d [cm], Höhe h [m], Alter age [Jahre] und Holz-/Rindenvolumen [m³]
"""
    tree_biomass(sp::BiomassSpecies, d::Real, h::Real; age = 50.0, v_wood = 0.0, v_bark = 0.0,
                 leaf_model = nothing, branch_model = nothing, branch_dry_model = nothing, root_model = nothing) -> TreeBiomass
    tree_biomass(sp::BiomassSpecies, tp::TaperProfile; age = 50.0, kwargs...) -> TreeBiomass

Calculates single-tree compartment dry biomass [kg] using either the species default
allometric equations or explicitly selected submodels (e.g. `:wirth2004`, `:eckmuellner2006`, `:wutzler2008`).
"""
function tree_biomass(sp::BiomassSpecies, d::Real, h::Real;
                      age::Real = 50.0,
                      v_wood::Real = 0.0,
                      v_bark::Real = 0.0,
                      h_cb::Union{Real, Nothing} = nothing,
                      leaf_model::Union{Symbol, Nothing} = nothing,
                      branch_model::Union{Symbol, Nothing} = nothing,
                      branch_dry_model::Union{Symbol, Nothing} = nothing,
                      root_model::Union{Symbol, Nothing} = nothing)

    d_f   = Float64(d)
    h_f   = Float64(h)
    age_f = Float64(age)
    cb_f  = isnothing(h_cb) ? crown_base_height(sp, h_f, d_f) : Float64(h_cb)
    cl_f  = max(0.0, h_f - cb_f)

    m_stem = Float64(v_wood) * sp.wood_density
    m_bark = Float64(v_bark) * sp.bark_density

    f_leaf = _get_formula(sp.leaf, leaf_model)
    f_br   = _get_formula(sp.branch, branch_model)
    f_brd  = _get_formula(sp.branch_dry, branch_dry_model)
    f_root = _get_formula(sp.root, root_model)

    m_leaf = eval_biomass(f_leaf, d_f, h_f, age_f, cl_f, m_stem, 0.0, sp.root_expansion)
    m_br   = eval_biomass(f_br,   d_f, h_f, age_f, cl_f, m_stem, m_leaf, sp.root_expansion)
    m_brd  = eval_biomass(f_brd,  d_f, h_f, age_f, cl_f, m_stem, m_leaf, sp.root_expansion)
    m_root = eval_biomass(f_root, d_f, h_f, age_f, cl_f, m_stem, m_leaf, sp.root_expansion)

    return TreeBiomass(m_stem, m_bark, m_leaf, m_br, m_brd, m_root)
end

# 2. Direkte Kopplung an TaperProfile (berechnet Holz- und Rindenvolumen sowie BHD automatisch!)
function tree_biomass(sp::BiomassSpecies, tp::TaperProfile; age::Real = 50.0, kwargs...)
    v_tot  = segment_volume(tp, 0.0, tp.H; bark = true)
    v_wood = isnothing(tp.bark) ? v_tot : segment_volume(tp, 0.0, tp.H; bark = false)
    v_bark = max(0.0, v_tot - v_wood)
    dbh    = dr_to_dbh(tp.dr, tp.H)
    return tree_biomass(sp, dbh, tp.H; age = age, v_wood = v_wood, v_bark = v_bark, kwargs...)
end

# ==============================================================================
# 5. BESTANDES-BIOMASSE & KOHLENSTOFF PRO HEKTAR [kg/ha bzw. t/ha]
# ==============================================================================

# Skaliert Einzelbaum-Biomasse mit der Stammzahl N [Bäume/ha] (scale = 1.0 -> kg/ha, scale = 0.001 -> t/ha)
"""
    stand_biomass(b::TreeBiomass, N::Real; scale = 1.0) -> TreeBiomass
    stand_biomass(sp::BiomassSpecies, tp::TaperProfile, V_ob::Real; age = 50.0, scale = 1.0, kwargs...) -> TreeBiomass

Scales single-tree compartment biomass to stand level [kg/ha] (or [t/ha] with `scale = 0.001`).
"""
function stand_biomass(b::TreeBiomass, N::Real; scale::Real = 1.0)
    f = Float64(N) * Float64(scale)
    return TreeBiomass(b.stem * f, b.bark * f, b.leaf * f, b.branch * f, b.branch_dry * f, b.root * f)
end

# Direkt aus Bestandesvorrat V_ob [m³/ha], TaperProfile und BiomassSpecies
function stand_biomass(sp::BiomassSpecies, tp::TaperProfile, V_ob::Real; age::Real = 50.0, scale::Real = 1.0, kwargs...)
    N = stem_density(V_ob, tp; bark = true)
    b_tree = tree_biomass(sp, tp; age = age, kwargs...)
    return stand_biomass(b_tree, N; scale = scale)
end

"""
    stand_carbon(b::TreeBiomass, sp::BiomassSpecies, N::Real; scale = 1.0) -> TreeBiomass
    stand_carbon(sp::BiomassSpecies, tp::TaperProfile, V_ob::Real; age = 50.0, scale = 1.0, kwargs...) -> TreeBiomass

Calculates stand-level compartment carbon stocks [kg C/ha] (or [t C/ha] with `scale = 0.001`).
"""
stand_carbon(b::TreeBiomass, sp::BiomassSpecies, N::Real; scale::Real = 1.0) =
    carbon(stand_biomass(b, N; scale = scale), sp)

stand_carbon(sp::BiomassSpecies, tp::TaperProfile, V_ob::Real; age::Real = 50.0, scale::Real = 1.0, kwargs...) =
    carbon(stand_biomass(sp, tp, V_ob; age = age, scale = scale, kwargs...), sp)

tree_biomass(code::Union{Symbol, AbstractString}, args...; params = BIOMASS_PARAMS, kwargs...) =
    tree_biomass(get_biomass_species(code; params), args...; kwargs...)

stand_biomass(code::Union{Symbol, AbstractString}, args...; params = BIOMASS_PARAMS, kwargs...) =
    stand_biomass(get_biomass_species(code; params), args...; kwargs...)
