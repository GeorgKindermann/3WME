using TOML, LinearAlgebra, StaticArrays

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
# 1. MATRIX-OPTIMIERTER YASSO20-PARAMETERSATZ (YassoTheta)
# ==============================================================================

struct YassoTheta
    alpha::SVector{4, Float64}           # Abbauraten A, W, E, N (negativ)
    alpha_h::Float64                     # Abbaurate Humus H (negativ)
    transfer::SMatrix{4, 4, Float64, 16} # Spaltenweise Transfermatrix zwischen A, W, E, N
    humus_flow::Float64                  # Massenfluss AWEN -> H (theta[31])
    t_awen::NTuple{2, Float64}           # Temperaturparameter A, W, E (theta[22], theta[23])
    t_n::NTuple{2, Float64}              # Temperaturparameter N (theta[24], theta[25])
    t_h::NTuple{2, Float64}              # Temperaturparameter H (theta[26], theta[27])
    p_rates::NTuple{3, Float64}          # Niederschlagsparameter (theta[28], theta[29], theta[30])
    size_p::NTuple{3, Float64}           # Durchmesserabhängigkeit (theta[33], theta[34], theta[35]<0)
end

function YassoTheta(raw_theta::AbstractVector{<:Real})
    @assert length(raw_theta) == 35 "YassoTheta expects exactly 35 parameters, got $(length(raw_theta))"
    t = Float64.(raw_theta)

    alpha   = SVector{4, Float64}(-abs(t[1]), -abs(t[2]), -abs(t[3]), -abs(t[4]))
    alpha_h = -abs(t[32])

    # Transfermatrix direkt in Spalten-Reihenfolge aufbauen (Diagonale = 0, Nebendiagonale = theta[5:20])
    T_mat = MMatrix{4, 4, Float64, 16}(zeros(4, 4))
    idx = 5
    for i in 1:4, j in 1:4
        if i != j
            T_mat[i, j] = t[idx]
            idx += 1
        end
    end

    return YassoTheta(
        alpha,
        alpha_h,
        SMatrix{4, 4, Float64, 16}(T_mat),
        t[31],
        (t[22], t[23]),
        (t[24], t[25]),
        (t[26], t[27]),
        (t[28], t[29], t[30]),
        (t[33], t[34], -abs(t[35]))
    )
end

# ==============================================================================
# 2. BAUMARTEN-DATENSTRUKTUR FÜR STREUFALL & AWEN (SoilSpecies)
# ==============================================================================

struct LitterTurnover
    leaf::Float64
    branch::Float64
    stem::Float64
    coarse_root::Float64
    fine_root::Float64
    seed::Float64
    bark::Float64
end

struct SoilSpecies
    code::Symbol
    meta::SpeciesMeta
    turnover::LitterTurnover
    # 4x6 AWEN-Matrix: Zeilen = (A, W, E, N), Spalten = (stem, bark, leaf, branch, branch_dry, root)
    awen::SMatrix{4, 6, Float64, 24}
    awen_fineroot::SVector{4, Float64}
end
Base.broadcastable(s::SoilSpecies) = Ref(s)

# Normiert einen 4er-AWEN-Vektor exakt auf Summe = 1.0
function _norm_awen(v::AbstractVector{<:Real})
    @assert length(v) == 4 "AWEN vector must have 4 elements"
    s = Float64(sum(v))
    s <= 0.0 && error("AWEN sum must be > 0")
    return SVector{4, Float64}(v[1] / s, v[2] / s, v[3] / s, v[4] / s)
end

function _resolve_raw_soil(code::Symbol, raw_all::Dict, visited::Set{Symbol} = Set{Symbol}())
    code in visited && error("Circular inheritance detected in soil TOML for :$code")
    push!(visited, code)

    raw = get(raw_all, string(code), nothing)
    isnothing(raw) && error("Referenced soil species :$code not found in TOML")

    if haskey(raw, "inherits")
        parent_code = Symbol(strip(string(raw["inherits"])))
        base = _resolve_raw_soil(parent_code, raw_all, visited)
        merged = copy(base)
        for (k, v) in raw
            k == "inherits" && continue
            merged[k] = v
        end
        return merged
    end
    return copy(raw)
end

function _resolve_awen_vec(code::Symbol, key::String, resolved::Dict, raw_all::Dict, visited::Set{Symbol} = Set{Symbol}())
    code in visited && error("Circular AWEN reference for :$code -> '$key'")
    push!(visited, code)

    val = get(resolved, key, nothing)
    isnothing(val) && error("Missing '$key' for soil species :$code")

    if val isa AbstractString
        target_code = Symbol(strip(val))
        target_raw  = _resolve_raw_soil(target_code, raw_all)
        return _resolve_awen_vec(target_code, key, target_raw, raw_all, visited)
    end
    return _norm_awen(val)
end

function parse_soil_species(code::Symbol, raw_all::Dict)
    res = _resolve_raw_soil(code, raw_all)
    to_dict = res["turnover"]
    to = LitterTurnover(
        Float64(to_dict["leaf"]),
        Float64(to_dict["branch"]),
        Float64(to_dict["stem"]),
        Float64(to_dict["coarse_root"]),
        Float64(to_dict["fine_root"]),
        Float64(to_dict["seed"]),
        Float64(to_dict["bark"])
    )

    a_leaf = _resolve_awen_vec(code, "awen_leaf", res, raw_all)
    a_br   = _resolve_awen_vec(code, "awen_branch", res, raw_all)
    a_st   = _resolve_awen_vec(code, "awen_stem", res, raw_all)
    a_fr   = _resolve_awen_vec(code, "awen_fineroot", res, raw_all)

    # Spalten: 1=stem, 2=bark, 3=leaf, 4=branch, 5=branch_dry, 6=root (Grobwurzeln wie stem)
    awen_mat = hcat(a_st, a_st, a_leaf, a_br, a_br, a_st)

    return SoilSpecies(code, parse_meta(res), to, awen_mat, a_fr)
end

# ==============================================================================
# 3. LAZY-LOADING FÜR SOIL_PARAMS & YASSO_THETAS
# ==============================================================================

function default_soil_params_path()
    root = pkgdir(parentmodule(@__MODULE__))
    base = isnothing(root) ? joinpath(@__DIR__, "..") : root
    return joinpath(base, "data", "paramsSoil.toml")
end

const SOIL_PARAMS  = Dict{Symbol, SoilSpecies}()
const YASSO_THETAS = Dict{Symbol, YassoTheta}()
const DEFAULT_THETA_KEY = Ref{Symbol}(:yasso20)

function initSoilParams!(file::String = default_soil_params_path())
    raw_all = TOML.parsefile(file)

    # 1. Globale Theta-Sets einlesen
    empty!(YASSO_THETAS)
    if haskey(raw_all, "theta")
        t_dict = raw_all["theta"]
        for (k, v) in t_dict
            k == "default" && continue
            YASSO_THETAS[Symbol(k)] = YassoTheta(v)
        end
        if haskey(t_dict, "default")
            DEFAULT_THETA_KEY[] = Symbol(strip(string(t_dict["default"])))
        end
    end

    # 2. Baumarten einlesen (Schlüssel "theta" überspringen)
    parsed = Dict{Symbol, SoilSpecies}(
        Symbol(k) => parse_soil_species(Symbol(k), raw_all) for k in keys(raw_all) if k != "theta"
    )
    return merge!(empty!(SOIL_PARAMS), parsed)
end

"""
    get_soil_species(code::Union{Symbol, AbstractString}) -> SoilSpecies

Returns the `SoilSpecies` record containing compartment turnover rates and normalized
`AWEN` chemical fractions for YASSO20.
"""
function get_soil_species(code::Symbol; params = SOIL_PARAMS)
    params === SOIL_PARAMS && isempty(params) && initSoilParams!()
    haskey(params, code) || error("Unknown soil species :$code. Available: $(join(sort!(collect(keys(params))), ", "))")
    return params[code]
end
get_soil_species(code::AbstractString; params = SOIL_PARAMS) = get_soil_species(Symbol(strip(code)); params)

"""
    get_yasso_theta(name::Union{Symbol, Nothing} = nothing) -> YassoTheta

Returns the matrix-optimized 35-parameter YASSO20 calibration set (defaults to `:yasso20`).
"""
function get_yasso_theta(name::Union{Symbol, Nothing} = nothing; thetas = YASSO_THETAS)
    thetas === YASSO_THETAS && isempty(thetas) && initSoilParams!()
    key = isnothing(name) ? DEFAULT_THETA_KEY[] : name
    haskey(thetas, key) || error("Unknown YASSO theta set :$key. Available: $(join(sort!(collect(keys(thetas))), ", "))")
    return thetas[key]
end

"""
    list_soil_species(; io::IO = stdout)

Prints a formatted table of all available soil species and their compartment turnover rates.
"""
function list_soil_species(; params = SOIL_PARAMS, io::IO = stdout)
    params === SOIL_PARAMS && isempty(params) && initSoilParams!()
    codes = sort!(collect(keys(params)))
    w_code = max(4, maximum(length(string(c)) for c in codes; init=4))
    w_spec = max(7, maximum(length(params[c].meta.species) for c in codes; init=7))
    println(io, rpad("Code", w_code), " | ", rpad("Species", w_spec), " | Turnover (L / B / R_c / R_f / Bark)")
    println(io, "-"^(w_code + w_spec + 42))
    for c in codes
        sp = params[c]
        to = sp.turnover
        println(io, rpad(string(c), w_code), " | ", rpad(sp.meta.species, w_spec), " | ",
                "$(to.leaf) / $(to.branch) / $(to.coarse_root) / $(to.fine_root) / $(to.bark)")
    end
end

# ==============================================================================
# 4. ALLOKATIONSFREIER YASSO20-RECHENKERN (StaticArrays)
# ==============================================================================

@inline @fastmath function _exp5(A::SMatrix{5, 5, Float64, 25}, q::Int = 11)
    s = 0.0
    @inbounds for i in 1:25
        s += A[i]^2
    end
    p = sqrt(s)

    normiter = 2.0
    j = 2
    while p > normiter
        normiter *= 2.0
        j += 1
    end

    C   = A / normiter
    res = one(SMatrix{5, 5, Float64, 25}) + C
    D   = C
    for i in 2:(q - 1)
        D = (D * C) / Float64(i)
        res += D
    end

    @inbounds for _ in 1:(j - 1)
        res = res * res
    end
    return res
end

@inline @fastmath function yasso_matrix(th::YassoTheta, avgT::SVector{12, Float64}, sumP::Real,
                                        diam::Real = 0.0, leach::Real = 0.0)
    m3 = Float64(sumP) / 1000.0
    avgT2 = avgT .^ 2

    tem  = (sum(exp.(th.t_awen[1] .* avgT .+ th.t_awen[2] .* avgT2)) / 12.0) * (1.0 - exp(th.p_rates[1] * m3))
    temN = (sum(exp.(th.t_n[1]    .* avgT .+ th.t_n[2]    .* avgT2)) / 12.0) * (1.0 - exp(th.p_rates[2] * m3))
    temH = (sum(exp.(th.t_h[1]    .* avgT .+ th.t_h[2]    .* avgT2)) / 12.0) * (1.0 - exp(th.p_rates[3] * m3))

    d_f = Float64(diam)
    size_dep = d_f > 0.0 ? min(1.0, max(0.0, 1.0 + th.size_p[1] * d_f + th.size_p[2] * d_f^2)^th.size_p[3]) : 1.0

    # Diagonale der Abbauraten (inkl. optionalem Leaching auf A, W, E, N)
    lm3 = leach < 0.0 ? Float64(leach) * m3 : 0.0
    d_vec = SVector{4, Float64}(
        th.alpha[1] * tem  * size_dep + lm3,
        th.alpha[2] * tem  * size_dep + lm3,
        th.alpha[3] * tem  * size_dep + lm3,
        th.alpha[4] * temN * size_dep + lm3
    )

    # Basis-Abbauraten (ohne Leaching) für den Massenfluss zwischen Kompartimenten
    d_abs = SVector{4, Float64}(
        abs(th.alpha[1] * tem  * size_dep),
        abs(th.alpha[2] * tem  * size_dep),
        abs(th.alpha[3] * tem  * size_dep),
        abs(th.alpha[4] * temN * size_dep)
    )

    # Spaltenweise Multiplikation der fertigen 4x4-Transfermatrix
    M4    = th.transfer .* d_abs' + Diagonal(d_vec)
    h_row = (th.humus_flow .* d_abs)'
    h_col = SVector{5, Float64}(0.0, 0.0, 0.0, 0.0, th.alpha_h * temH)

    return hcat(vcat(M4, h_row), h_col)
end

@inline @fastmath function yasso_step(A::SMatrix{5, 5, Float64, 25}, state::SVector{5, Float64},
                                      infall::SVector{5, Float64}, dt::Real = 1.0, q::Int = 11)
    return A \ (_exp5(A * Float64(dt), q) * (A * state + infall) - infall)
end

@inline yasso_spinup(A::SMatrix{5, 5, Float64, 25}, infall::SVector{5, Float64}) = -(A \ infall)

# ==============================================================================
# 5. STREUFALL-BERECHNUNG AUS TREEBIOMASS (Litterfall -> AWEN-Vektoren)
# ==============================================================================

# Hilfsfunktion: 4er-AWEN-Vektor auf 5er-YASSO-Vektor (H = 0.0) erweitern
@inline _to_awenh(v4::SVector{4, Float64}) = SVector{5, Float64}(v4[1], v4[2], v4[3], v4[4], 0.0)

"""
    litterfall(sp::SoilSpecies, bm_per_tree::TreeBiomass, n0::Real, n1::Real = n0, d::Real = 0.0;
               remove_harvest::Bool = true, resid_stem::Real = 0.1, resid_bark::Real = 0.2,
               fine_root_ratio::Real = 0.0, seed_ratio::Real = 0.0)

Berechnet den jährlichen Streufall (bzw. Kohlenstoff-/Biomasse-Input) getrennt nach
gerundeten Durchmesserklassen [cm] als `Dict{Int, SVector{5, Float64}}`.
"""
function litterfall(sp::SoilSpecies, bm_per_tree::TreeBiomass, n0::Real, n1::Real = n0, d::Real = 0.0;
                    remove_harvest::Bool = true, resid_stem::Real = 0.1, resid_bark::Real = 0.2,
                    fine_root_ratio::Real = 0.0, seed_ratio::Real = 0.0)

    n0_f = Float64(n0)
    n1_f = Float64(n1)
    n0_f <= 0.0 && return Dict{Int, SVector{5, Float64}}()

    stock_mult = n1_f
    drain_mult = max(0.0, n0_f - n1_f)

    # Verbleibender Bestand (laufender Turnover)
    to = sp.turnover
    s_stem   = bm_per_tree.stem       * stock_mult * to.stem
    s_bark   = bm_per_tree.bark       * stock_mult * to.bark
    s_leaf   = bm_per_tree.leaf       * stock_mult * to.leaf
    s_branch = bm_per_tree.branch     * stock_mult * to.branch
    s_dry    = bm_per_tree.branch_dry * stock_mult * to.branch
    s_croot  = bm_per_tree.root       * stock_mult * to.coarse_root
    s_froot  = bm_per_tree.leaf       * Float64(fine_root_ratio) * stock_mult * to.fine_root
    s_seed   = bm_per_tree.leaf       * Float64(seed_ratio)      * stock_mult * to.seed

    # Ausscheidender Bestand (Durchforstung / Mortalität / Endnutzung)
    r_st = remove_harvest ? Float64(resid_stem) : 1.0
    r_bk = remove_harvest ? Float64(resid_bark) : 1.0

    d_stem   = bm_per_tree.stem       * drain_mult * r_st
    d_bark   = bm_per_tree.bark       * drain_mult * r_bk
    d_leaf   = bm_per_tree.leaf       * drain_mult
    d_branch = bm_per_tree.branch     * drain_mult
    d_dry    = bm_per_tree.branch_dry * drain_mult
    d_croot  = bm_per_tree.root       * drain_mult
    d_froot  = bm_per_tree.leaf       * Float64(fine_root_ratio) * drain_mult
    d_seed   = bm_per_tree.leaf       * Float64(seed_ratio)      * drain_mult

    # Durchmesserklassen [cm] analog zu deinem R-Skript (round(c(d, 1, 0, d/10, d/10, d/2)))
    d_f  = Float64(d)
    d_st = round(Int, d_f)
    d_br = round(Int, d_f / 10.0)
    d_rt = round(Int, d_f / 2.0)

    pools = Dict{Int, SVector{5, Float64}}()
    add_pool!(diam::Int, vec::SVector{5, Float64}) =
        (pools[diam] = get(pools, diam, zero(SVector{5, Float64})) + vec)

    # AWEN-Spalten: 1=stem, 2=bark, 3=leaf, 4=branch, 5=branch_dry, 6=root
    add_pool!(d_st, _to_awenh(sp.awen[:, 1] * (s_stem + d_stem)))
    add_pool!(1,    _to_awenh(sp.awen[:, 2] * (s_bark + d_bark)))
    add_pool!(0,    _to_awenh(sp.awen[:, 3] * (s_leaf + d_leaf + s_seed + d_seed)))
    add_pool!(d_br, _to_awenh(sp.awen[:, 4] * (s_branch + d_branch + s_dry + d_dry)))
    add_pool!(d_rt, _to_awenh(sp.awen[:, 6] * (s_croot + d_croot)))
    add_pool!(0,    _to_awenh(sp.awen_fineroot * (s_froot + d_froot)))

    # Leere Klassen herausfiltern
    filter!(kv -> sum(kv.second) > 0.0, pools)
    return pools
end

# Komfort-Methode direkt mit BiomassSpecies (übernimmt automatisch leaf2fine & seed_ratio)
function litterfall(soil_sp::SoilSpecies, bio_sp::BiomassSpecies, bm_per_tree::TreeBiomass,
                    n0::Real, n1::Real = n0, d::Real = 0.0;
                    as_carbon::Bool = true, scale::Real = 0.001, seed_ratio::Real = 0.02, kwargs...)
    bm_base = as_carbon ? carbon(bm_per_tree, bio_sp) : bm_per_tree
    f = Float64(scale)
    bm_scaled = TreeBiomass(bm_base.stem * f, bm_base.bark * f, bm_base.leaf * f,
                            bm_base.branch * f, bm_base.branch_dry * f, bm_base.root * f)
    return litterfall(soil_sp, bm_scaled, n0, n1, d;
                      fine_root_ratio = bio_sp.root_expansion[2],
                      seed_ratio = seed_ratio, kwargs...)
end

# ==============================================================================
# 6. BODEN-ZUSTAND, SPIN-UP & ZEITSCHRITT-SIMULATION (SoilState)
# ==============================================================================

const SoilState = Dict{Int, SVector{5, Float64}}

# Initialisiert einen leeren Bodenpool
create_soil_state() = SoilState()

# Gesamtvorrat über alle Durchmesserklassen (einzeln [A, W, E, N, H] oder Gesamtsumme)
"""
    total_soil_pools(state::SoilState) -> SVector{5, Float64}

Sums the `[A, W, E, N, H]` soil carbon pools across all woody diameter classes.
"""
total_soil_pools(state::SoilState) =
    isempty(state) ? zero(SVector{5, Float64}) : sum(values(state))

"""
    total_soil_carbon(state::SoilState) -> Float64

Returns total soil organic carbon across all diameter classes and `[A, W, E, N, H]` pools.
"""
total_soil_carbon(state::SoilState) = sum(total_soil_pools(state))

"""
    soil_spinup(infall::SoilState, avgT, sumP; theta = get_yasso_theta(), leach = 0.0) -> SoilState

Analytically computes the steady-state YASSO20 soil carbon pools across all diameter classes
for constant annual `infall`, 12 monthly mean temperatures `avgT` [°C], and annual precipitation `sumP` [mm].
"""
function soil_spinup(infall::SoilState, avgT::AbstractVector{<:Real}, sumP::Real;
                     theta::YassoTheta = get_yasso_theta(), leach::Real = 0.0)
    T_vec = SVector{12, Float64}(avgT)
    state = SoilState()
    for (diam, inf_vec) in infall
        A = yasso_matrix(theta, T_vec, sumP, diam, leach)
        state[diam] = yasso_spinup(A, inf_vec)
    end
    return state
end

"""
    soil_step!(state::SoilState, infall::SoilState, avgT, sumP;
               dt = 1.0, theta = get_yasso_theta(), leach = 0.0, q = 11) -> SoilState

Advances all diameter-class soil carbon pools in `state` by `dt` years using the YASSO20 matrix exponential.
"""
function soil_step!(state::SoilState, infall::SoilState, avgT::AbstractVector{<:Real}, sumP::Real;
                    dt::Real = 1.0, theta::YassoTheta = get_yasso_theta(), leach::Real = 0.0, q::Int = 11)
    T_vec = SVector{12, Float64}(avgT)
    z5 = zero(SVector{5, Float64})

    all_diams = union(keys(state), keys(infall))
    for diam in all_diams
        s0  = get(state, diam, z5)
        inf = get(infall, diam, z5)
        A   = yasso_matrix(theta, T_vec, sumP, diam, leach)
        state[diam] = yasso_step(A, s0, inf, dt, q)
    end
    return state
end
