using TOML, Roots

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

struct TaperSpecies
    code::Symbol
    meta::SpeciesMeta
    dt_max::Float64
    hip::NTuple{2, Float64}
    b::NTuple{3, Float64}
    c2::NTuple{3, Float64}
    bark::Union{NTuple{3, Float64}, Nothing}
    sigma_v::Float64
    sigma_d::Float64
end
Base.broadcastable(s::TaperSpecies) = Ref(s)

function resolve_bark(code::Symbol, raw_all::Dict, visited::Set{Symbol} = Set{Symbol}())
    code in visited && error("Circular bark reference detected for :$code")
    push!(visited, code)

    raw = get(raw_all, string(code), nothing)
    isnothing(raw) && error("Referenced bark species :$code not found in TOML")

    b_val = get(raw, "bark", nothing)
    isnothing(b_val) && return nothing
    b_val isa AbstractString && return resolve_bark(Symbol(strip(b_val)), raw_all, visited)
    length(b_val) == 3 || error("Expected 3 bark coefficients for :$code, got $(length(b_val))")
    return NTuple{3, Float64}(b_val)
end

function parse_taper_species(code::Symbol, raw::Dict, raw_all::Dict)
    for k in ("hip", "b", "c2")
        haskey(raw, k) || error("Missing '$k' parameters for taper species :$code")
    end
    return TaperSpecies(
        code,
        parse_meta(raw),
        Float64(get(raw, "dt_max", 0.8)),
        NTuple{2, Float64}(raw["hip"]),
        NTuple{3, Float64}(raw["b"]),
        NTuple{3, Float64}(raw["c2"]),
        resolve_bark(code, raw_all),
        Float64(get(raw, "sigma_v", NaN)),
        Float64(get(raw, "sigma_d", NaN))
    )
end

function default_taper_params_path()
    root = pkgdir(parentmodule(@__MODULE__))
    base = isnothing(root) ? joinpath(@__DIR__, "..") : root
    return joinpath(base, "data", "paramsStemTaper.toml")
end

const TAPER_PARAMS = Dict{Symbol, TaperSpecies}()

function initTaperParams!(file::String = default_taper_params_path())
    raw_all = TOML.parsefile(file)
    parsed = Dict{Symbol, TaperSpecies}(
        Symbol(k) => parse_taper_species(Symbol(k), v, raw_all) for (k, v) in raw_all
    )
    return merge!(empty!(TAPER_PARAMS), parsed)
end

function get_taper_species(code::Symbol; params = TAPER_PARAMS)
    params === TAPER_PARAMS && isempty(params) && initTaperParams!()
    haskey(params, code) || error("Unknown taper species :$code. Available: $(join(sort!(collect(keys(params))), ", "))")
    return params[code]
end

get_taper_species(code::AbstractString; params = TAPER_PARAMS) =
    get_taper_species(Symbol(strip(code)); params)

function list_taper_species(; params = TAPER_PARAMS, io::IO = stdout)
    params === TAPER_PARAMS && isempty(params) && initTaperParams!()
    codes = sort!(collect(keys(params)))
    w_code = max(4, maximum(length(string(c)) for c in codes; init=4))
    w_spec = max(7, maximum(length(params[c].meta.species) for c in codes; init=7))
    println(io, rpad("Code", w_code), " | ", rpad("Species", w_spec), " | d_t,max | σ_V    | σ_d    | Source")
    println(io, "-"^(w_code + w_spec + 55))
    for c in codes
        sp = params[c]
        dt_s = rpad(round(sp.dt_max, digits=2), 7)
        sv   = isnan(sp.sigma_v) ? "  -   " : rpad(round(sp.sigma_v, digits=4), 6)
        sd   = isnan(sp.sigma_d) ? "  -   " : rpad(round(sp.sigma_d, digits=4), 6)
        println(io, rpad(string(c), w_code), " | ", rpad(sp.meta.species, w_spec), " | ", dt_s, " | ", sv, " | ", sd, " | ", sp.meta.source)
    end
end

# Gütemaße & Schätzrahmen
sigma_volume(sp::TaperSpecies)   = sp.sigma_v
sigma_diameter(sp::TaperSpecies) = sp.sigma_d

volume_range(sp::TaperSpecies, v_est::Real; k::Real = 1.96) =
    (v_est * max(0.0, 1.0 - k * sp.sigma_v), v_est * (1.0 + k * sp.sigma_v))

diameter_range(sp::TaperSpecies, d_est::Real; k::Real = 1.96) =
    (d_est * max(0.0, 1.0 - k * sp.sigma_d), d_est * (1.0 + k * sp.sigma_d))

# Hilfsfunktionen & Schaftprofil
function terminal_diameter(H::Real, dt_max::Real = 0.8)
    dt_0 = min(0.1, 0.25 * Float64(dt_max))
    return H >= 1.3 ? Float64(dt_max) : dt_0 + (Float64(dt_max) - dt_0) * (1.0 - ((1.3 - H) / 1.3)^2)
end

terminal_diameter(sp::TaperSpecies, H::Real) = terminal_diameter(H, sp.dt_max)

# _plogis(x::Float64) = 1.0 / (1.0 + exp(-x))
_plogis(x::Float64) = 1.0 / (1.0 + exp(-clamp(x, -30.0, 30.0)))

struct TaperProfile
    H::Float64     # Total tree height [m]
    dr::Float64    # Reference diameter [cm]
    hw::Float64    # Inflection point height H_ip [m]
    c0::Float64    # Basal diameter d_0 [cm]
    dw::Float64    # Diameter at inflection point d_ip [cm]
    dt::Float64    # Terminal shoot diameter d_t [cm]
    a::Float64     # Upper scale parameter
    b::Float64     # Upper shape exponent
    c1::Float64    # Basal scale parameter
    c2::Float64    # Basal shape exponent
    bark::Union{NTuple{3, Float64}, Nothing}
end
Base.broadcastable(p::TaperProfile) = Ref(p)

function TaperProfile(
    sp::TaperSpecies, 
    H_in::Real, 
    dr_in::Union{Real, Nothing} = nothing; 
    d0::Union{Real, Nothing} = nothing,
    dt::Union{Real, Nothing} = nothing,
    max_c0_factor::Float64 = 1.8
)
    H = Float64(H_in)
    H <= 0.0 && error("Tree height H must be > 0")

    # 1. Wipfeldurchmesser (optional überschreibbar)
    dt_val = isnothing(dt) ? terminal_diameter(H, sp.dt_max) : Float64(dt)
    dt_val < 0.0 && error("Terminal diameter dt must be >= 0")

    # 2. Referenzdurchmesser dr (darf bei H < 1.3 nothing sein)
    if isnothing(dr_in)
        H > 1.3 + 1e-6 && error("Reference diameter dr must be provided when H > 1.3 m")
        dr = isnothing(d0) ? (dt_val + H) : Float64(d0)
    else
        dr = Float64(dr_in)
        dr <= 0.0 && error("Reference diameter dr must be > 0")
    end

    hw = clamp(sp.hip[1] * (1.0 + H)^sp.hip[2] - sp.hip[1], 0.01 * H, 0.85 * H)
    H_eff  = max(1.3, H)
    b_exp  = clamp(_plogis(sp.b[1]  + sp.b[2]  / H_eff    + sp.b[3]  * log1p(dr)), 0.08, 0.92)
    c2_exp = clamp(_plogis(sp.c2[1] + sp.c2[2] * log1p(H) + sp.c2[3] * log1p(dr)), 0.08, 0.92)
    limit_c0 = max_c0_factor * dr

    # Fall A: Jungbaum H <= 1.3 m
    if H <= 1.3 + 1e-6
        c0 = isnothing(d0) ? min(max(dt_val + 1e-4, dr), limit_c0) : Float64(d0)
        c0 < dt_val && error("Basal diameter d0 ($c0) cannot be smaller than dt ($dt_val)")
        
        denom = 1.0 + (b_exp * hw) / (c2_exp * (H - hw))
        a     = (c0 - dt_val) / (denom * (H - hw)^b_exp)
        dw    = a * (H - hw)^b_exp + dt_val
        sw    = -a * b_exp * (H - hw)^(b_exp - 1.0)
        c1    = sw / (c2_exp * hw^(c2_exp - 1.0))
        return TaperProfile(H, dr, hw, c0, dw, dt_val, a, b_exp, c1, c2_exp, sp.bark)
    end

    # Fall B: Baum H > 1.3 m
    h1 = 1.3
    d1 = max(0.0, dr - 1.3)
    dt_eff = min(dt_val, d1)
    target_c0 = isnothing(d0) ? nothing : Float64(d0)
    !isnothing(target_c0) && target_c0 < d1 && error("Basal diameter d0 ($target_c0) must be >= DBH ($d1)")

    if h1 <= hw
        omega = (b_exp * hw) / (c2_exp * (H - hw)) * (1.0 - (h1 / hw)^c2_exp)
        dw = (d1 + dt_eff * omega) / (1.0 + omega)
        a  = (dw - dt_eff) / (H - hw)^b_exp
        sw = -a * b_exp * (H - hw)^(b_exp - 1.0)
        c1 = sw / (c2_exp * hw^(c2_exp - 1.0))
        c0 = dw - c1 * hw^c2_exp

        # Erzwinge entweder vorgegebenes d0 oder kappe bei limit_c0
        enforced_c0 = !isnothing(target_c0) ? target_c0 : (c0 > limit_c0 ? limit_c0 : nothing)
        if !isnothing(enforced_c0)
            c0 = enforced_c0
            f_c2(c2_t) = begin
                om  = (b_exp * hw) / (c2_t * (H - hw)) * (1.0 - (h1 / hw)^c2_t)
                tdw = (d1 + dt_eff * om) / (1.0 + om)
                ta  = (tdw - dt_eff) / (H - hw)^b_exp
                tsw = -ta * b_exp * (H - hw)^(b_exp - 1.0)
                return tdw - (tsw / (c2_t * hw^(c2_t - 1.0))) * hw^c2_t - c0
            end
            el, eh = f_c2(0.01), f_c2(1.0)
            if sign(el) != sign(eh)
                c2_exp = find_zero(f_c2, (0.01, 1.0), Bisection())
                omega  = (b_exp * hw) / (c2_exp * (H - hw)) * (1.0 - (h1 / hw)^c2_exp)
                dw = (d1 + dt_eff * omega) / (1.0 + omega)
                a  = (dw - dt_eff) / (H - hw)^b_exp
                sw = -a * b_exp * (H - hw)^(b_exp - 1.0)
                c1 = sw / (c2_exp * hw^(c2_exp - 1.0))
            else
                c2_exp = 1.0
                c1 = (d1 - c0) / h1
                dw = c0 + c1 * hw
                a  = (dw - dt_eff) / (H - hw)^b_exp
            end
        end
    else
        a  = (d1 - dt_eff) / (H - h1)^b_exp
        dw = a * (H - hw)^b_exp + dt_eff
        sw = -a * b_exp * (H - hw)^(b_exp - 1.0)
        c1 = sw / (c2_exp * hw^(c2_exp - 1.0))
        c0 = dw - c1 * hw^c2_exp

        enforced_c0 = !isnothing(target_c0) ? target_c0 : (c0 > limit_c0 ? limit_c0 : nothing)
        if !isnothing(enforced_c0)
            c0 = enforced_c0
            c2_exp = clamp((sw * hw) / (dw - c0), 0.01, 1.0)
            c1 = (dw - c0) / (hw^c2_exp)
        end
    end

    return TaperProfile(H, dr, hw, c0, dw, dt_eff, a, b_exp, c1, c2_exp, sp.bark)
end

TaperProfile(code::Union{Symbol, AbstractString}, H::Real, dr::Real; params = TAPER_PARAMS, kwargs...) =
    TaperProfile(get_taper_species(code; params), H, dr; kwargs...)

function double_bark_thickness(p::TaperProfile, d_ob::Real)
    isnothing(p.bark) && error("No bark coefficients defined for this species")
    α, β, γ = p.bark
    return max(0.0, α + β * d_ob + γ * d_ob^2)
end

function diameter_at_height(p::TaperProfile, h::Real; bark::Bool = true)
    (h < 0.0 || h > p.H) && return 0.0
    d_ob = h <= p.hw ? p.c0 + p.c1 * h^p.c2 : p.a * (p.H - h)^p.b + p.dt
    return bark ? d_ob : max(0.0, d_ob - double_bark_thickness(p, d_ob))
end

diameter_at_height(sp::TaperSpecies, H::Real, dr::Real, h::Real; bark::Bool = true) =
    diameter_at_height(TaperProfile(sp, H, dr), h; bark)

function segment_volume(p::TaperProfile, h1::Real, h2::Real; bark::Bool = true)
    hs = max(0.0, min(p.H, Float64(h1)))
    he = max(0.0, min(p.H, Float64(h2)))
    hs >= he && return 0.0

    if hs < p.hw && he > p.hw
        return segment_volume(p, hs, p.hw; bark) + segment_volume(p, p.hw, he; bark)
    end

    is_basal = he <= p.hw
    if bark
        if is_basal
            F_low(h) = p.c0^2 * h + (2.0 * p.c0 * p.c1 * h^(p.c2 + 1.0)) / (p.c2 + 1.0) +
                       (p.c1^2 * h^(2.0 * p.c2 + 1.0)) / (2.0 * p.c2 + 1.0)
            return (pi / 40000.0) * (F_low(he) - F_low(hs))
        else
            F_up(h) = p.dt^2 * h - (2.0 * p.a * p.dt * (p.H - h)^(p.b + 1.0)) / (p.b + 1.0) -
                      (p.a^2 * (p.H - h)^(2.0 * p.b + 1.0)) / (2.0 * p.b + 1.0)
            return (pi / 40000.0) * (F_up(he) - F_up(hs))
        end
    else
        isnothing(p.bark) && error("No bark coefficients defined for under-bark volume")
        α, β, γ = p.bark
        A = (α^2, -2.0 * α * (1.0 - β), (1.0 - β)^2 + 2.0 * α * γ, -2.0 * γ * (1.0 - β), γ^2)
        if is_basal
            sum_e = 0.0; sum_s = 0.0
            for n in 0:4, k in 0:n
                bc = binomial(n, k) * p.c0^(n - k) * p.c1^k / (k * p.c2 + 1.0)
                sum_e += A[n + 1] * bc * he^(k * p.c2 + 1.0)
                sum_s += A[n + 1] * bc * hs^(k * p.c2 + 1.0)
            end
            return (pi / 40000.0) * (sum_e - sum_s)
        else
            z1 = p.H - hs; z2 = p.H - he
            sum_z1 = 0.0; sum_z2 = 0.0
            for n in 0:4, k in 0:n
                bc = binomial(n, k) * p.dt^(n - k) * p.a^k / (k * p.b + 1.0)
                sum_z1 += A[n + 1] * bc * z1^(k * p.b + 1.0)
                sum_z2 += A[n + 1] * bc * z2^(k * p.b + 1.0)
            end
            return (pi / 40000.0) * (sum_z1 - sum_z2)
        end
    end
end

function form_factor(p::TaperProfile; bark::Bool = true)
    v_tot = segment_volume(p, 0.0, p.H; bark)
    v_cyl = (pi / 40000.0) * p.dr^2 * p.H
    return v_tot / v_cyl
end
form_factor(sp::TaperSpecies, H::Real, dr::Real; bark::Bool = true) =
    form_factor(TaperProfile(sp, H, dr); bark)

function _dub_to_dob(p::TaperProfile, d_ub::Float64)
    isnothing(p.bark) && error("No bark coefficients defined for this species")
    α, β, γ = p.bark
    if abs(γ) < 1e-12
        return (d_ub + α) / (1.0 - β)
    end
    b_lin = 1.0 - β
    disc = b_lin^2 - 4.0 * γ * (α + d_ub)
    disc < 0.0 && return Inf
    return (b_lin - sqrt(disc)) / (2.0 * γ)
end

function height_at_diameter(p::TaperProfile, d_target::Real; bark::Bool = true)
    d_ob = bark ? Float64(d_target) : _dub_to_dob(p, Float64(d_target))

    d_ob >= p.c0 && return 0.0
    d_ob <= p.dt && return p.H

    if d_ob >= p.dw
        return clamp(((d_ob - p.c0) / min(-1e-12, p.c1))^(1.0 / p.c2), 0.0, p.hw)
    else
        return clamp(p.H - ((d_ob - p.dt) / max(1e-12, p.a))^(1.0 / p.b), p.hw, p.H)
    end
end

height_at_diameter(sp::TaperSpecies, H::Real, dr::Real, d_target::Real; bark::Bool = true) =
    height_at_diameter(TaperProfile(sp, H, dr), d_target; bark)

# Umrechnung DBH [cm] -> Referenz-Durchmesser dr [cm] (mit artspezifischem dt_max)
function dbh_to_dr(dbh::Real, H::Real, dt_max::Real)
    dt = terminal_diameter(H, dt_max)
    H < 1.3 && return dt + Float64(H)
    return max(0.0, Float64(dbh)) + 1.3
end

dbh_to_dr(sp::TaperSpecies, dbh::Real, H::Real) = dbh_to_dr(dbh, H, sp.dt_max)
dbh_to_dr(code::Union{Symbol, AbstractString}, dbh::Real, H::Real; params = TAPER_PARAMS) =
    dbh_to_dr(get_taper_species(code; params), dbh, H)

function dr_to_dbh(dr::Real, H::Real)
    H < 1.3 && return 0.0
    return max(0.0, Float64(dr) - 1.3)
end

single_tree_volume(H::Real, dr::Real, f_r::Real) =
    (pi / 40000.0) * Float64(dr)^2 * Float64(H) * Float64(f_r)

single_tree_volume(p::TaperProfile; bark::Bool = true) =
    segment_volume(p, 0.0, p.H; bark)

merchantable_volume(p::TaperProfile, d_top::Real = 7.0; bark::Bool = true, stump_h::Real = 0.0) =
    segment_volume(p, stump_h, height_at_diameter(p, d_top; bark); bark)

function stem_density(V::Real, H::Real, dr::Real, f_r::Real)
    v_tree = single_tree_volume(H, dr, f_r)
    v_tree <= 0.0 && return 0.0
    return Float64(V) / v_tree
end

stem_density(V::Real, p::TaperProfile; bark::Bool = true) =
    stem_density(V, p.H, p.dr, form_factor(p; bark))

stem_density(V::Real, sp::TaperSpecies, H::Real, dr::Real; bark::Bool = true) =
    stem_density(V, TaperProfile(sp, H, dr); bark)
