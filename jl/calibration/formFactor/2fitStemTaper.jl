using DataFrames, CSV, CodecBzip2
using StatsBase, LsqFit, GLM, Interpolations, Integrals, Optim, TOML

DF = open("stembranchchwood_2024-04-25.txt.bz2", "r") do io
  stream = Bzip2DecompressorStream(io)
  CSV.read(stream, DataFrame, missingstring="NA")
end


# ==============================================================================
# 1. HILFSFUNKTIONEN (Glättung, Profil & Volumen aus deinem Skript)
# ==============================================================================

function _smooth_merge(D::DataFrame, i::Vector{Int})
    isempty(i) && return D
    ip = i .+ 1
    cnt = countmap([i; ip])
    inv_cnt = Dict(k => 1.0 / v for (k, v) in cnt)
    w  = [inv_cnt[k] for k in i]
    wp = [inv_cnt[k] for k in ip]
    merged = DataFrame(
        h = (D.h[i] .* w .+ D.h[ip] .* wp) ./ (w .+ wp),
        d = (D.d[i] .* w .+ D.d[ip] .* wp) ./ (w .+ wp)
    )
    out = vcat(D[Not(unique([i; ip])), :], merged)
    return sort!(out, :h)
end

function _eval_taper_cm(dbh::Float64, H::Float64, hip_p::Vector{Float64}, b::Float64, c2::Float64)
    dt   = H >= 1.3 ? 0.8 : 0.1 + 0.7 * (1.0 - ((1.3 - H) / 1.3)^2)
    hw   = clamp(hip_p[1] * (1.0 + H)^hip_p[2] - hip_p[1], 0.05, H - 0.05)
    c2_l = max(0.02, c2)

    if 1.3 >= hw
        a  = (dbh - dt) / max(1e-6, H - 1.3)^b
        dw = a * max(1e-6, H - hw)^b + dt
        sw = -a * b * max(1e-6, H - hw)^(b - 1.0)
        c1 = sw / (c2_l * hw^(c2_l - 1.0))
        c0 = dw - c1 * hw^c2_l
    else
        X  = max(1e-6, H - hw)^b
        Y  = -b * max(1e-6, H - hw)^(b - 1.0)
        kt = X - ((Y * hw) / c2_l) * (1.0 - (1.3 / hw)^c2_l)
        a  = (dbh - dt) / max(1e-6, kt)
        dw = a * X + dt
        sw = a * Y
        c1 = sw / (c2_l * hw^(c2_l - 1.0))
        c0 = dw - c1 * hw^c2_l
    end
    return (H=H, hw=hw, c0=c0, dw=dw, dt=dt, a=a, b=b, c1=c1, c2=c2_l)
end

function _eval_taper_cmOLD(dbh::Float64, H::Float64, hip_p::Vector{Float64}, b::Float64, c2::Float64)
    dt = H >= 1.3 ? 0.8 : 0.1 + 0.7 * (1.0 - ((1.3 - H) / 1.3)^2)
    hw = hip_p[1] * (1.0 + H)^hip_p[2] - hip_p[1]
    c2_l = max(0.02, c2)

    if 1.3 >= hw
        a  = (dbh - dt) / (H - 1.3)^b
        dw = a * (H - hw)^b + dt
        sw = -a * b * (H - hw)^(b - 1.0)
        c1 = sw / (c2_l * hw^(c2_l - 1.0))
        c0 = dw - c1 * hw^c2_l
    else
        X = (H - hw)^b
        Y = -b * (H - hw)^(b - 1.0)
        kt = X - ((Y * hw) / c2_l) * (1.0 - (1.3 / hw)^c2_l)
        a  = (dbh - dt) / max(1e-6, kt)
        dw = a * X + dt
        sw = a * Y
        c1 = sw / (c2_l * hw^(c2_l - 1.0))
        c0 = dw - c1 * hw^c2_l
    end
    return (H=H, hw=hw, c0=c0, dw=dw, dt=dt, a=a, b=b, c1=c1, c2=c2_l)
end

function _vol_cm(p)
    F_low(h) = p.c0^2 * h + (2.0 * p.c0 * p.c1 * h^(p.c2 + 1.0)) / (p.c2 + 1.0) +
               (p.c1^2 * h^(2.0 * p.c2 + 1.0)) / (2.0 * p.c2 + 1.0)
    F_up(h)  = p.dt^2 * h - (2.0 * p.a * p.dt * (p.H - h)^(p.b + 1.0)) / (p.b + 1.0) -
               (p.a^2 * (p.H - h)^(2.0 * p.b + 1.0)) / (2.0 * p.b + 1.0)
    return (pi / 40000.0) * ((F_low(p.hw) - F_low(0.0)) + (F_up(p.H) - F_up(p.hw)))
end

_d_at_h_cm(p, h) = h <= p.hw ? p.c0 + p.c1 * h^p.c2 : p.a * (p.H - h)^p.b + p.dt

# ==============================================================================
# 2. HAUPTFUNKTION ZUM FITTEN EINER BAUMART
# ==============================================================================

function fit_taper_species(DF::DataFrame, species_id::Int;
                            species_name::String,
                            source::String = "Didion et al. (2024)",
                            bark::Union{Vector{Float64}, String, Nothing} = nothing,
                            bark_source::Union{String, Nothing} = nothing)

    println("=== Fitting $species_name (ID = $species_id) ===")
  #df = filter(:TreeSpecies => sp -> !ismissing(sp) && sp == species_id, DF)
  req_cols = [:TreeSpecies, :H_total, :DBH, :L_coarsestem, :L_coarsestemfinal, :L_top]
  df = filter(DF) do r
    all(!ismissing(r[c]) for c in req_cols) &&
      r.TreeSpecies == species_id &&
      r.H_total >= 15 &&
      r.DBH > 0
  end

    h_grid = [-1.0; 0.0; 0.65; 1.0; 1.3; 3.0:2.0:53.0]
    ht = df[:, [:H_total, :L_coarsestem, :L_coarsestemfinal, :L_top]]
    ht.hc = ht.L_coarsestem .- ht.L_coarsestemfinal ./ 2.0
    ht.ht = ht.L_coarsestem .+ ht.L_top ./ 2.0
  # ht = ht[:, [:hc, :L_coarsestem, :ht, :H_total]] ./ 10.0
  # ht = Float64.(ht[:, [:hc, :L_coarsestem, :ht, :H_total]]) ./ 10.0
  ht = disallowmissing(ht[:, [:hc, :L_coarsestem, :ht, :H_total]]) ./ 10.0


  d = df[:, Cols(:DBH, r"^DM", :D_coarsestemfinal, :D_top)] ./ 10.0
  d.DBH = disallowmissing(d.DBH)
    allowmissing!(d, [:D_coarsestemfinal, :D_top])
    replace!(d.D_coarsestemfinal, 0.0 => missing)
    replace!(d.D_top, 0.0 => missing)
    insertcols!(d, :D_top, :d7 => 7.0)
    d.dw .= 0.8
    #d.d0  = Vector{Union{Missing, Float64}}(missing, nrow(d))
  #d.du1 = Vector{Union{Missing, Float64}}(missing, nrow(d))
  d.d0  = Float64.(vec(maximum(coalesce.(Matrix(d[:, 2:end]), 0.0), dims=2)))
  d.du1 = Float64.(vec(maximum(coalesce.(Matrix(d), 0.0), dims=2)))

    select!(d, :du1, :d0, :DM065, :DM1, :)

    # 1. Lokale Basaldurchmesser d(-1), d(0), d(1.3)
    @. m_pow(h, p) = p[1] + p[2] * h^p[3]
    @. m_lin(h, p) = p[1] + p[2] * h
    x_mat = Matrix(coalesce.(d[:, [:DM065, :DM1, :DBH, :DM3, :DM5]], NaN))
    y_vec = 5.0 .- [0.65, 1.0, 1.3, 3.0, 5.0]

    d0 = map(eachrow(x_mat)) do r
        if all(.!isnan.(r)) && length(unique(r)) > 2 && issorted(r, rev=true)
            f1 = curve_fit(m_lin, y_vec, r, [r[end], 1.0])
            f2 = curve_fit(m_pow, y_vec, r, [coef(f1); 1.0])
            m_pow([6.0, 5.0, 3.70], coef(f2))
        else
            [missing, missing, missing]
        end
    end |> stack

    d0[1, findall(coalesce.(d0[1, :] ./ d0[3, :] .> 3.0, false))] .= missing
    d0[2, findall(coalesce.(d0[2, :] ./ d0[3, :] .> 2.0, false))] .= missing
    d00 = copy(d0)

    # 2. GLM für d0 und d(-1)
  #D0 = dropmissing(DataFrame(dbh=d00[3, :], d0=d00[2, :], h=ht.H_total, dD=d00[3, :]))
  D0  = disallowmissing(dropmissing(DataFrame(dbh=d00[3, :], d0=d00[2, :], h=ht.H_total, dD=d00[3, :])))
    D0.s = max.(0.001, (D0.d0 .- D0.dbh) ./ 130.0 .- 0.015)
    reg_d0 = glm(@formula(s ~ inv(h) + inv(dD)), D0, Gamma(), LogLink())
    d0[2, :] .= d.DBH .+ (predict(reg_d0, DataFrame(dD=d.DBH, h=ht.H_total)) .+ 0.015) .* 130.0

  #Dm1 = dropmissing(DataFrame(dbh=d00[3, :], d0=d00[2, :], dm1=d00[1, :], h=ht.H_total))
  Dm1 = disallowmissing(dropmissing(DataFrame(dbh=d00[3, :], d0=d00[2, :], dm1=d00[1, :], h=ht.H_total)))
    Dm1.s = max.(0.001, (Dm1.dm1 .- Dm1.dbh) ./ 230.0 .- (Dm1.d0 .- Dm1.dbh) ./ 130.0)
  #reg_dm1 = glm(@formula(s ~ inv(h)), Dm1, Gamma(), LogLink())
  #d0[1, :] .= d.DBH .+ ((d0[2, :] .- d.DBH) ./ 130.0 .+ predict(reg_dm1, DataFrame(h=ht.H_total))) .* 200.0
  if nrow(Dm1) >= 10
    reg_dm1 = glm(@formula(s ~ inv(h)), Dm1, Gamma(), LogLink())
    s_m1 = predict(reg_dm1, DataFrame(h=ht.H_total))
  else
    s_m1 = fill(0.01, nrow(ht))
  end
  d0[1, :] .= d.DBH .+ ((d0[2, :] .- d.DBH) ./ 130.0 .+ s_m1) .* 200.0


    d0  = round.(d0, digits=1)
    d00 = round.(d00, digits=1)
    d.du1 = d0[1, :]; i1 = .!ismissing.(d00[1, :]); d.du1[i1] .= d00[1, i1]
    d.d0  = d0[2, :]; i2 = .!ismissing.(d00[2, :]); d.d0[i2]  .= d00[2, i2]
    d.d0  = vec(maximum(coalesce.(Matrix(d[:, 2:end]), 0.0), dims=2))
    d.du1 = vec(maximum(coalesce.(Matrix(d), 0.0), dims=2))

    # 3. Glättung und Inflexionspunkt H_ip
    x_s = coalesce.(collect(Matrix(d[:, 3:end])'), NaN)
    y_s = vcat(repeat(h_grid[3:end], 1, nrow(ht)), collect(Matrix(ht)'))
    y_s[isnan.(x_s)] .= NaN

    raw_slopes = map(eachcol(x_s), eachcol(y_s)) do xd, yh
        idx = findall(.!isnan.(xd))
        T = combine(groupby(DataFrame(h=yh[idx], d=xd[idx]), :h, sort=true), :d => mean => :d)
        dh = diff(T.h); s = diff(T.d) ./ 50.0 ./ dh
        rhs = (T.h[1:end-1] + dh ./ 2.0) ./ T.h[end]
        ds  = diff(s) ./ diff(rhs .* T.h[end])
        rhd = rhs[1:end-1] + diff(rhs) ./ 2.0
        mdh = min.(dh[1:end-1], dh[2:end])
        [s dh rhs [ds mdh rhd; NaN NaN NaN]]
    end |> x -> reduce(vcat, x)

    t1 = combine(groupby(DataFrame(h=round.(raw_slopes[:, 3] .* 2.5, digits=1) ./ 2.5, s=raw_slopes[:, 1], w=raw_slopes[:, 2]), :h, sort=true),
                 [:s, :w] => ((s, w) -> [[quantile(s, weights(w), [0.025, 0.975]); length(s)]]) => [:l, :u, :n])
  #filter!(:n => >(100), t1)
  min_n = max(10, min(100, nrow(df) ÷ 5))
  filter!(:n => >(min_n), t1)
    env_s_lo = linear_interpolation(t1.h, t1.l, extrapolation_bc=Line())
    env_s_hi = linear_interpolation(t1.h, t1.u, extrapolation_bc=Line())

    t2 = subset(DataFrame(h=round.(raw_slopes[:, 6] .* 2.5, digits=1) ./ 2.5, s=raw_slopes[:, 4], w=raw_slopes[:, 5]), All() .=> ByRow(!isnan))
    t2 = combine(groupby(t2, :h, sort=true), [:s, :w] => ((s, w) -> [[quantile(s, weights(w), [0.025, 0.975]); length(s)]]) => [:l, :u, :n])
  #filter!(:n => >(100), t2)
  filter!(:n => >(min_n), t2)
    env_ds_lo = linear_interpolation(t2.h, t2.l, extrapolation_bc=Line())
    env_ds_hi = linear_interpolation(t2.h, t2.u, extrapolation_bc=Line())

    # smoothed = map(eachcol(x_s), eachcol(y_s), eachrow(Matrix(d[:, 1:2]))) do xd, yh, d_base
    smoothed = map(eachcol(x_s), eachcol(y_s), eachrow(Float64.(Matrix(d[:, 1:2])))) do xd, yh, d_base
        idx = findall(.!isnan.(xd))
        T = combine(groupby(DataFrame(h=yh[idx], d=xd[idx]), :h, sort=true), :d => mean => :d)
        dh = diff(T.h); s = diff(T.d) ./ 50.0 ./ dh; rhs = (T.h[1:end-1] + dh ./ 2.0) ./ T.h[end]
        T = _smooth_merge(T, findall(.!(env_s_lo.(rhs) .<= s .<= env_s_hi.(rhs))))
        dh = diff(T.h); s = diff(T.d) ./ 50.0 ./ dh; rhs = (T.h[1:end-1] + dh ./ 2.0) ./ T.h[end]
        ds = diff(s) ./ diff(rhs .* T.h[end]); rhd = rhs[1:end-1] + diff(rhs) ./ 2.0
        bad = findall(.!(env_ds_lo.(rhd) .<= ds .<= env_ds_hi.(rhd))) .+ 1
        T = _smooth_merge(T, unique([bad .- 1; bad]))
        combine(groupby(vcat(DataFrame(h=[-1.0, 0.0], d=d_base), T), :h, sort=true), :d => mean => :d)
    end

    wp = map(smoothed) do T
        dh = diff(T.h); s = diff(T.d) ./ 50.0 ./ dh; rhs = (T.h[1:end-1] + dh ./ 2.0) ./ T.h[end]
        ds = diff(s) ./ diff(rhs .* T.h[end]); rhd = rhs[1:end-1] + diff(rhs) ./ 2.0
        idx = findfirst(k -> ds[k] > 0 && ds[k+1] < 0, 1:length(ds)-1)
        (!isnothing(idx) && all(ds[1:idx] .> 0)) ? rhd[idx] - ds[idx] * (rhd[idx+1] - rhd[idx]) / (ds[idx+1] - ds[idx]) : missing
    end
    wp[coalesce.(wp .< 0.0, false)] .= missing
    valid_wp = .!ismissing.(wp) .& .!isnan.(wp)

    @. m_hip(x, p) = p[1] * (1.0 .+ x)^p[2] - p[1]
  #fit_hip = curve_fit(m_hip, ht.H_total[valid_wp], Float64.(wp[valid_wp]) .* ht.H_total[valid_wp], [1.8, 0.35])
  fit_hip = curve_fit(
    m_hip,
    ht.H_total[valid_wp],
    Float64.(wp[valid_wp]) .* ht.H_total[valid_wp],
    [1.8, 0.35];
    lower = [0.05, 0.05],
    upper = [20.0, 1.2]
  )
    hip_coef = round.(coef(fit_hip), digits=4)

  # 4. Referenz-Volumina & Baum-spezifische (b, c2) Optimierung
  #v_mat = map(smoothed, d.DBH) do T, dbh_meas
  v_mat = map(smoothed, Float64.(d.DBH)) do T, dbh_meas
    sp_int = interpolate(T.h, T.d, SteffenMonotonicInterpolation())
    H_t = T.h[end]
    v_tot = solve(IntegralProblem((h, p) -> sp_int(h)^2 * pi / 40000.0, (0.0, max(0.0, H_t))), QuadGKJL()).u
    dbh_val = H_t >= 1.3 ? sp_int(1.3) : dbh_meas
    [H_t, v_tot, sp_int(0.0), dbh_val, sp_int(clamp(0.3 * H_t, T.h[1], H_t))]
  end |> stack
  #v_mat = map(smoothed) do T
  #      sp_int = interpolate(T.h, T.d, SteffenMonotonicInterpolation())
  #      H_t = T.h[end]
  #      hWp = m_hip(H_t, hip_coef)
  #      v_tot = solve(IntegralProblem((h, p) -> sp_int(h)^2 * pi / 40000.0, (0.0, max(0.0, H_t))), QuadGKJL()).u
  #      [H_t, v_tot, sp_int(0.0), sp_int(1.3), sp_int(0.3 * H_t)]
  #  end |> stack

    tree_params = map(1:size(v_mat, 2)) do k
        H_t, v_tot, d0_m, dbh_m, d03_m = v_mat[:, k]
        function loss(p)
            (p[1] <= 0.02 || p[1] >= 0.99 || p[2] <= 0.02 || p[2] >= 0.99) && return 1e15
            prof = _eval_taper_cm(dbh_m, H_t, hip_coef, p[1], p[2])
            (prof.c0 <= prof.dw || prof.c1 >= 0.0) && return 1e15
            vp = _vol_cm(prof)
            vp <= 0.0 && return 1e15
            return (log(vp) - log(v_tot))^2 * 1e6 + (prof.c0 - d0_m)^2
        end
        res = optimize(loss, [0.55, 0.45], NelderMead(), Optim.Options(iterations=800))
        b_opt, c2_opt = clamp.(Optim.minimizer(res), 0.02, 0.99)
        vp = _vol_cm(_eval_taper_cm(dbh_m, H_t, hip_coef, b_opt, c2_opt))
        [b_opt, c2_opt, v_tot / vp]
    end |> stack


    D_fit = DataFrame(
        h = v_mat[1, :], dbh = v_mat[4, :], dRef = v_mat[4, :] .+ 1.3,
        v = v_mat[2, :], d03 = v_mat[5, :],
        b = tree_params[1, :], c2 = tree_params[2, :], r = tree_params[3, :]
    )
    D_fit.w = Float64.(0.99 .<= D_fit.r .<= 1.01)

    reg_b  = glm(@formula(b ~ inv(h) + log1p(dRef)), D_fit, Normal(), LogitLink(), wts=D_fit.w)
    reg_c2 = glm(@formula(c2 ~ log1p(h) + log1p(dRef)), D_fit, Normal(), LogitLink(), wts=D_fit.w)
    b_coef  = round.(coef(reg_b), digits=4)
    c2_coef = round.(coef(reg_c2), digits=4)

    # 5. Gütemaße sigma_v und sigma_d (99%-Quantilbereich der relativen Residuen)
    D_fit.bEst  = predict(reg_b)
    D_fit.c2Est = predict(reg_c2)
    est_vals = map(eachrow(D_fit)) do r
        prof = _eval_taper_cm(r.dbh, r.h, hip_coef, r.bEst, r.c2Est)
        (_vol_cm(prof), _d_at_h_cm(prof, 0.3 * r.h))
    end
    rv = D_fit.v ./ first.(est_vals)
    rd = D_fit.d03 ./ last.(est_vals)
    qv_l, qv_h = quantile(rv, [0.005, 0.995])
    qd_l, qd_h = quantile(rd, [0.005, 0.995])
    sigma_v = round(std(rv[qv_l .<= rv .<= qv_h]), digits=4)
    sigma_d = round(std(rd[qd_l .<= rd .<= qd_h]), digits=4)

    meta = Dict{String, Any}("species" => species_name, "source" => "$source (n = $(nrow(df)))")
    !isnothing(bark_source) && (meta["bark_source"] = bark_source)

    out = Dict{String, Any}(
        "meta"    => meta,
        "hip"     => hip_coef,
        "b"       => b_coef,
        "c2"      => c2_coef,
        "sigma_v" => sigma_v,
        "sigma_d" => sigma_d
    )
    !isnothing(bark) && (out["bark"] = bark)
    return out
end

#function save_taper_species(code::String, new_data::Dict, file::String = "../WienerWaldWachstumsModellE/data/paramsStemTaper.toml")
function save_taper_species(code::String, new_data::Dict, file::String = "paramsStemTaper.toml")
    mkpath(dirname(file))
    params = isfile(file) ? TOML.parsefile(file) : Dict{String, Any}()
    params[code] = new_data
    open(file, "w") do io
        TOML.print(io, params; sorted=true)
    end
end



# 1. Fichte (mit eigenen Rindenkoeffizienten)
piab = fit_taper_species(DF, 21;
    species_name = "Picea abies",
    bark         = [0.085149, 0.060934, -0.000228],
    bark_source  = "Rössler (2008)"
)
save_taper_species("PiAb", piab)

# 2. Tanne (verweist bei der Rinde dokumentiert auf Fichte!)
abal = fit_taper_species(DF, 22;
    species_name = "Abies alba",
    bark         = "PiAb"
)
save_taper_species("AbAl", abal)


res = fit_taper_species(DF, 23; species_name = "Pinus sylvestris", bark = [0.22802, 0.05882, -0.00018], bark_source  = "Rössler (2008)")
save_taper_species("PiSy", res)

species_list = [
    # Nadelbaumarten
    (24, "LaDe", "Larix decidua",        [0.32645, 0.08823, -0.00037], "Rössler (2008)"),
    (25, "PiSt", "Pinus strobus",        "PiSy",                         nothing),
    (26, "PsMe", "Pseudotsuga menziesii","PiAb",                         nothing),
    (27, "PiCe", "Pinus cembra",         "PiSy",                         nothing),
    (30, "PiNi", "Pinus nigra",          [0.24497, 0.09777, -0.00023], "Rössler (2008)"),

    # Laubbaumarten
    (41, "FaSy", "Fagus sylvatica",                                   [0.14369, 0.03212, 0.00001],  "Rössler (2008)"),
    (42, "QuSp", "Quercus petraea, Q. robur, Q. rubra",               [0.44374, 0.06808, -0.00024], "Rössler (2008)"),
    (43, "FrSp", "Fraxinus americana, F. excelsior",                  [0.37142, 0.05660, 0.00003],  "Rössler (2008)"),
    (44, "AcSp", "Acer campestre, A. platanoides, A. pseudoplatanus", [0.16565, 0.04456, 0.00002],  "Rössler (2008)"),
    (45, "PoTr", "Populus tremula",                                   "FaSy",                         nothing),
]

for (id, code, name, bark, b_src) in species_list
    try
        res = fit_taper_species(DF, id; species_name = name, bark = bark, bark_source = b_src)
        save_taper_species(code, res)
    catch e
        @warn "Konnte $code ($name, ID=$id) nicht fitten" exception=e
    end
end

