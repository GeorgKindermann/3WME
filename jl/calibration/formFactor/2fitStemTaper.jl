using DataFrames, CSV, CodecBzip2
using StatsBase, LsqFit, GLM, Interpolations, Integrals, Optim, LinearAlgebra, Random, TOML

DF = open("stembranchchwood_2024-04-25.txt.bz2", "r") do io
    stream = Bzip2DecompressorStream(io)
    CSV.read(stream, DataFrame, missingstring="NA")
end

num_cols = names(DF, Cols(:DBH, r"^DM", :D_coarsestemfinal, :D_top, :H_total, :L_coarsestem, :L_coarsestemfinal, :L_top))
for c in num_cols
    DF[!, c] = Union{Missing, Float64}[ismissing(v) ? missing : Float64(v) for v in DF[!, c]]
end

# ==============================================================================
# 1. HILFSFUNKTIONEN
# ==============================================================================

_plogis(x::Float64) = 1.0 / (1.0 + exp(-clamp(x, -30.0, 30.0)))

function _terminal_d(H::Float64, dt_max::Float64)
    dt_0 = min(0.1, 0.25 * dt_max)
    return H >= 1.3 ? dt_max : dt_0 + (dt_max - dt_0) * (1.0 - ((1.3 - H) / 1.3)^2)
end

_ref_d(dbh::Float64, H::Float64, dt_max::Float64) =
    H >= 1.3 ? max(dbh, _terminal_d(H, dt_max)) + 1.3 : _terminal_d(H, dt_max) + H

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

function _eval_taper_cm(dbh::Float64, H::Float64, hip_p::Vector{Float64}, b::Float64, c2::Float64, dt_max::Float64)
    dt   = _terminal_d(H, dt_max)
    dr   = _ref_d(dbh, H, dt_max)
    hw   = clamp(hip_p[1] * (1.0 + H)^hip_p[2] - hip_p[1], 0.01 * H, 0.85 * H)
    c2_l = clamp(c2, 0.08, 0.92)
    b_l  = clamp(b,  0.08, 0.92)

    if H <= 1.3 + 1e-6
        # Unterhalb (und exakt bei) 1.3 m: dr = c0 ist der Durchmesser am Boden (h = 0)
        c0    = max(dt + 1e-4, dr)
        denom = 1.0 + (b_l * hw) / (c2_l * (H - hw))
        a     = (c0 - dt) / (denom * (H - hw)^b_l)
        dw    = a * (H - hw)^b_l + dt
        sw    = -a * b_l * (H - hw)^(b_l - 1.0)
        c1    = sw / (c2_l * hw^(c2_l - 1.0))
    else
        # Oberhalb 1.3 m: fester Ankerpunkt in Brusthöhe (h1 = 1.3 m, d1 = DBH >= dt)
        h1 = 1.3
        d1 = max(dt + 1e-4, dr - 1.3)
        if h1 >= hw
            a  = (d1 - dt) / (H - h1)^b_l
            dw = a * (H - hw)^b_l + dt
            sw = -a * b_l * (H - hw)^(b_l - 1.0)
            c1 = sw / (c2_l * hw^(c2_l - 1.0))
            c0 = dw - c1 * hw^c2_l
        else
            omega = (b_l * hw) / (c2_l * (H - hw)) * (1.0 - (h1 / hw)^c2_l)
            dw    = (d1 + dt * omega) / (1.0 + omega)
            a     = (dw - dt) / (H - hw)^b_l
            sw    = -a * b_l * (H - hw)^(b_l - 1.0)
            c1    = sw / (c2_l * hw^(c2_l - 1.0))
            c0    = dw - c1 * hw^c2_l
        end
    end
    return (H=H, hw=hw, c0=c0, dw=dw, dt=dt, a=a, b=b_l, c1=c1, c2=c2_l)
end

function _vol_cm(p)
    F_low(h) = p.c0^2 * h + (2.0 * p.c0 * p.c1 * h^(p.c2 + 1.0)) / (p.c2 + 1.0) +
               (p.c1^2 * h^(2.0 * p.c2 + 1.0)) / (2.0 * p.c2 + 1.0)
    F_up(h)  = p.dt^2 * h - (2.0 * p.a * p.dt * (p.H - h)^(p.b + 1.0)) / (p.b + 1.0) -
               (p.a^2 * (p.H - h)^(2.0 * p.b + 1.0)) / (2.0 * p.b + 1.0)
    return (pi / 40000.0) * ((F_low(p.hw) - F_low(0.0)) + (F_up(p.H) - F_up(p.hw)))
end

_d_at_h_cm(p, h) = h <= p.hw ? p.c0 + p.c1 * h^p.c2 : p.a * (p.H - h)^p.b + p.dt

function _stratified_subsample(active::Vector{Int}, max_n::Int; seed::Int = 42)
    length(active) <= max_n && return active
    rng = MersenneTwister(seed)
    return sort!(sample(rng, active, max_n; replace=false))
end

function _fit_penalized_robust_logit(X::Matrix{Float64}, y::Vector{Float64}, base_w::Vector{Float64};
                                     lambda::Float64 = 0.01, n_iter::Int = 6)
    p = size(X, 2)
    w = copy(base_w)
    y_clip = clamp.(y, 0.08, 0.92)
    z = log.(y_clip ./ (1.0 .- y_clip))
    W_init = Diagonal(w)
    pen_init = Diagonal([0.0; fill(lambda, p - 1)])
    beta = (X' * W_init * X + pen_init) \ (X' * W_init * z)

    for _ in 1:n_iter
        loss(b) = begin
            pred = _plogis.(X * b)
            sse  = sum(w .* (y .- pred).^2)
            pen  = lambda * sum(b[2:end].^2)
            return sse + pen
        end
        res_opt = optimize(loss, beta, LBFGS(), Optim.Options(iterations=400))
        beta = Optim.minimizer(res_opt)

        res = y .- _plogis.(X * beta)
        active = base_w .> 0
        mad_val = median(abs.(res[active] .- median(res[active]))) * 1.4826
        mad_val < 1e-6 && break
        u = res ./ (4.685 * mad_val)
        tukey = ifelse.(abs.(u) .< 1.0, (1.0 .- u.^2).^2, 0.0)
        w = base_w .* tukey
        sum(w .> 0.1) < 15 && break
    end
    return beta
end

function _balanced_dbh_weights(dbh::Vector{Float64}, mask::BitVector)
    w = zeros(Float64, length(dbh))
    idx = findall(mask)
    isempty(idx) && return w
    bins = round.(dbh[idx] ./ 5.0)
    cnt  = countmap(bins)
    for (k, i) in enumerate(idx)
        w[i] = clamp(15.0 / (Float64(cnt[bins[k]])^0.7), 0.15, 8.0)
    end
    return w ./ mean(w[idx])
end

function _refine_vol_1pt(X_b::Matrix{Float64}, X_c2::Matrix{Float64},
                         dbh::Vector{Float64}, H::Vector{Float64}, v_ref::Vector{Float64},
                         hip_p::Vector{Float64}, dt_max::Float64,
                         b_init::Vector{Float64}, c2_init::Vector{Float64}, base_w::Vector{Float64};
                         lambda_scale::Float64 = 1.5, ridge_scale::Float64 = 2.0)
    nb = length(b_init)
    θ0 = vcat(b_init, c2_init)
    θ  = copy(θ0)
    w  = copy(base_w)
    active = findall(base_w .> 0.0)
    isempty(active) && return (b_init, c2_init)

    opt_idx   = _stratified_subsample(active, 3000)
    n_eff_opt = max(10.0, sum(base_w[opt_idx]))
    lambda    = lambda_scale / n_eff_opt
    ridge_w   = ridge_scale / n_eff_opt

    for _ in 1:2
        loss(p) = begin
            bp  = p[1:nb]
            c2p = p[nb+1:end]
            s = 0.0
            @inbounds for i in opt_idx
                wi = w[i]
                wi <= 0.0 && continue
                b_val  = _plogis(dot(@view(X_b[i, :]), bp))
                c2_val = _plogis(dot(@view(X_c2[i, :]), c2p))
                prof   = _eval_taper_cm(dbh[i], H[i], hip_p, b_val, c2_val, dt_max)
                vp     = _vol_cm(prof)
                err    = vp > 0.0 ? log(vp / v_ref[i]) : 2.0
                s     += wi * err^2
            end
            pen_anchor = lambda * sum((p .- θ0).^2)
            pen_ridge  = ridge_w * (sum(bp[2:end].^2) + sum(c2p[2:end].^2))
            return s + pen_anchor + pen_ridge
        end
        res_opt = optimize(loss, θ, LBFGS(), Optim.Options(iterations=150, f_reltol=1e-7))
        θ = Optim.minimizer(res_opt)

        bp, c2p = θ[1:nb], θ[nb+1:end]
        errs = [log(max(1e-8, _vol_cm(_eval_taper_cm(dbh[i], H[i], hip_p, _plogis(dot(@view(X_b[i, :]), bp)), _plogis(dot(@view(X_c2[i, :]), c2p)), dt_max))) / v_ref[i]) for i in active]
        mad_v = median(abs.(errs .- median(errs))) * 1.4826
        mad_v < 1e-6 && break
        for (k, i) in enumerate(active)
            u = errs[k] / (4.685 * mad_v)
            w[i] = base_w[i] * (abs(u) < 1.0 ? (1.0 - u^2)^2 : 0.0)
        end
    end
    return (θ[1:nb], θ[nb+1:end])
end

# ==============================================================================
# 2. HAUPTFUNKTION ZUM FITTEN EINER BAUMART (1-PUNKT FÜR SIMULATOR)
# ==============================================================================

function fit_taper_species(DF::DataFrame, species_id::Int;
                            species_name::String,
                            dt_max::Float64 = 0.8,
                            source::String = "Didion et al. (2024)",
                            bark::Union{Vector{Float64}, String, Nothing} = nothing,
                            bark_source::Union{String, Nothing} = nothing)

    println("=== Fitting $species_name (ID = $species_id, dt_max = $dt_max cm) ===")
    req_cols = [:TreeSpecies, :H_total, :DBH, :L_coarsestem, :L_coarsestemfinal, :L_top]
    df = filter(DF) do r
        all(!ismissing(r[c]) for c in req_cols) &&
        r.TreeSpecies == species_id &&
        r.H_total >= 15 &&
        r.DBH > 0
    end

    # Ausreißer-Vorfilterung (Schlankheitsgrad H/D in)
    df = filter(df) do r
        hd = (r.H_total / 10.0) / (r.DBH / 1000.0)
        25.0 <= hd <= 250.0
    end

    h_grid = [-1.0; 0.0; 0.65; 1.0; 1.3; 3.0:2.0:53.0]
    ht = df[:, [:H_total, :L_coarsestem, :L_coarsestemfinal, :L_top]]
    ht.hc = ht.L_coarsestem .- ht.L_coarsestemfinal ./ 2.0
    ht.ht = ht.L_coarsestem .+ ht.L_top ./ 2.0
    ht = disallowmissing(ht[:, [:hc, :L_coarsestem, :ht, :H_total]]) ./ 10.0

    d = df[:, Cols(:DBH, r"^DM", :D_coarsestemfinal, :D_top)] ./ 10.0
    d.DBH = disallowmissing(d.DBH)
    allowmissing!(d, [:D_coarsestemfinal, :D_top])
    replace!(d.D_coarsestemfinal, 0.0 => missing)
    replace!(d.D_top, 0.0 => missing)
    insertcols!(d, :D_top, :d7 => 7.0)
    d.dw .= dt_max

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
      Union{Missing, Float64}[missing, missing, missing]
    end
  end |> stack
  
  d0[1, findall(coalesce.(d0[1, :] ./ d0[3, :] .> 3.0, false))] .= missing
  d0[2, findall(coalesce.(d0[2, :] ./ d0[3, :] .> 2.0, false))] .= missing
  d00 = copy(d0)
  
  D0 = disallowmissing(dropmissing(DataFrame(dbh=d00[3, :], d0=d00[2, :], h=ht.H_total, dD=d00[3, :])))
  if nrow(D0) >= 10
    D0.s = max.(0.001, (D0.d0 .- D0.dbh) ./ 130.0 .- 0.015)
    reg_d0 = glm(@formula(s ~ inv(h) + inv(dD)), D0, Gamma(), LogLink())
    s_d0 = predict(reg_d0, DataFrame(dD=d.DBH, h=ht.H_total))
  else
    s_d0 = fill(0.02, nrow(ht))
  end
  d0[2, :] .= d.DBH .+ (s_d0 .+ 0.015) .* 130.0

    # 2. GLM für d0 und d(-1) (geschützt gegen fehlende Messungen unter 1.3 m)
    D0 = disallowmissing(dropmissing(DataFrame(dbh=d00[3, :], d0=d00[2, :], h=ht.H_total, dD=d00[3, :])))
    if nrow(D0) >= 10
        D0.s = max.(0.001, (D0.d0 .- D0.dbh) ./ 130.0 .- 0.015)
        reg_d0 = glm(@formula(s ~ inv(h) + inv(dD)), D0, Gamma(), LogLink())
        s_d0 = predict(reg_d0, DataFrame(dD=d.DBH, h=ht.H_total))
    else
        s_d0 = fill(0.02, nrow(ht))
    end
    d0[2, :] .= d.DBH .+ (s_d0 .+ 0.015) .* 130.0

    Dm1 = disallowmissing(dropmissing(DataFrame(dbh=d00[3, :], d0=d00[2, :], dm1=d00[1, :], h=ht.H_total)))
    if nrow(Dm1) >= 10
        Dm1.s = max.(0.001, (Dm1.dm1 .- Dm1.dbh) ./ 230.0 .- (Dm1.d0 .- Dm1.dbh) ./ 130.0)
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

  d.d0  = min.(d.d0,  max.(d.DBH .* 2.2, d.DBH .+ 15.0))
  d.du1 = min.(d.du1, max.(d.DBH .* 2.8, d.DBH .+ 25.0))

    # 3. Glättung und Inflexionspunkt H_ip (mit biologisch plausiblen Grenzen)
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

    min_n = max(10, min(100, nrow(df) ÷ 5))
    t1 = combine(groupby(DataFrame(h=round.(raw_slopes[:, 3] .* 2.5, digits=1) ./ 2.5, s=raw_slopes[:, 1], w=raw_slopes[:, 2]), :h, sort=true),
                 [:s, :w] => ((s, w) -> [[quantile(s, weights(w), [0.025, 0.975]); length(s)]]) => [:l, :u, :n])
    filter!(:n => >(min_n), t1)
    env_s_lo = linear_interpolation(t1.h, t1.l, extrapolation_bc=Line())
    env_s_hi = linear_interpolation(t1.h, t1.u, extrapolation_bc=Line())

    t2 = subset(DataFrame(h=round.(raw_slopes[:, 6] .* 2.5, digits=1) ./ 2.5, s=raw_slopes[:, 4], w=raw_slopes[:, 5]), All() .=> ByRow(!isnan))
    t2 = combine(groupby(t2, :h, sort=true), [:s, :w] => ((s, w) -> [[quantile(s, weights(w), [0.025, 0.975]); length(s)]]) => [:l, :u, :n])
    filter!(:n => >(min_n), t2)
    env_ds_lo = linear_interpolation(t2.h, t2.l, extrapolation_bc=Line())
    env_ds_hi = linear_interpolation(t2.h, t2.u, extrapolation_bc=Line())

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
    valid_wp  = .!ismissing.(wp) .& .!isnan.(wp)
    H_valid   = ht.H_total[valid_wp]
    Hip_valid = Float64.(wp[valid_wp]) .* H_valid

    loss_hip(p) = begin
        a_t, b_t = p[1], p[2]
        (a_t < 0.15 || a_t > 8.0 || b_t < 0.15 || b_t > 0.95) && return 1e15
        (a_t * b_t > 0.85) && return 1e15
        hw_35 = a_t * (1.0 + 35.0)^b_t - a_t
        (hw_35 < 1.2 || hw_35 > 7.0) && return 1e15
        pred = a_t .* (1.0 .+ H_valid).^b_t .- a_t
        return sum((Hip_valid .- pred).^2)
    end
    res_hip  = optimize(loss_hip, [1.5, 0.35], NelderMead(), Optim.Options(iterations=1200))
    hip_coef = round.(Optim.minimizer(res_hip), digits=4)

    # 4. Referenz-Volumina & Baum-spezifische (b, c2) Optimierung
    v_mat = map(smoothed, Float64.(d.DBH)) do T, dbh_meas
        sp_int = interpolate(T.h, T.d, SteffenMonotonicInterpolation())
        H_t = T.h[end]
        v_tot = solve(IntegralProblem((h, p) -> sp_int(h)^2 * pi / 40000.0, (0.0, max(0.0, H_t))), QuadGKJL()).u
        dbh_val = H_t >= 1.3 ? sp_int(1.3) : dbh_meas
        [H_t, v_tot, sp_int(0.0), dbh_val, sp_int(clamp(0.3 * H_t, T.h[1], H_t))]
    end |> stack

  f_unecht    = v_mat[2, :] ./ ((pi / 40000.0) .* (v_mat[4, :].^2) .* v_mat[1, :])
  valid_trees = f_unecht .<= 1.1
  v_mat       = v_mat[:, valid_trees]

    tree_params = map(1:size(v_mat, 2)) do k
        H_t, v_tot, d0_m, dbh_m, _ = v_mat[:, k]
        function loss(p)
            (p[1] <= 0.08 || p[1] >= 0.92 || p[2] <= 0.08 || p[2] >= 0.92) && return 1e15
            prof = _eval_taper_cm(dbh_m, H_t, hip_coef, p[1], p[2], dt_max)
            (prof.c0 <= prof.dw || prof.c1 >= 0.0) && return 1e15
            vp = _vol_cm(prof)
            vp <= 0.0 && return 1e15
            return (log(vp) - log(v_tot))^2 * 1e6 + (prof.c0 - d0_m)^2
        end
        res = optimize(loss, [0.55, 0.45], NelderMead(), Optim.Options(iterations=700))
        b_opt, c2_opt = clamp.(Optim.minimizer(res), 0.08, 0.92)
        vp = _vol_cm(_eval_taper_cm(dbh_m, H_t, hip_coef, b_opt, c2_opt, dt_max))
        [b_opt, c2_opt, v_tot / vp]
    end |> stack

    D_fit = DataFrame(
        h = v_mat[1, :], dbh = v_mat[4, :], dRef = _ref_d.(v_mat[4, :], v_mat[1, :], dt_max),
        v = v_mat[2, :], d03 = v_mat[5, :],
        q03 = v_mat[5, :] ./ max.(1.0, v_mat[4, :]),
        b = tree_params[1, :], c2 = tree_params[2, :], r = tree_params[3, :]
    )
    valid_q03 = 0.45 .<= D_fit.q03 .<= 1.15
    bal_w     = _balanced_dbh_weights(D_fit.dbh, valid_q03)
    w_init    = bal_w .* Float64.(0.96 .<= D_fit.r .<= 1.04)
    n_eff     = max(10.0, sum(w_init .> 0))

    X_b  = hcat(ones(nrow(D_fit)), 1.0 ./ max.(1.3, D_fit.h), log1p.(D_fit.dRef))
    X_c2 = hcat(ones(nrow(D_fit)), log1p.(D_fit.h), log1p.(D_fit.dRef))

    #b_init  = _fit_penalized_robust_logit(X_b,  D_fit.b,  w_init; lambda = 15.0 / n_eff)
    #c2_init = _fit_penalized_robust_logit(X_c2, D_fit.c2, w_init; lambda = 15.0 / n_eff)
    lam_1pt = n_eff < 100.0 ? (150.0 / n_eff) : (15.0 / n_eff)
    b_init  = _fit_penalized_robust_logit(X_b,  D_fit.b,  w_init; lambda = lam_1pt)
    c2_init = _fit_penalized_robust_logit(X_c2, D_fit.c2, w_init; lambda = lam_1pt)

    # Direkte Verfeinerung auf dem relativen Volumenfehler + adaptive Ridge-Penalty
    b_ref, c2_ref = _refine_vol_1pt(X_b, X_c2, D_fit.dbh, D_fit.h, D_fit.v, hip_coef, dt_max,
                                    b_init, c2_init, bal_w; lambda_scale = 1.5, ridge_scale = 2.0)
    b_coef  = round.(b_ref,  digits=4)
    c2_coef = round.(c2_ref, digits=4)

    # 5. Gütemaße sigma_v und sigma_d (99%-Quantilbereich der relativen Residuen)
    D_eval = D_fit[valid_q03, :]
    X_b_ev  = hcat(ones(nrow(D_eval)), 1.0 ./ max.(1.3, D_eval.h), log1p.(D_eval.dRef))
    X_c2_ev = hcat(ones(nrow(D_eval)), log1p.(D_eval.h), log1p.(D_eval.dRef))
    D_eval.bEst  = _plogis.(X_b_ev  * b_coef)
    D_eval.c2Est = _plogis.(X_c2_ev * c2_coef)

    est_vals = map(eachrow(D_eval)) do r
        prof = _eval_taper_cm(r.dbh, r.h, hip_coef, r.bEst, r.c2Est, dt_max)
        (_vol_cm(prof), _d_at_h_cm(prof, 0.3 * r.h))
    end
    rv = D_eval.v ./ first.(est_vals)
    rd = D_eval.d03 ./ last.(est_vals)
    qv_l, qv_h = quantile(rv, [0.005, 0.995])
    qd_l, qd_h = quantile(rd, [0.005, 0.995])
    sigma_v = round(std(rv[qv_l .<= rv .<= qv_h]), digits=4)
    sigma_d = round(std(rd[qd_l .<= rd .<= qd_h]), digits=4)

    meta = Dict{String, Any}("species" => species_name, "source" => "$source (n = $(nrow(D_eval)))")
    !isnothing(bark_source) && (meta["bark_source"] = bark_source)

    out = Dict{String, Any}(
        "meta"    => meta,
        "dt_max"  => dt_max,
        "hip"     => hip_coef,
        "b"       => b_coef,
        "c2"      => c2_coef,
        "sigma_v" => sigma_v,
        "sigma_d" => sigma_d
    )
    !isnothing(bark) && (out["bark"] = bark)
    return out
end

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
    dt_max       = 0.80,
    bark         = [0.085149, 0.060934, -0.000228],
    bark_source  = "Rössler (2008)"
)
save_taper_species("PiAb", piab)

# 2. Tanne (verweist bei der Rinde dokumentiert auf Fichte!)
abal = fit_taper_species(DF, 22;
    species_name = "Abies alba",
    dt_max       = 0.80,
    bark         = "PiAb"
)
save_taper_species("AbAl", abal)

res = fit_taper_species(DF, 23; species_name = "Pinus sylvestris", dt_max = 0.80,
                        bark = [0.22802, 0.05882, -0.00018], bark_source = "Rössler (2008)")
save_taper_species("PiSy", res)

species_list = [
    # Bestehende Arten
    (24, "LaDe", "Larix decidua",         0.70, [0.32645, 0.08823, -0.00037], "Rössler (2008)"),
    (25, "PiSt", "Pinus strobus",         0.80, "PiSy",                         nothing),
    (26, "PsMe", "Pseudotsuga menziesii", 0.80, "PiAb",                         nothing),
    (27, "PiCe", "Pinus cembra",          0.80, "PiSy",                         nothing),
    (30, "PiNi", "Pinus nigra",           0.80, [0.24497, 0.09777, -0.00023], "Rössler (2008)"),
    (41, "FaSy", "Fagus sylvatica",       0.35, [0.14369, 0.03212, 0.00001],  "Rössler (2008)"),
    (42, "QuSp", "Quercus petraea, Q. robur, Q. rubra",               0.50, [0.44374, 0.06808, -0.00024], "Rössler (2008)"),
    (43, "FrSp", "Fraxinus americana, F. excelsior",                  0.50, [0.37142, 0.05660, 0.00003],  "Rössler (2008)"),
    (44, "AcSp", "Acer campestre, A. platanoides, A. pseudoplatanus", 0.40, [0.16565, 0.04456, 0.00002],  "Rössler (2008)"),
    (45, "PoTr", "Populus tremula",       0.35, "FaSy",                         nothing),
    (28, "PiMu", "Pinus mugo",            0.80, "PiSy",                         nothing),
    (31, "AbGr", "Abies grandis",         0.80, "PiAb",                         nothing),
    (32, "ChSp", "Chamaecyparis",         0.80, "PiAb",                         nothing),
    (34, "ThPl", "Thuja plicata",         0.80, "PiAb",                         nothing),
    (46, "CaSa", "Castanea sativa",       0.45, "QuSp",                         nothing),
    (47, "BePe", "Betula pendula",        0.35, [0.16049, 0.05482, -0.00004], "Rössler (2008)"),
    (48, "JuRe", "Juglans regia",         0.45, "FrSp",                         nothing),
]

for (id, code, name, dt_max, bark, b_src) in species_list
    try
        res = fit_taper_species(DF, id; species_name = name, dt_max = dt_max, bark = bark, bark_source = b_src)
        save_taper_species(code, res)
    catch e
        @warn "Konnte $code ($name, ID=$id) nicht fitten" exception=e
    end
end
