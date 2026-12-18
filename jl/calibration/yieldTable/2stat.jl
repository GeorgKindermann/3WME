using CSV, DataFrames, CodecXz, LsqFit, Plots, GLM, Statistics, TOML

DF = open("yield_tables.csv.xz", "r") do io
  stream = XzDecompressorStream(io)
  CSV.read(stream, DataFrame)
end

# Levakovic159
modelLevakovic(age, p) = p[1] .* (1.0 .+ p[2] .* age .^ p[3]) .^ p[4]

function coefPerSi(df; p0 = [50.0, 0.8, -1.5, -2.0], ageScale = 100., what = :dominant_height)
  lower = [0.0, 1e-6, -10.0, -10.0]
  upper = [Inf, Inf,  -1e-6, -1e-6]
  map(sort!(unique(df.yield_class))) do yc
    d = filter(:yield_class => ==(yc), df, view = true)
    d = d[!, [:age, what]] |> dropmissing
    fit = curve_fit(modelLevakovic, d.age ./ ageScale, d[!, what], p0; lower=lower, upper=upper)
    p = coef(fit)
    denom = p[2] * max(p[3] * p[4] - 1.0, 1e-5)
    tOpt = (1.0 / denom) ^ (1.0 / p[3])
    hOpt = modelLevakovic(tOpt, p)
    maxAvgGrowth = hOpt / (tOpt * ageScale)
    h100 = modelLevakovic(100. / ageScale, p)
    [yc; p; tOpt * ageScale; hOpt; maxAvgGrowth; h100]
  end |> stack
end

function plotSingle(d, c; ageScale = 100., what = :dominant_height)
  scatter(d.age, d[!,what])
  t = 0:maximum(d.age)
  for i in 1:size(c)[2]
    plot!(t, modelLevakovic(t ./ ageScale, c[2:5,i]))
  end
  current()
end

function plotGen(d, fit; what = :dominant_height)
    p_plot = scatter(d.age, d[!, what], 
        color = :black, 
        alpha = 0.4, 
        markersize = 3.5, 
        marker = :circle, 
        fillalpha = 0,        
        markerstrokewidth = 1,
        xlabel = "Stand age [years]",
        ylabel = "Dominant stand height [m]",
        label = "",
        grid = false
    )
    t = 0:maximum(d.age)
    for si in sort(unique(d.h100))
        X_plot = hcat(collect(t), fill(si, length(t)))
        y_pred = model(X_plot, coef(fit))
        
        plot!(p_plot, t, y_pred, color = :black, linewidth = 1.5, label = "")
    end
    return p_plot
end

D = filter(:id => ==(2), DF, view = true)  # Marschall: Fichte Bayern
d = D[!, [:yield_class, :age, :dominant_height]] |> dropmissing
c = coefPerSi(d)
leftjoin!(d, DataFrame(yield_class = c[1,:], h100 = c[9,:]), on = :yield_class)
round.(c, digits=2)
plotSingle(d, c)
plot([plot(c[9,:], c[i,:]) for i in 2:5]..., layout = (2, 2))

df = DataFrame(collect(c[[9; 3:5],:]'), [:h100,:p2,:p3,:p4])

[mean(df[:,i]) for i in 2:4]
fitP3 = lm(@formula(log(-p3) ~ log(h100)), df)

p0 = [mean(df.p2); coef(fitP3); mean(df.p4)]
function model(X, p)
  age = X[:, 1] ./ 100.0
  SI = X[:, 2]
  p2 = p[1]
  p3 = -exp.(p[2]) .* SI.^p[3]
  p4 = p[4]
  tRef = 100. ./ 100.
  p1_denom = @. (1.0 + p2 * tRef^p3) ^ p4
  p1 = @. SI / p1_denom
  @. p1 * (1.0 + p2 * age^p3) ^ p4
end
fit = curve_fit(model, Matrix(d[!, [:age, :h100]]), d.dominant_height, p0)
p_h100 = copy(coef(fit))
p_h100[2] = -exp(p_h100[2])
confidence_interval(fit, 0.05)
plotGen(d, fit)
#savefig("/tmp/heightGrowthFan.pdf")

d = D[!, [:average_height, :dominant_height]] |> dropmissing
scatter(d.dominant_height, d.average_height ./ d.dominant_height)
model(h, p) = 1.0 .- p[1] ./ (1.0 .+ p[2] .* h)
fit = curve_fit(model, d.dominant_height, d.average_height ./ d.dominant_height, [.7, .2], lower = [0.0, 0.0], upper = [1.0, Inf])
plot!(x -> model(x, coef(fit)), 0, maximum(d.dominant_height), linewidth=2)
p_ratio = coef(fit)

d = D[!, [:dominant_height, :total_growth_performance, :volume_per_ha]] |> dropmissing
scatter(d.dominant_height, d.total_growth_performance, axis=:log)
scatter(d.dominant_height, d.total_growth_performance)
scatter!(d.dominant_height, d.volume_per_ha)
@. model(x, p) = p[1] * x^p[2]
fitGv = curve_fit(model, d.dominant_height, d.total_growth_performance, [1.5, 2.])
p_gwl = coef(fitGv)
plot!(x -> model(x, coef(fitGv)), linewidth=2)
fitV = curve_fit(model, d.dominant_height, d.volume_per_ha, [1.5, 2.])
p_vol = coef(fitV)
plot!(x -> model(x, coef(fitV)), linewidth=2)

d = D[!, [:yield_class, :dbh, :age]] |> dropmissing
leftjoin!(d, DataFrame(yield_class = c[1,:], h100 = c[9,:]), on = :yield_class)
d.dr = d.dbh .+ 1.3
scatter(d.age, d.dr, xlim=(0,400))
#@. model(X, p) = p[1] * X[:,2]^p[2] * X[:,1]^(p[3] + p[4] * X[:,2])
#fit = curve_fit(model, Matrix(d[!, [:age, :h100]]), d.dr, [0.0004, 2.0, 1.17, -0.007])
#@. model(X, p) = p[1] * X[:,2]^p[2] * (1 - exp(-p[3] * X[:,1]))^(p[4] + p[5] / X[:,2])
#fit = curve_fit(model, Matrix(d[!, [:age, :h100]]), d.dr, [160.0, 0.28, 0.0008, 0.69, 9.0])
@. model(X, p) = p[1] * X[:,1] ^ p[2] * X[:,2] ^ p[3]
fit = curve_fit(model, Matrix(d[!, [:age, :h100]]), d.dr, [.02, 1., 1.])
p_dbh = coef(fit)
for h in sort(unique(d.h100))
    plot!(x -> model([x h], coef(fit))[1], linewidth=2, label="")
end
current()
for h in 5:5:40
    plot!(x -> model([x h], coef(fit))[1], linewidth=2, label="")
end
current()
scatter(d.age, residuals(fit), zcolor = d.h100)


# 1. Höhenfächer-Wrapper (:p2, :p3 oder :const)
function fit_height(D, type::Symbol)
    d = D[!, [:yield_class, :age, :dominant_height]] |> dropmissing
    c = coefPerSi(d)
    leftjoin!(d, DataFrame(yield_class = c[1,:], h100 = c[9,:]), on = :yield_class)
    df = DataFrame(collect(c[[9; 3:5],:]'), [:h100,:p2,:p3,:p4])

    if type == :p2
        p0 = [coef(lm(@formula(log(p2) ~ log(h100)), df)); mean(df.p3); mean(df.p4)]
        m = (X, p) -> begin
            age, SI = X[:, 1] ./ 100.0, X[:, 2]
            p2 = exp.(p[1]) .* SI .^ p[2]
            p1 = SI ./ ((1.0 .+ p2 .* 1.0 .^ p[3]) .^ p[4])
            p1 .* (1.0 .+ p2 .* age .^ p[3]) .^ p[4]
        end
        lower = [-Inf, -Inf, -10.0, -10.0]
        upper = [Inf,  Inf,  -1e-6, -1e-6]
        p_fit = coef(curve_fit(m, Matrix(d[!, [:age, :h100]]), d.dominant_height, p0; lower=lower, upper=upper))
        
        p_out = copy(p_fit)
        p_out[1] = exp(p_out[1])

    elseif type == :p3
        p0 = [mean(df.p2); coef(lm(@formula(log(-p3) ~ log(h100)), df)); mean(df.p4)]
        m = (X, p) -> begin
            age, SI = X[:, 1] ./ 100.0, X[:, 2]
            p3 = -exp.(p[2]) .* SI .^ p[3]
            p1 = SI ./ ((1.0 .+ p[1] .* 1.0 .^ p3) .^ p[4])
            p1 .* (1.0 .+ p[1] .* age .^ p3) .^ p[4]
        end
        lower = [1e-6, -Inf, -Inf, -10.0]
        upper = [Inf,  Inf,  Inf,  -1e-6]
        p_fit = coef(curve_fit(m, Matrix(d[!, [:age, :h100]]), d.dominant_height, p0; lower=lower, upper=upper))
        
        p_out = copy(p_fit)
        p_out[2] = -exp(p_out[2])

    elseif type == :const
        p0 = [mean(df[:,i]) for i in 2:4]
        m = (X, p) -> begin
            age, SI = X[:, 1] ./ 100.0, X[:, 2]
            p1 = SI ./ ((1.0 .+ p[1] .* 1.0 .^ p[2]) .^ p[3])
            p1 .* (1.0 .+ p[1] .* age .^ p[2]) .^ p[3]
        end
        lower = [1e-6, -10.0, -10.0]
        upper = [Inf,  -1e-6, -1e-6]
        p_fit = coef(curve_fit(m, Matrix(d[!, [:age, :h100]]), d.dominant_height, p0; lower=lower, upper=upper))
        p_out = copy(p_fit)
    else
        error("Unbekannter Typ: $type (nutze :p2, :p3 oder :const)")
    end

    # Kontrollplot nutzt p_fit (vor der exp-Umrechnung!)
    plt = scatter(d.age, d.dominant_height, alpha=0.4, color=:black, label="Daten", xlabel="Alter", ylabel="Oberhöhe [m]")
    t = 0:maximum(d.age)
    for si in sort(unique(d.h100))
        plot!(plt, t, m(hcat(collect(t), fill(si, length(t))), p_fit), color=:black, lw=1.5, label="")
    end
    display(plt)

    return Dict("type" => String(type), "p" => vec(p_out)), c
end

# 2. Mittelhöhen-Verhältnis-Wrapper (:hyperbolic, :logit, :weibull, :cloglog, :exp, :fixed_hyp)
function fit_hm_ratio(D, type::Symbol; min_ratio = 0.0, min_h = 0.0)
    d = D[!, [:average_height, :dominant_height]] |> dropmissing
    filter!(row -> (row.average_height / row.dominant_height > min_ratio) && (row.dominant_height > min_h), d)
    y = d.average_height ./ d.dominant_height

    if type == :hyperbolic
        m = (h, p) -> @. 1.0 - p[1] / (1.0 + p[2] * h)
        fit = curve_fit(m, d.dominant_height, y, [0.7, 0.2]; lower=[0.0, 0.0], upper=[1.0, Inf])
        p_out = coef(fit)
    elseif type == :fixed_hyp # Spezialfall wie Robinie: 1 - 0.4 / (1 + p*h)
        m = (h, p) -> @. 1.0 - 0.4 / (1.0 + p[1] * h)
        fit = curve_fit(m, d.dominant_height, y, [1.0]; lower=[0.0])
        p_out = [0.4; coef(fit)]
        type = :hyperbolic # Wird in TOML sauber als "hyperbolic" gespeichert!
    elseif type == :logit
        m = (h, p) -> @. 1.0 / (1.0 + exp(-(p[1] + p[2] * h)))
        fit = curve_fit(m, d.dominant_height, y, [0.7, 0.2])
        p_out = coef(fit)
    elseif type == :weibull
        m = (h, p) -> @. 1.0 - (1.0 - p[1]) * exp(-p[2] * h ^ p[3])
        fit = curve_fit(m, d.dominant_height, y, [0.82, 1e-6, 4.0]; lower=[0.0, 0.0, 1.0], upper=[0.95, Inf, 10.0])
        p_out = coef(fit)
    elseif type == :cloglog
        m = (h, p) -> @. 1.0 - exp(-exp(p[1] + p[2] * h))
        fit = curve_fit(m, d.dominant_height, y, [-0.15, 0.065])
        p_out = coef(fit)
    elseif type == :exp
        m = (h, p) -> @. 1.0 - p[1] * exp(-p[2] * h)
        fit = curve_fit(m, d.dominant_height, y, [0.7, 0.2]; lower=[0.0, 0.0], upper=[1.0, Inf])
        p_out = coef(fit)
    else
        error("Unbekannter Typ: $type")
    end

    plt = scatter(d.dominant_height, y, label="Daten", xlabel="Oberhöhe [m]", ylabel="hm / ho")
    plot!(plt, x -> m(x, p_out), 0, maximum(d.dominant_height), lw=2, label=String(type))
    display(plt)

    return Dict("type" => String(type), "p" => vec(p_out))
end

# 3. Potenzgesetz-Wrapper für GWL und Vorrat (inkl. optionalem min_h-Filter wie bei Kiefer)
function fit_power(D, col::Symbol; min_h = 0.0)
    d = D[!, [:dominant_height, col]] |> dropmissing
    filter!(:dominant_height => >(min_h), d)
    
    m = (x, p) -> @. p[1] * x ^ p[2]
    fit = curve_fit(m, d.dominant_height, d[!, col], [1.5, 2.0])
    p_out = coef(fit)

    plt = scatter(d.dominant_height, d[!, col], label=String(col), xlabel="Oberhöhe [m]", ylabel=String(col))
    plot!(plt, x -> m(x, p_out), 0, maximum(d.dominant_height), lw=2, label="Potenz-Fit")
    display(plt)

    return Dict("p" => vec(p_out))
end

# 4. Durchmesser-Wrapper (inkl. optionalem max_age-Filter wie bei Kiefer/Zirbe/Birke)
function fit_dbh(D, c; max_age = Inf)
    d = D[!, [:yield_class, :dbh, :age]] |> dropmissing
    filter!(:age => <(max_age), d)
    leftjoin!(d, DataFrame(yield_class = c[1,:], h100 = c[9,:]), on = :yield_class)
    d.dr = d.dbh .+ 1.3

    m = (X, p) -> @. p[1] * (X[:,1] ^ p[2]) * (X[:,2] ^ p[3])
    fit = curve_fit(m, Matrix(d[!, [:age, :h100]]), d.dr, [0.02, 1.0, 1.0])
    p_out = coef(fit)

    plt = scatter(d.age, d.dr, xlim=(0, max(400, maximum(d.age))), label="Daten", xlabel="Alter", ylabel="dr [cm]")
    for h in sort(unique(d.h100))
        plot!(plt, x -> m([x h], p_out)[1], lw=2, label="")
    end
    display(plt)

    return Dict("p" => vec(p_out))
end

function save_species_params(species_code::String, new_data::Dict, file::String = "paramsYieldTableMode.toml")
  mkpath(dirname(file))
  params = isfile(file) ? TOML.parsefile(file) : Dict{String, Any}()
  existing = get(params, species_code, Dict{String, Any}())
  params[species_code] = merge(existing, new_data)
  open(file, "w") do io
    TOML.print(io, params; sorted=true)
  end
end

function combineParams(species::String, source::String)
  Dict(
    "meta" => Dict("species" => species, "source" => source),
    "h" => h_dict, "hm" => hm_dict, "gwl" => gwl_dict, "stock" => vol_dict, "d" => dbh_dict)
end

# ==============================================================================
# 1. FICHTE BAYERN (Picea abies - PiAb)
# ==============================================================================
D = filter(:id => ==(2), DF, view = true)
h_dict, c = fit_height(D, :p3)
hm_dict   = fit_hm_ratio(D, :hyperbolic)
gwl_dict  = fit_power(D, :total_growth_performance)
vol_dict  = fit_power(D, :volume_per_ha)
dbh_dict  = fit_dbh(D, c)

save_species_params("PiAb", combineParams("Picea abies", "Marschall Fichte Bayern"))


# ==============================================================================
# 2. BUCHE BRAUNSCHWEIG (Fagus sylvatica - FaSy)
# ==============================================================================
D = filter(:id => ==(10), DF, view = true)
h_dict, c = fit_height(D, :p2)
hm_dict   = fit_hm_ratio(D, :logit)
gwl_dict  = fit_power(D, :total_growth_performance)
vol_dict  = fit_power(D, :volume_per_ha)
dbh_dict  = fit_dbh(D, c)

save_species_params("FaSy", combineParams("Fagus sylvatica", "Marschall Buche Braunschweig"))


# ==============================================================================
# 3. DOUGLASIE BW (Pseudotsuga menziesii - PsMe) -> Sonderfall ohne dominant_height
# ==============================================================================
D_doug = copy(filter(:id => ==(7), DF))
D_doug.dominant_height = D_doug.average_height

h_dict, c = fit_height(D_doug, :p2)
hm_dict   = Dict("type" => "none", "p" => [])
gwl_dict  = fit_power(D_doug, :total_growth_performance)
vol_dict  = fit_power(D_doug, :volume_per_ha)
dbh_dict  = fit_dbh(D_doug, c)

save_species_params("PsMe", combineParams("Pseudotsuga menziesii", "Marschall Douglasie BW"))


# ==============================================================================
# 4. ROBINIE UNGARN (Robinia pseudoacacia - RoPs) -> GWL aus dGZ berechnet
# ==============================================================================
D_rob = copy(filter(:id => ==(182), DF))
D_rob.total_growth_performance = parse.(Float64, D_rob.mean_annual_increment) .* D_rob.age

h_dict, c = fit_height(D_rob, :const)
hm_dict   = fit_hm_ratio(D_rob, :fixed_hyp) # Speichert [0.4, p] als "hyperbolic"
gwl_dict  = fit_power(D_rob, :total_growth_performance)
vol_dict  = fit_power(D_rob, :volume_per_ha)
dbh_dict  = fit_dbh(D_rob, c)

save_species_params("RoPs", combineParams("Robinia pseudoacacia", "Fatermési Táblák"))


# ==============================================================================
# 5. TANNE WÜRTTEMBERG (Abies alba - AbAl)
# ==============================================================================
D = filter(:id => ==(6), DF, view = true)
h_dict, c = fit_height(D, :p2)
hm_dict   = fit_hm_ratio(D, :weibull)
gwl_dict  = fit_power(D, :total_growth_performance)
vol_dict  = fit_power(D, :volume_per_ha)
dbh_dict  = fit_dbh(D, c)

save_species_params("AbAl", combineParams("Abies alba", "Marschall Tanne Württemberg"))


# ==============================================================================
# 6. LÄRCHE SCHWEIZ (Larix decidua - LaDe)
# ==============================================================================
D = filter(:id => ==(8), DF, view = true)
h_dict, c = fit_height(D, :p2)
hm_dict   = fit_hm_ratio(D, :cloglog)
gwl_dict  = fit_power(D, :total_growth_performance)
vol_dict  = fit_power(D, :volume_per_ha)
dbh_dict  = fit_dbh(D, c)

save_species_params("LaDe", combineParams("Larix decidua", "Marschall Lärche Schweiz"))


# ==============================================================================
# 7. KIEFER LITSCHAU (Pinus sylvestris - PiSy)
# ==============================================================================
D = filter(:id => ==(9), DF, view = true)
h_dict, c = fit_height(D, :p3)
hm_dict   = fit_hm_ratio(D, :logit; min_h = 14.0)
gwl_dict  = fit_power(D, :total_growth_performance; min_h = 20.0)
vol_dict  = fit_power(D, :volume_per_ha)
dbh_dict  = fit_dbh(D, c)

save_species_params("PiSy", combineParams("Pinus sylvestris", "Marschall Kiefer Litschau"))


# ==============================================================================
# 8. EICHE UNGARN (Quercus sp. - QueX)
# ==============================================================================
D = filter(:id => ==(11), DF, view = true)
h_dict, c = fit_height(D, :p3)
hm_dict   = fit_hm_ratio(D, :weibull)
gwl_dict  = fit_power(D, :total_growth_performance)
vol_dict  = fit_power(D, :volume_per_ha)
dbh_dict  = fit_dbh(D, c)

save_species_params("QueX", combineParams("Quercus sp.", "Marschall Eiche Ungarn"))


# ==============================================================================
# 9. HYBRID PAPPEL (Populus Hyb. - PoHy)
# ==============================================================================
D = filter(:id => ==(14), DF, view = true)
h_dict, c = fit_height(D, :const)
hm_dict   = fit_hm_ratio(D, :exp)
gwl_dict  = fit_power(D, :total_growth_performance)
vol_dict  = fit_power(D, :volume_per_ha)
dbh_dict  = fit_dbh(D, c)

save_species_params("PoHy", combineParams("Populus Hyb..", "Hybrid Pappel ÖBF?"))


# ==============================================================================
# 10. SCHWARZKIEFER (Pinus nigra - PiNi)
# ==============================================================================
D = filter(:id => ==(17), DF, view = true)
h_dict, c = fit_height(D, :p2)
hm_dict   = fit_hm_ratio(D, :exp; min_ratio = 0.9)
gwl_dict  = fit_power(D, :total_growth_performance)
vol_dict  = fit_power(D, :volume_per_ha)
dbh_dict  = fit_dbh(D, c; max_age = 100)

save_species_params("PiNi", combineParams("Pinus nigra", "Schwarzkiefer ÖBF?"))


# ==============================================================================
# 11. SCHWARZERLE (Alnus glutinosa / nigra - AlNi)
# ==============================================================================
D = filter(:id => ==(19), DF, view = true)
h_dict, c = fit_height(D, :p2)
hm_dict   = fit_hm_ratio(D, :logit)
gwl_dict  = fit_power(D, :total_growth_performance)
vol_dict  = fit_power(D, :volume_per_ha)
dbh_dict  = fit_dbh(D, c)

save_species_params("AlNi", combineParams("Alnus nigra", "Schwappach Schwarzerle"))


# ==============================================================================
# 12. ZIRBE MURAU (Pinus cembra - PiCe)
# ==============================================================================
D = filter(:id => ==(20), DF, view = true)
h_dict, c = fit_height(D, :p2)
hm_dict   = fit_hm_ratio(D, :logit)
gwl_dict  = fit_power(D, :total_growth_performance)
vol_dict  = fit_power(D, :volume_per_ha)
dbh_dict  = fit_dbh(D, c; max_age = 180)

save_species_params("PiCe", combineParams("Pinus cembra", "Zirbe - Murau"))


# ==============================================================================
# 13. BIRKE (Betula pendula - BePe)
# ==============================================================================
D = filter(:id => ==(21), DF, view = true)
h_dict, c = fit_height(D, :const)
hm_dict   = fit_hm_ratio(D, :hyperbolic; min_ratio = 0.8)
gwl_dict  = fit_power(D, :total_growth_performance)
vol_dict  = fit_power(D, :volume_per_ha)
dbh_dict  = fit_dbh(D, c; max_age = 90)

save_species_params("BePe", combineParams("Betula pendula", "Birke ÖBF?"))
