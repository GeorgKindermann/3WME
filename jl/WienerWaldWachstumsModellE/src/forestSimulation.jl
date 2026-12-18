"""
    createNormalForest(u, m::AbstractGrowthModel; area = 1.0, pSurvive = 1.0, ageMax = Inf, regenTime = 0.0) -> DataFrame

Initializes an age-class normal forest `DataFrame` (columns: `age`, `area`, `h`, `stock`)
with rotation period `u` [years] and total forest area `area` [ha].
"""
function createNormalForest(u, m::AbstractGrowthModel; area=1.0, pSurvive=1., ageMax=Inf, regenTime=0.)
    areaPerAge = Float64(area / (u + regenTime))
    forest = DataFrame(age = Float64.(0 - regenTime:ceil(u - 1.)), area = areaPerAge)
    forest.area[end] *= u - forest.age[end]
    
    tAge = max.(0., forest.age)
    forest.area .*= min.(pSurvive .^ tAge, 1. .- tAge ./ ageMax)
    forest.area .*= area / sum(forest.area)
    
    forest.h = heightAtAge.(m, max.(0., forest.age))
    forest.stock = min.(volAtHeight.(m, forest.h), gwlAtHeight.(m, forest.h))
    return forest
end

"""
    harvest!(area, survive, harvArea) -> (actual_harv, actual_dist)

Applies annual natural mortality/disturbance (`1 - survive`) and final harvest (`harvArea` [ha])
starting from the oldest age classes downwards. Mutates `area` in place.
"""
function harvest!(area, survive, harvArea)
  n = length(area)
  actual_harv = zeros(eltype(area), n)
  actual_dist = zeros(eltype(area), n)
  r_dist = 1.0 .- survive

  dist_ahead = zeros(eltype(area), n)
  current_dist_sum = 0.0
  for i in 1:n
    dist_ahead[i] = current_dist_sum
    current_dist_sum += area[i] * r_dist[i]
  end

  remaining_target = harvArea 
  harvesting_stopped = false
  for i in reverse(1:n)
    if harvesting_stopped || remaining_target <= dist_ahead[i]
      harvesting_stopped = true 
      actual_harv[i] = 0.0
      actual_dist[i] = area[i] * r_dist[i]
      area[i] -= actual_dist[i]
      continue
    end
    demand_this_class = remaining_target - dist_ahead[i]
    if demand_this_class >= area[i]
      total_rate = 1.0 + r_dist[i]
      actual_harv[i] = area[i] * 1.0 / total_rate
      actual_dist[i] = area[i] * r_dist[i] / total_rate
      area[i] = 0.0
    else
      H = (demand_this_class - area[i] * r_dist[i]) / (1.0 - 0.5 * r_dist[i])
      actual_harv[i] = H
      actual_dist[i] = (area[i] - 0.5 * H) * r_dist[i]
      area[i] -= (actual_harv[i] + actual_dist[i])
      harvesting_stopped = true
    end
    remaining_target -= (actual_harv[i] + actual_dist[i])
  end
  return actual_harv, actual_dist
end

"""
    nextYear!(forest::DataFrame, m::AbstractGrowthModel, harvArea;
              regenTime = 0.0, reforest = 1.0, pSurvive = 1.0, ageMax = Inf, dtMin = 1.0, dtMax = Inf)

Advances the age-class `forest` by one year, accounting for height and volume increment,
thinning, mortality/disturbance, final harvest (`harvArea` [ha]), and regeneration.
Returns `(vInc, vThin, vHarv, vDisturbance)` [m³].
"""
function nextYear!(forest, m::AbstractGrowthModel, harvArea; regenTime=0., reforest=1., pSurvive=1., ageMax=Inf, dtMin=1., dtMax=Inf)
    gwl0 = gwlAtHeight.(m, forest.h)
    ageH = forest.age .+ 1
    
    # Beachte: Broadcast mit .(m, ...) funktioniert dank Base.broadcastable(s) = Ref(s) automatisch!
    eff_age = ageAtHeight.(m, forest.h) .+ max.(0., min.(ageH, 1))
    forest.h = heightAtAge.(m, eff_age)
    
    age1 = ageAtHeight.(m, forest.h)
    negAge = findall(ageH .< 0.0)
    age1[negAge] .= ageH[negAge]
    
    gwl1 = gwlAtHeight.(m, forest.h)
    inc = max.(0., gwl1 .- gwl0)
    stock1 = min.(forest.stock .+ inc, volAtHeight.(m, forest.h))
    
    dTime = max.(dtMin, min.(dtMax, age1, age1 .- forest.age))
    survMaxAge = ifelse.(age1 .< ageMax .- 1, 1.0 .- 1.0 ./ (ageMax .- age1), 0.0)
    survive = max.(0., min.(1., pSurvive .^ dTime, survMaxAge))
    survive[isnan.(survive)] .= 0.0
    
    harvArea, disturbArea = harvest!(forest.area, survive, harvArea)
    
    vThin = dot(inc .- (stock1 .- forest.stock), forest.area)
    vInc = dot(inc, forest.area) + (dot(inc, harvArea) + dot(inc, disturbArea)) / 2.0
    stockHarv = forest.stock .+ inc ./ 2.0
    vHarv = dot(stockHarv, harvArea)
    vDistrurbance = dot(stockHarv, disturbArea)
    
    forest.age = age1
    forest.stock = stock1
    pushfirst!(forest, (0. - regenTime, (sum(harvArea) + sum(disturbArea)) * reforest, 0.0, 0.0))
    filter!(:area => >(0.), forest)
    
    return vInc, vThin, vHarv, vDistrurbance
end

"""
    ForestCarbonState(code::Union{Symbol, AbstractString}, avgT, sumP;
                      theta = get_yasso_theta(), forest = nothing, m = nothing,
                      resid_stem = 0.1, resid_bark = 0.2)

State container for tracking living stand biomass (`TreeBiomass` [t dry mass]),
living stand carbon (`TreeBiomass` [t C]), harvested wood carbon (`Float64` [t C]),
and YASSO20 soil carbon pools (`SoilState` [t C]) across `nextYear!` steps.

If `forest` and `m` are provided, initial stand biomass and steady-state soil carbon
(`soil_spinup`) are computed automatically.
"""
mutable struct ForestCarbonState
    taper::TaperSpecies
    biomass::BiomassSpecies
    soil_sp::SoilSpecies
    theta::YassoTheta
    avgT::SVector{12, Float64}
    sumP::Float64
    soil::SoilState
    stand_biomass::TreeBiomass   # Aktuelle lebende Bestandes-Biomasse [t TM / Gesamtfläche]
    stand_carbon::TreeBiomass    # Aktueller lebender Bestandes-Kohlenstoff [t C / Gesamtfläche]
    harvested_carbon::Float64    # Im letzten Schritt geernteter Schaft-/Rinden-C [t C]
end

function ForestCarbonState(code::Union{Symbol, AbstractString}, avgT::AbstractVector{<:Real}, sumP::Real;
                           theta::YassoTheta = get_yasso_theta(),
                           forest::Union{DataFrame, Nothing} = nothing,
                           m::Union{AbstractGrowthModel, Nothing} = nothing,
                           resid_stem::Real = 0.1, resid_bark::Real = 0.2)
    tsp = get_taper_species(code)
    bsp = get_biomass_species(code)
    ssp = get_soil_species(code)
    T_vec = SVector{12, Float64}(avgT)

    soil = create_soil_state()
    zero_bm = TreeBiomass(0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    cs = ForestCarbonState(tsp, bsp, ssp, theta, T_vec, Float64(sumP), soil, zero_bm, zero_bm, 0.0)

    # Optional: Initiale Bestandes-Biomasse & Boden-Spinup direkt aus einem Normalwald berechnen
    if !isnothing(forest) && !isnothing(m)
        infall_tot = create_soil_state()
        bm_acc = zero_bm
        for row in eachrow(forest)
            (row.area <= 0.0 || row.h <= 0.0 || row.stock <= 0.0) && continue
            dr = calc_dr(m, max(0.1, row.age))
            tp = TaperProfile(tsp, row.h, dr)
            N  = stem_density(row.stock, tp)
            bm = tree_biomass(bsp, tp; age = max(1.0, row.age))
            bm_ha = stand_biomass(bm, N; scale = 0.001 * row.area)
            bm_acc = TreeBiomass(bm_acc.stem + bm_ha.stem, bm_acc.bark + bm_ha.bark,
                                 bm_acc.leaf + bm_ha.leaf, bm_acc.branch + bm_ha.branch,
                                 bm_acc.branch_dry + bm_ha.branch_dry, bm_acc.root + bm_ha.root)

            inf = litterfall(ssp, bsp, bm, N, N, dr_to_dbh(dr, row.h);
                             resid_stem = resid_stem, resid_bark = resid_bark)
            for (d_cl, vec) in inf
                infall_tot[d_cl] = get(infall_tot, d_cl, zero(SVector{5, Float64})) + vec * row.area
            end
        end
        cs.stand_biomass = bm_acc
        cs.stand_carbon  = carbon(bm_acc, bsp)
        cs.soil = soil_spinup(infall_tot, T_vec, sumP; theta = theta)
    end
    return cs
end

function nextYear!(forest::DataFrame, m::AbstractGrowthModel, harvArea::Real, cs::ForestCarbonState;
                   resid_stem::Real = 0.1, resid_bark::Real = 0.2,
                   remove_disturbed::Bool = false, kwargs...)

    # Zustand vor dem Zeitschritt sichern
    n_rows = nrow(forest)
    area0  = copy(forest.area)
    h0     = copy(forest.h)
    stock0 = copy(forest.stock)
    age0   = copy(forest.age)

    # 1. Regulärer Waldwachstums-Zeitschritt
    vInc, vThin, vHarv, vDist = nextYear!(forest, m, harvArea; kwargs...)

    # Hinweis: `nextYear!` fügt vorne eine Verjüngungszeile (index 1) ein und filtert area > 0.
    # Damit die Zuordnung 1:1 bleibt, berechnen wir die C-Flüsse direkt aus den
    # Ausgangsklassen vor dem Filtern über eine interne Kopie oder über die Altersklassen:
    infall_tot = create_soil_state()
    harv_c = 0.0

    # Lebende Bestandes-Biomasse nach dem Zeitschritt aufsummieren
    bm_acc = TreeBiomass(0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    for row in eachrow(forest)
        (row.area <= 0.0 || row.h <= 0.0 || row.stock <= 0.0) && continue
        dr = calc_dr(m, max(0.1, row.age))
        tp = TaperProfile(cs.taper, row.h, dr)
        N  = stem_density(row.stock, tp)
        bm = tree_biomass(cs.biomass, tp; age = max(1.0, row.age))
        bm_ha = stand_biomass(bm, N; scale = 0.001 * row.area)
        bm_acc = TreeBiomass(bm_acc.stem + bm_ha.stem, bm_acc.bark + bm_ha.bark,
                             bm_acc.leaf + bm_ha.leaf, bm_acc.branch + bm_ha.branch,
                             bm_acc.branch_dry + bm_ha.branch_dry, bm_acc.root + bm_ha.root)

        # Laufender Turnover & Durchforstungs-Streufall auf der Bestandesfläche
        inf = litterfall(cs.soil_sp, cs.biomass, bm, N, N, dr_to_dbh(dr, row.h);
                         resid_stem = resid_stem, resid_bark = resid_bark)
        for (d_cl, vec) in inf
            infall_tot[d_cl] = get(infall_tot, d_cl, zero(SVector{5, Float64})) + vec * row.area
        end
    end

    # Ernte- und Störungsrücklässe aus vHarv & vDist (über mittleren Abgang)
    if (vHarv + vDist) > 0.0
        # Mittlere Dimension der genutzten/gestörten Bäume aus den alten Altersklassen
        idx_old = findlast(i -> area0[i] > 0.0 && stock0[i] > 0.0, 1:n_rows)
        if !isnothing(idx_old)
            dr_h = calc_dr(m, max(0.1, age0[idx_old]))
            tp_h = TaperProfile(cs.taper, h0[idx_old], dr_h)
            bm_h = tree_biomass(cs.biomass, tp_h; age = max(1.0, age0[idx_old]))
            v_tree = single_tree_volume(tp_h)
            if v_tree > 0.0
                n_harv_trees = vHarv / v_tree
                n_dist_trees = vDist / v_tree

                # Ernte-Streufall + entnommener Holz-Kohlenstoff
                if n_harv_trees > 0.0
                    c_tree = carbon(bm_h, cs.biomass)
                    harv_c += n_harv_trees * 0.001 * (c_tree.stem * (1.0 - resid_stem) + c_tree.bark * (1.0 - resid_bark))
                    inf_h = litterfall(cs.soil_sp, cs.biomass, bm_h, n_harv_trees, 0.0, dr_to_dbh(dr_h, h0[idx_old]);
                                       remove_harvest = true, resid_stem = resid_stem, resid_bark = resid_bark)
                    for (d_cl, vec) in inf_h
                        infall_tot[d_cl] = get(infall_tot, d_cl, zero(SVector{5, Float64})) + vec
                    end
                end

                # Störungs-Streufall
                if n_dist_trees > 0.0
                    inf_d = litterfall(cs.soil_sp, cs.biomass, bm_h, n_dist_trees, 0.0, dr_to_dbh(dr_h, h0[idx_old]);
                                       remove_harvest = remove_disturbed, resid_stem = resid_stem, resid_bark = resid_bark)
                    for (d_cl, vec) in inf_d
                        infall_tot[d_cl] = get(infall_tot, d_cl, zero(SVector{5, Float64})) + vec
                    end
                end
            end
        end
    end

    # Durchforstungs-Biomasse (vThin) ebenfalls als Ernterücklass berücksichtigen
    if vThin > 0.0 && sum(forest.stock .* forest.area) > 0.0
        # Proportionaler Durchforstungsabgang
        avg_h  = sum(forest.h .* forest.area) / max(1e-8, sum(forest.area))
        avg_a  = sum(max.(1.0, forest.age) .* forest.area) / max(1e-8, sum(forest.area))
        dr_t   = calc_dr(m, avg_a)
        tp_t   = TaperProfile(cs.taper, avg_h, dr_t)
        v_tr_t = single_tree_volume(tp_t)
        if v_tr_t > 0.0
            n_thin_trees = vThin / v_tr_t
            bm_t = tree_biomass(cs.biomass, tp_t; age = avg_a)
            c_tr_t = carbon(bm_t, cs.biomass)
            harv_c += n_thin_trees * 0.001 * (c_tr_t.stem * (1.0 - resid_stem) + c_tr_t.bark * (1.0 - resid_bark))
            inf_t = litterfall(cs.soil_sp, cs.biomass, bm_t, n_thin_trees, 0.0, dr_to_dbh(dr_t, avg_h);
                               remove_harvest = true, resid_stem = resid_stem, resid_bark = resid_bark)
            for (d_cl, vec) in inf_t
                infall_tot[d_cl] = get(infall_tot, d_cl, zero(SVector{5, Float64})) + vec
            end
        end
    end

    cs.stand_biomass    = bm_acc
    cs.stand_carbon     = carbon(bm_acc, cs.biomass)
    cs.harvested_carbon = harv_c
    soil_step!(cs.soil, infall_tot, cs.avgT, cs.sumP; theta = cs.theta)

    return vInc, vThin, vHarv, vDist
end

"""
    HarvestVolume(vol::Real)

Wrapper type passed to `nextYear!` to specify final harvest by target stem volume [m³]
instead of harvest area [ha].
"""
struct HarvestVolume
    vol::Float64
end

# Ermittelt aus einer Ziel-Erntemenge [m³] die zugehörige Endnutzungsfläche [ha]
function _volume_to_harvest_area(forest::DataFrame, m::AbstractGrowthModel, target_vol::Float64;
                                 pSurvive = 1.0, ageMax = Inf, dtMin = 1.0, dtMax = Inf)
    target_vol <= 0.0 && return 0.0

    gwl0   = gwlAtHeight.(m, forest.h)
    ageH   = forest.age .+ 1
    eff_age = ageAtHeight.(m, forest.h) .+ max.(0.0, min.(ageH, 1.0))
    h1     = heightAtAge.(m, eff_age)
    age1   = ageAtHeight.(m, h1)
    negAge = findall(ageH .< 0.0)
    age1[negAge] .= ageH[negAge]

    gwl1   = gwlAtHeight.(m, h1)
    inc    = max.(0.0, gwl1 .- gwl0)
    stockH = forest.stock .+ inc ./ 2.0

    dTime      = max.(dtMin, min.(dtMax, age1, age1 .- forest.age))
    survMaxAge = ifelse.(age1 .< ageMax .- 1, 1.0 .- 1.0 ./ (ageMax .- age1), 0.0)
    survive    = max.(0.0, min.(1.0, pSurvive .^ dTime, survMaxAge))
    survive[isnan.(survive)] .= 0.0
    r_dist     = 1.0 .- survive

    rem_vol    = target_vol
    total_area = 0.0

    for i in reverse(1:nrow(forest))
        a_i  = forest.area[i]
        sh_i = stockH[i]
        (a_i <= 0.0 || sh_i <= 0.0) && continue

        # Maximal erntbare Fläche in Klasse i (analog zu harvest!)
        max_h_area = a_i / (1.0 + r_dist[i])
        max_h_vol  = max_h_area * sh_i

        if rem_vol >= max_h_vol
            total_area += max_h_area
            rem_vol    -= max_h_vol
        else
            # Teilnutzung in Klasse i: H = rem_vol / sh_i, Gesamtbedarf = dist + H * (1 - 0.5 * r_dist)
            h_needed = rem_vol / sh_i
            total_area += a_i * r_dist[i] + h_needed * (1.0 - 0.5 * r_dist[i])
            rem_vol = 0.0
            break
        end
    end

    return total_area
end

# 1. Mengenbasierte Endnutzung (Standard)
function nextYear!(forest::DataFrame, m::AbstractGrowthModel, harv::HarvestVolume;
                   pSurvive = 1.0, ageMax = Inf, dtMin = 1.0, dtMax = Inf, kwargs...)
    area_needed = _volume_to_harvest_area(forest, m, harv.vol;
                                          pSurvive = pSurvive, ageMax = ageMax, dtMin = dtMin, dtMax = dtMax)
    return nextYear!(forest, m, area_needed;
                     pSurvive = pSurvive, ageMax = ageMax, dtMin = dtMin, dtMax = dtMax, kwargs...)
end

# 2. Mengenbasierte Endnutzung + Kohlenstoff-/Boden-Tracking
function nextYear!(forest::DataFrame, m::AbstractGrowthModel, harv::HarvestVolume, cs::ForestCarbonState;
                   pSurvive = 1.0, ageMax = Inf, dtMin = 1.0, dtMax = Inf, kwargs...)
    area_needed = _volume_to_harvest_area(forest, m, harv.vol;
                                          pSurvive = pSurvive, ageMax = ageMax, dtMin = dtMin, dtMax = dtMax)
    return nextYear!(forest, m, area_needed, cs;
                     pSurvive = pSurvive, ageMax = ageMax, dtMin = dtMin, dtMax = dtMax, kwargs...)
end
