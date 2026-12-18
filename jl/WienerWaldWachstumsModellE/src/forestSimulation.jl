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
