module WienerWaldWachstumsModellE

using DataFrames, LinearAlgebra

abstract type AbstractGrowthModel end

function heightAtAge end
function ageAtHeight end
function volAtHeight end
function gwlAtHeight end

module YieldTableModel
import ..AbstractGrowthModel, ..heightAtAge, ..ageAtHeight, ..volAtHeight, ..gwlAtHeight
include("yieldTableModel.jl")
export SiteSpec, heightAtAge, ageAtHeight, gwlAtHeight, volAtHeight, uDgzMax, tLfzMax, calc_h_avg, calc_dbh, initParamsYieldTableModel!, siteIndex, list_species, get_species
#__init__() = init_params!()
end

# Später einfach genauso ergänzen:
# module EinzelbaumModel
#     include("einzelbaumModel.jl")
#     export ...
# end

# ... Re-Export & forestSimulation.jl (mit createNormalForest, harvest!, nextYear!) ...
include("forestSimulation.jl")
export AbstractGrowthModel, heightAtAge, ageAtHeight, volAtHeight, gwlAtHeight
export createNormalForest, harvest!, nextYear!


using .YieldTableModel
for mod in (YieldTableModel,) # später: (YieldTableModel, EinzelbaumModel)
    for name in names(mod)
        name === nameof(mod) || @eval export $name
    end
end

end
