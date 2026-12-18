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
export SiteSpec, heightAtAge, ageAtHeight, gwlAtHeight, volAtHeight, uDgzMax, tLfzMax, calc_h_avg, calc_dbh, calc_dr, initParamsYieldTableModel!, siteIndex, list_species, get_species
#__init__() = init_params!()
end

module StemTaperModel
    include("taper.jl")
    export TaperSpecies, TaperProfile, initTaperParams!, get_taper_species, list_taper_species,
           dbh_to_dr, dr_to_dbh, diameter_at_height, height_at_diameter,
           segment_volume, single_tree_volume, form_factor, stem_density,
           sigma_volume, sigma_diameter, volume_range, diameter_range
end

# ... Re-Export & forestSimulation.jl (mit createNormalForest, harvest!, nextYear!) ...
include("forestSimulation.jl")
export AbstractGrowthModel, heightAtAge, ageAtHeight, volAtHeight, gwlAtHeight
export createNormalForest, harvest!, nextYear!

using .YieldTableModel, .StemTaperModel
for mod in (YieldTableModel, StemTaperModel)
    for name in names(mod)
        name === nameof(mod) || @eval export $name
    end
end

end
