module WienerWaldWachstumsModellE

abstract type AbstractGrowthModel end

function heightAtAge end
function ageAtHeight end
function volAtHeight end
function gwlAtHeight end

export AbstractGrowthModel, heightAtAge, ageAtHeight, volAtHeight, gwlAtHeight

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
           sigma_volume, sigma_diameter, volume_range, diameter_range,
           terminal_diameter
end

module BiomassModel
    import ..StemTaperModel: TaperProfile, segment_volume, dr_to_dbh, stem_density
    include("biomass.jl")
    export BiomassSpecies, TreeBiomass, initBiomassParams!, get_biomass_species, list_biomass_species,
           crown_base_height, tree_biomass, stand_biomass, total_biomass, aboveground_biomass,
           carbon, total_carbon, stand_carbon
end

module SoilModel
    import ..BiomassModel: BiomassSpecies, TreeBiomass, carbon
    include("soil.jl")
    export YassoTheta, SoilSpecies, SoilState, initSoilParams!, get_soil_species, get_yasso_theta, list_soil_species,
           yasso_matrix, yasso_step, yasso_spinup, litterfall,
           create_soil_state, total_soil_pools, total_soil_carbon, soil_spinup, soil_step!
end

module ForestSimulation
    using DataFrames, LinearAlgebra, StaticArrays
import ..AbstractGrowthModel, ..heightAtAge, ..ageAtHeight, ..volAtHeight, ..gwlAtHeight
import ..YieldTableModel: calc_dr
import ..StemTaperModel: TaperSpecies, TaperProfile, get_taper_species, dr_to_dbh, stem_density, single_tree_volume
import ..BiomassModel: BiomassSpecies, TreeBiomass, get_biomass_species, tree_biomass, stand_biomass, carbon
import ..SoilModel: SoilSpecies, SoilState, YassoTheta, get_soil_species, get_yasso_theta,
                    create_soil_state, litterfall, soil_spinup, soil_step!, total_soil_carbon
    include("forestSimulation.jl")
    export createNormalForest, harvest!, nextYear!, ForestCarbonState, HarvestVolume
end

using .YieldTableModel, .StemTaperModel, .BiomassModel, .ForestSimulation, .SoilModel
for mod in (YieldTableModel, StemTaperModel, BiomassModel, ForestSimulation, SoilModel)
    for name in names(mod)
        name === nameof(mod) || @eval export $name
    end
end

end
