@meta CurrentModule = WienerWaldWachstumsModellE
# WienerWaldWachstumsModellE.jl

**W**iener **W**ald **W**achstums **M**odell**E** (**3WME**) – Yield table, stand-level forest growth, analytical stem taper, compartment biomass, and YASSO20 soil carbon models in Julia.

## Installation

Press `]` in the Julia REPL to enter the package manager mode and run:
 
```julia-repl
pkg> add https://github.com/GeorgKindermann/3WME.git:jl/WienerWaldWachstumsModellE
```

---

## 1. Yield Table Model

```@docs
get_species
list_species
SiteSpec
siteIndex
heightAtAge
ageAtHeight
gwlAtHeight
volAtHeight
calc_h_avg
calc_dr
calc_dbh
uDgzMax
tLfzMax
```

---

## 2. Analytical Stem Taper & Form Factor Model

```@docs
get_taper_species
list_taper_species
TaperProfile
dbh_to_dr
dr_to_dbh
diameter_at_height
height_at_diameter
segment_volume
single_tree_volume
form_factor
stem_density
sigma_volume
sigma_diameter
volume_range
diameter_range
```

---

## 3. Compartment Biomass & Carbon Model

```@docs
get_biomass_species
list_biomass_species
crown_base_height
TreeBiomass
tree_biomass
stand_biomass
total_biomass
aboveground_biomass
carbon
total_carbon
stand_carbon
```

---

## 4. Normal Forest & Stand Simulation

```@docs
createNormalForest
harvest!
HarvestVolume
nextYear!
ForestCarbonState
```

---

## 5. Soil Carbon Model (`YASSO20`)

```@docs
get_soil_species
get_yasso_theta
list_soil_species
litterfall
soil_spinup
soil_step!
total_soil_pools
total_soil_carbon
```