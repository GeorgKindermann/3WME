# 3WME – Julia Models (`WienerWaldWachstumsModellE.jl`)

Implementation of yield table, stand-level forest growth, and analytical stem taper models in Julia.

## 📂 Structure

| Directory | Description |
| :--- | :--- |
| **[`WienerWaldWachstumsModellE/`](WienerWaldWachstumsModellE/)** | The lean Julia package (`Project.toml`, `src/`, and pre-fitted parameters in `data/`). |
| **[`calibration/`](calibration/)** | Separate environment for parameter estimation scripts to fit custom species or yield tables. |

## 🚀 Installation

Press `]` in the Julia REPL to enter the package manager mode and run:

```julia-repl
pkg> add https://github.com/GeorgKindermann/3WME.git:jl/WienerWaldWachstumsModellE
```

## 🚀 Quick Start

### 1. Yield Table & Normal Forest Model

```julia
using WienerWaldWachstumsModellE

# List available tree species and yield table sources
list_species()

# Load species and determine site index (dominant height at age 100 in m)
sp    = get_species(:PiAb)        # Alternatively: get_species("PiAb")
oh100 = siteIndex(sp, 50.0, 20.0) # Age 50 yrs, dominant height 20 m -> site index [m]
si    = SiteSpec(sp, oh100)       # Precompute stand/site parameters

# Query yield table metrics across an age sequence
age   = 0:20:120
h100  = heightAtAge.(si, age)     # Dominant height [m]
hm    = calc_h_avg.(si, h100)     # Mean height [m]
gwl   = gwlAtHeight.(si, h100)    # Total volume yield [m³/ha]
dr    = calc_dr.(si, age)         # Reference diameter [cm]
d     = calc_dbh.(si, age)        # Mean DBH [cm]
u_max = uDgzMax(si)               # Rotation age of maximum mean annual increment [yrs]

# Initialize a normal forest and advance by one year
forest = createNormalForest(100, si)         # Normal forest with 100-year rotation
nextYear!(forest, si, 0.01)                  # Step +1 year by harvest area [ha]
nextYear!(forest, si, HarvestVolume(6.5))    # Or step +1 year by target harvest volume [m³]
```

### 2. Analytical Stem Taper, Form Factor & Stem Density

The package includes a $C^1$-continuous composite power-function taper model parameterized across 13 Central European tree species. It operates from total height ($H$) and reference diameter ($d_r = \text{DBH} + 1.3\,\text{cm}$ for $H \ge 1.3\,\text{m}$, or $d_r = d_t + H$ for juvenile trees), supporting calculations both **over bark (`bark = true`)** and **under bark (`bark = false`)**:

```julia
# List available taper species and model residual standard deviations (σ_V, σ_d)
list_taper_species()

# Convert between DBH and reference diameter dr
dr  = dbh_to_dr(30.0, 20.0)       # DBH = 30 cm, H = 20 m -> dr = 31.3 cm
dbh = dr_to_dbh(dr, 20.0)         # dr = 31.3 cm, H = 20 m -> DBH = 30.0 cm

# Load taper species and construct stem profile
tsp = get_taper_species(:PiAb)
tp  = TaperProfile(tsp, 20.0, dr)

# Reference form factor f_r (related to dr), over and under bark
f_ob = form_factor(tp)               # Over bark
f_ub = form_factor(tp; bark = false) # Under bark

# Stem density N [trees/ha] from stand volume V [m³/ha] and form factor
N = stem_density(450.0, tp)              # Using TaperProfile directly
N = stem_density(450.0, 20.0, dr, f_ob)  # Or directly from (V, H, dr, f_r)

# Diameter [cm] at arbitrary height h [m]
d_5m = diameter_at_height(tp, 5.0)               # Over bark
d_5u = diameter_at_height(tp, 5.0; bark = false) # Under bark

# Height [m] of a target diameter [cm] (e.g., 7 cm merchantable timber limit)
h7_ob = height_at_diameter(tp, 7.0)               # Over bark
h7_ub = height_at_diameter(tp, 7.0; bark = false) # Under bark

# Analytical segment volume [m³] (e.g., merchantable timber from 0.3 m stump to h7)
v_merc = segment_volume(tp, 0.3, h7_ob; bark = true)

# Optional: 95% prediction interval based on species-specific residual SD (σ_V)
v_tot = single_tree_volume(tp)
v_low, v_high = volume_range(tsp, v_tot; k = 1.96)
```

### 3. Compartment Biomass & Carbon Stocks

The biomass module combines wood and bark densities with species-specific allometric functions (supporting multiple selectable submodels per compartment, such as *Wirth 2004*, *Wutzler 2008*, *Eckmüllner 2006*, *Gschwantner & Schadauer*, *Ledermann & Neumann*, or *Hochbichler*):

```julia
# List available biomass species, densities, and carbon fractions
list_biomass_species()

# Load biomass species and calculate single-tree biomass [kg dry mass] directly from TaperProfile
bsp     = get_biomass_species(:PiAb)
bm_tree = tree_biomass(bsp, tp; age = 60)      # Default models (e.g., Wirth 2004 for spruce)
c_tree  = carbon(bm_tree, bsp)                 # Compartment carbon stocks [kg C]
c_tot   = total_carbon(bm_tree, bsp)           # Total single-tree carbon [kg C]

# Switch to an alternative submodel for specific compartments
bm_alt = tree_biomass(bsp, tp; age = 60, leaf_model = :eckmuellner2006, branch_model = :eckmuellner2006)

# Scale to stand level per hectare (scale = 0.001 converts kg/ha -> t/ha)
bm_ha = stand_biomass(bsp, tp, 450.0; age = 60, scale = 0.001) # [t dry mass / ha]
c_ha  = stand_carbon(bsp, tp, 450.0; age = 60, scale = 0.001)  # [t C / ha]
```

### 4. Soil Carbon Model (`YASSO20`)

The soil module implements the **YASSO20** decomposition model using allocation-free `StaticArrays` (`AWENH` pools tracked across woody diameter classes in **t C/ha**):

```julia
# List available soil species (turnover rates & AWEN fractions)
list_soil_species()

# Compute annual carbon litterfall [t C/ha] from stand transition (N0 = 600 -> N1 = 580 trees/ha, DBH = 30 cm)
ssp = get_soil_species(:PiAb)
inf = litterfall(ssp, bsp, bm_tree, 600, 580, 30.0) # Default: as_carbon = true, scale = 0.001 [t C/ha]

# Climate input: 12 monthly mean temperatures [°C] and annual precipitation [mm]
avgT = [-1.5, 0.2, 4.1, 8.9, 13.8, 17.1, 18.9, 18.4, 14.3, 9.2, 3.6, -0.4]
sumP = 850.0

# Analytical steady-state spin-up and annual time steps [t C/ha]
soil = soil_spinup(inf, avgT, sumP)
for yr in 1:10
    soil_step!(soil, inf, avgT, sumP)
end

soc_total = total_soil_carbon(soil) # Total soil organic carbon [t C/ha]
soc_pools = total_soil_pools(soil)  # Summed [A, W, E, N, H] pools [t C/ha]

# Optional: track stand biomass and YASSO20 soil carbon jointly inside nextYear!
cstate = ForestCarbonState(:PiAb, avgT, sumP; forest = forest, m = si)
nextYear!(forest, si, 0.01, cstate)
```

> **Performance Tip:** For quick one-off queries, species codes can be passed directly (e.g., `siteIndex(:PiAb, 50, 20)`, `TaperProfile(:PiAb, 20.0, 31.3)`, or `tree_biomass(:PiAb, tp)`). Inside simulation loops, load the species objects once via `get_species(:PiAb)`, `get_taper_species(:PiAb)`, `get_biomass_species(:PiAb)`, and `get_soil_species(:PiAb)` to avoid repeated dictionary lookups and dynamic dispatch.

## 🔧 Adding Custom Species

All pre-fitted parameters are located in [`WienerWaldWachstumsModellE/data/`](WienerWaldWachstumsModellE/data/). To calibrate models for additional species, see [`calibration/`](calibration/).
