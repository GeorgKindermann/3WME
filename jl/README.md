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

# 1. List available tree species and yield table sources
list_species()

# 2. Load species and determine site index (dominant height at age 100 in m)
sp    = get_species(:PiAb)        # Alternatively: get_species("PiAb")
oh100 = siteIndex(sp, 50.0, 20.0) # Age 50 yrs, dominant height 20 m -> site index [m]
si    = SiteSpec(sp, oh100)       # Precompute stand/site parameters

# 3. Query yield table metrics across an age sequence
age   = 0:20:120
h100  = heightAtAge.(si, age)     # Dominant height [m]
hm    = calc_h_avg.(si, h100)     # Mean height [m]
gwl   = gwlAtHeight.(si, h100)    # Total volume yield [m³/ha]
d     = calc_dbh.(si, age)        # Mean diameter [cm]
dr    = calc_dr.(si, age)         # Reference Diameter [cm]
u_max = uDgzMax(si)               # Rotation age of maximum mean annual increment [yrs]

# 4. Initialize a normal forest and advance by one year
forest = createNormalForest(100, si) # Normal forest with 100-year rotation
nextYear!(forest, si, 0.01)          # Step +1 year (final harvest area = 0.01 ha)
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
N = stem_density(450.0, tp)          # Using TaperProfile directly
N = stem_density(450.0, 20.0, dr, f_ob) # Or directly from (V, H, dr, f_r)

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

> **Performance Tip:** For quick one-off queries, species codes can be passed directly (e.g., `siteIndex(:PiAb, 50, 20)` or `TaperProfile(:PiAb, 20.0, 31.3)`). Inside simulation loops, load the species object once via `get_species(:PiAb)` / `get_taper_species(:PiAb)` to avoid repeated dictionary lookups and dynamic dispatch.

## 🔧 Adding Custom Species

All pre-fitted parameters are located in [`WienerWaldWachstumsModellE/data/`](WienerWaldWachstumsModellE/data/). To calibrate either the yield table model or the stem taper model for additional species, see [`calibration/`](calibration/).
