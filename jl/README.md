# 3WME – Julia Models (`WienerWaldWachstumsModellE.jl`)

Implementation of yield table and stand-level forest growth models in Julia.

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
d     = calc_dbh.(si, age)        # Mean reference diameter [cm]
u_max = uDgzMax(si)               # Rotation age of maximum mean annual increment [yrs]

# 4. Initialize a normal forest and advance by one year
forest = createNormalForest(100, si) # Normal forest with 100-year rotation
nextYear!(forest, si, 0.01)          # Step +1 year (final harvest area = 0.01 ha)
```

> **Performance Tip:** For quick one-off queries, `siteIndex(:PiAb, 50, 20)` and `SiteSpec(:PiAb, 32.0)` can be called directly with the species code. Inside simulation loops, load the species once via `sp = get_species(:PiAb)` and pass `sp` to avoid repeated dictionary lookups and dynamic dispatch.

## 🔧 Adding Custom Species

All pre-fitted parameters are located in [`WienerWaldWachstumsModellE/data/`](WienerWaldWachstumsModellE/data/). To calibrate the model for additional species or yield tables, see [`calibration/`](calibration/).
