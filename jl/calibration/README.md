# 3WME – Model Calibration & Parameter Estimation (`jl/calibration`)

This directory contains the scripts and data-processing workflows used to estimate species-specific parameters for **`WienerWaldWachstumsModellE.jl`**.

It is intentionally kept separate from the main package directory (`../WienerWaldWachstumsModellE/`) so that end users do not need to install heavy optimization, curve-fitting, or data-wrangling dependencies (`LsqFit`, `GLM`, `Optim`, `Interpolations`, `Integrals`, `DataFrames`, `CSV`, `CodecBzip2`).

## 📂 Contents

* **`yieldTabl`** – Fits dominant height curves (Levakovic models), mean height ratios, total volume yield (`GWL`), standing volume, and reference diameter trajectories from yield table data and writes them to `paramsYieldTableMode.toml`.
* **`formFactor`** – Estimates the $C^1$-continuous composite stem taper parameters (`hip`, `b`, `c2`) and residual standard deviations (`sigma_v`, `sigma_d`) from sectional stem measurements (e.g., [Didion et al., 2024](https://doi.org)) and exports them to `paramsStemTaper.toml`.

## 🚀 Adding Custom Tree Species

### 1. Fit and Save New Parameters

Both calibration scripts append or update species entries directly in the target `.toml` files using 4-letter species codes (e.g., `:PiAb`, `:FaSy`, `:AbAl`):

### 2. Parameter Inheritance & Cross-Species References

To avoid duplicating parameters across similar species, the TOML parsers in `WienerWaldWachstumsModellE` support cross-species references:
* **Stem Taper (`paramsStemTaper.toml`):** `bark = "PiAb"` reuses the bark thickness coefficients of Norway spruce while documenting the reference.
* **Biomass & Soil (`paramsBiomass.toml`, `paramsSoil.toml`):** `inherits = "FaSy"` inherits all properties of European beech, allowing you to override only species-specific exceptions (such as `wood_density` or individual compartment models).

### 3. Verify Changes

After updating any `.toml` file, run the package test suite to verify that all entries parse cleanly and satisfy geometric and mass-balance checks:

```julia-repl
pkg> activate ../WienerWaldWachstumsModellE
pkg> test
```