using Pkg
Pkg.activate(@__DIR__)
Pkg.develop(PackageSpec(path = joinpath(@__DIR__, "..", "WienerWaldWachstumsModellE")))
Pkg.instantiate()

using Documenter
using WienerWaldWachstumsModellE

makedocs(
    sitename = "WienerWaldWachstumsModellE.jl",
    modules  = [WienerWaldWachstumsModellE],
    format   = Documenter.HTML(
        prettyurls = get(ENV, "CI", nothing) == "true",
      inventory_version = "0.1.0"
    ),
    pages = [
        "Overview" => "index.md",
    ],
    checkdocs = :exports
)
