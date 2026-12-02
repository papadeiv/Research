"""
    Main script

Run this file to compute and plot the bifurcation diagram.
"""

using CairoMakie

# Import local functions
include("src/setup.jl")
include("src/plotting.jl")

# Main algorithm
function main()
  # Parametrise the curve of equilibria by the state
  x = range(-x_max, x_max, length=Nx)
  ν = equilibria.(x)

  # Split the curve into the stable and unstable branches within the parameter range
  visible = abs.(ν) .≤ ν_max
  lower = visible .& (x .< 0) .& (Dg.(x) .< 0)
  middle = visible .& (Dg.(x) .≥ 0)
  upper = visible .& (x .> 0) .& (Dg.(x) .< 0)

  # Plot the results
  plot(x, ν, lower, middle, upper)
  save("bistable_saddle_node.pdf", fig)
end

# Execute main
main()
