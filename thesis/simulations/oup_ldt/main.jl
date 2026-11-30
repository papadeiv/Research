"""
    Main script

Run this file to execute the simulation, analyse and plot the results.
"""

using CairoMakie

# Import local functions
include("src/setup.jl")
include("src/processing.jl")
include("src/plotting.jl")

# Main algorithm
function main()
  # Generate the sample paths that hit y at T
  t, paths = generate_samples()

  # Compute the actions of the linear path and of the instanton and their probabilities over the time horizons
  horizons = range(dt, T, step=dt)
  actions = [linear_action.(horizons), instanton_action.(horizons)]
  probabilities = [exp.(-S/(2D)) for S in actions]

  # Plot the results
  plot(t, paths, horizons, actions, probabilities)
  save("oup_ldt.pdf", fig)
end

# Execute main
main()
