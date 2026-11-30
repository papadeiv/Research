"""
    Plotting

Routines to format and render the plot results of a simulation.
"""

# Axes formats
const border = 2.0
const labels = 20

# Generate and format a panel of the figure
function panel(position)
  return Axis(position,
              spinewidth=border,
              xgridvisible=false, ygridvisible=false,
              xtickalign=1, ytickalign=1,
              xtickwidth=border, ytickwidth=border,
              xticklabelsize=labels, yticklabelsize=labels,
              xlabelvisible=false, ylabelvisible=false,
              xticklabelsvisible=false, yticklabelsvisible=false,
              xlabelsize=labels, ylabelsize=labels
             )
end

# Create and format the figure
fig = Figure(size=(900,900))
ax_paths = panel(fig[1, 1])
ax_actions = panel(fig[2, 1])
ax_probabilities = panel(fig[3, 1])

# Set the 2:1 boxes
colsize!(fig.layout, 1, Aspect(1, 2.0))

# Show the labels of the vertical axes and of the top and bottom horizontal axes
for ax in (ax_paths, ax_actions, ax_probabilities)
  ax.ylabelvisible = true
  ax.yticklabelsvisible = true
end
for ax in (ax_paths, ax_probabilities)
  ax.xlabelvisible = true
  ax.xticklabelsvisible = true
end
ax_paths.xlabel = L"t"
ax_paths.ylabel = L"X_t"
ax_actions.ylabel = L"S"
ax_probabilities.xlabel = L"T"
ax_probabilities.ylabel = L"P"

# Set the axes ranges
ax_paths.limits = (0.0, T, nothing, nothing)
ax_actions.limits = (0.0, T, 0.0, 5.0)
ax_probabilities.limits = (0.0, T, 0.0, nothing)

# Generate the plot
function plot(t, paths, horizons, actions, probabilities)
  # Plot the sample paths that hit y at T
  for i in 1:Ne
    lines!(ax_paths, t, paths[i, :], color=(:black, 0.2), linewidth=1)
  end

  # Plot the linear path and the instanton connecting x0 to y at T
  lines!(ax_paths, t, linear_path.(t, T), color=:blue, linewidth=3)
  lines!(ax_paths, t, instanton.(t, T), color=:red, linewidth=3)

  # Plot the actions and the probabilities of the linear path and of the instanton
  for (j, color) in enumerate((:blue, :red))
    lines!(ax_actions, horizons, actions[j], color=color, linewidth=3)
    lines!(ax_probabilities, horizons, probabilities[j], color=color, linewidth=3)
  end

  # Fit the figure to the panels
  resize_to_layout!(fig)
end
