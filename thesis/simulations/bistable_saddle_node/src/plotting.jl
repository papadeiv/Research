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
              xlabelsize=labels, ylabelsize=labels
             )
end

# Create and format the figure
fig = Figure(size=(900, 450))
ax = panel(fig[1, 1])

# Set the 2:1 box
colsize!(fig.layout, 1, Aspect(1, 2.0))

# Set the axes labels and ranges
ax.xlabel = L"\nu"
ax.ylabel = L"x"
ax.limits = (-ν_max, ν_max, nothing, nothing)

# Generate the plot
function plot(x, ν, lower, middle, upper)
  # Plot the stable branches
  lines!(ax, ν[lower], x[lower], color=:blue, linewidth=3)
  lines!(ax, ν[upper], x[upper], color=:blue, linewidth=3)

  # Plot the unstable branch
  lines!(ax, ν[middle], x[middle], color=:red, linewidth=3)

  # Fit the figure to the panel
  resize_to_layout!(fig)
end
