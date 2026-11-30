"""
    Setup

System's parameter and simulation settings.
"""

# Settings
const D = 5e-2                                       # Noise intensity
const dt = 1e-2                                      # Timestep size
const T = 1e1                                        # Time horizon
const Ne = 200                                       # Number of conditioned paths
const ω = 1.0                                        # Linear coefficient
const x̃ = 0.0                                        # Shift
const x0 = 0.0                                       # Initial condition
const y = 1.0                                        # Termination condition

# Sample the OUP paths conditioned to hit y at T
function generate_samples()
  # Set the time grid and the OUP transition over one timestep
  t = range(0.0, T, step=dt)
  a = exp(-ω*dt)
  v = D/ω*(1 - exp(-2ω*dt))

  # Draw each step from the OUP transition conditioned on reaching y at T
  paths = zeros(Ne, length(t))
  for i in 1:Ne
    paths[i, 1] = x0
    for k in 1:length(t)-2
      b = exp(-ω*(T - t[k+1]))
      w = D/ω*(1 - exp(-2ω*(T - t[k+1])))
      λ = 1/v + b^2/w
      μ = (a*(paths[i, k] - x̃)/v + b*(y - x̃)/w)/λ
      paths[i, k+1] = x̃ + μ + randn()/sqrt(λ)
    end
    paths[i, end] = y
  end

  # Return the time grid and the conditioned paths
  return t, paths
end
