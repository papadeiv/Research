"""
    Setup

System's parameter and simulation settings.
"""

# Settings
const ν_max = 1.0                                    # Parameter range
const x_max = 2.0                                    # State range
const Nx = 10000                                     # State resolution

# Dynamical system
g(x, ν) = ν + x - x^3                                # Drift
Dg(x) = 1 - 3x^2                                     # Jacobian
equilibria(x) = x^3 - x                              # Parameter value of the equilibrium x
