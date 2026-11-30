"""
    Processing

Routines to postprocess and analyse the results of a simulation.
"""

# Instanton and linear path connecting x0 = 0 to y at time τ
instanton(t, τ) = y*sinh(ω*t)/sinh(ω*τ)
linear_path(t, τ) = y*t/τ

# Actions of the instanton and of the linear path over the time horizon τ
instanton_action(τ) = ω*y^2*(exp(2ω*τ) - 1)/(4*sinh(ω*τ)^2)
linear_action(τ) = y^2/(2τ)*(1 + ω*τ + (ω*τ)^2/3)
