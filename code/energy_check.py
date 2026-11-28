"""Scale-normalized diagnostic for a quadratic energy-decrease inequality.
A numerical diagnostic, not a proof or interval-arithmetic certificate.
"""
import numpy as np

def decrease_residual(x, new, coefficient, weights):
    """Check V(new)-V(x)+coefficient*||x||^2 <= 0.

    Scale the vectors before squaring, and use no additive floor in the
    residual denominator. Flag underflow-scale energies or a required decrease
    within 64 machine epsilons of the energy scale as resolution-limited.
    """
    scale = float(max(np.max(np.abs(x)), np.max(np.abs(new))))
    if scale == 0:
        return {"residual": None, "resolved": False, "reason": "zero_state"}
    xs, ys = x / scale, new / scale
    old_scaled = float(np.sum(weights * xs * xs))
    new_scaled = float(np.sum(weights * ys * ys))
    required_scaled = float(coefficient * np.sum(xs * xs))
    energy_scale = max(old_scaled, new_scaled)
    denominator = max(energy_scale, abs(required_scaled))
    residual = (new_scaled - old_scaled + required_scaled) / denominator
    fp = np.finfo(float)
    underflow_scale = scale < np.sqrt((64 * fp.tiny) / energy_scale)
    unresolved_decrease = required_scaled <= 64 * fp.eps * energy_scale
    reason = ("underflow_scale" if underflow_scale else
              "decrease_below_resolution" if unresolved_decrease else "resolved")
    return {"residual": float(residual), "resolved": reason == "resolved",
            "reason": reason, "required_fraction": required_scaled / energy_scale}

