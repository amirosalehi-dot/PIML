"""Single-relaxation relative permittivity with ε* = ε′ − iε″."""

import numpy as np

EPSILON_0_F_M = 8.8541878128e-12


def relative_permittivity(
    frequency_hz,
    epsilon_inf,
    delta_epsilon,
    tau_s,
    *,
    alpha=1.0,
    beta=1.0,
    sigma_dc_s_m=0.0,
):
    """Evaluate Debye, Cole–Cole, or HN at scalar or array frequencies.

    Alpha and beta are the exponents in [1 + (iωτ)^alpha]^beta.
    Use beta=1 for Cole–Cole and alpha=beta=1 for Debye. Tau is the model's
    scale in seconds. Zero frequency is supported for zero conductivity.
    """
    f = np.asarray(frequency_hz)
    if np.iscomplexobj(f) or not np.isfinite(f).all() or np.any(f < 0):
        raise ValueError("Frequency must contain finite, nonnegative real values in Hz.")
    if not np.isfinite((epsilon_inf, delta_epsilon, tau_s, sigma_dc_s_m)).all():
        raise ValueError("Permittivity parameters must be finite.")
    if epsilon_inf < 0 or delta_epsilon < 0 or tau_s <= 0 or sigma_dc_s_m < 0:
        raise ValueError("Require nonnegative permittivity, strength and conductivity, and positive tau.")
    if not (0 < alpha <= 1 and 0 < beta <= 1):
        raise ValueError("Require 0 < alpha, beta <= 1.")

    argument = 2j * np.pi * f * tau_s
    if alpha != 1:
        argument = argument ** alpha
    denominator = 1 + argument
    if beta != 1:
        denominator = denominator ** beta
    response = epsilon_inf + delta_epsilon / denominator

    if sigma_dc_s_m > 0:
        if np.any(f == 0):
            raise ValueError("Nonzero DC conductivity requires positive frequency.")
        response = response - 1j * sigma_dc_s_m / (2 * np.pi * f * EPSILON_0_F_M)
    return response


def peak_time_ratio(alpha, beta):
    """Return τ_peak / τ for the dipolar term with positive strength."""
    if not (0 < alpha <= 1 and 0 < beta <= 1):
        raise ValueError("Require 0 < alpha, beta <= 1.")
    angle = np.pi * alpha
    divisor = 2 + 2 * beta
    return (np.sin(angle * beta / divisor) / np.sin(angle / divisor)) ** (1 / alpha)


def dipolar_peak_hz(tau_s, *, alpha=1.0, beta=1.0):
    """Return the dipolar loss peak in Hz, excluding the conductive term."""
    if not np.isfinite(tau_s) or tau_s <= 0:
        raise ValueError("Tau must be finite and positive.")
    return 1 / (2 * np.pi * tau_s * peak_time_ratio(alpha, beta))
