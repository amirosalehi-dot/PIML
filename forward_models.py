"""Single-relaxation relative permittivity with ε* = ε′ − iε″."""

import numpy as np

EPSILON_0_F_M = 8.8541878128e-12
_LOG_TWO_PI = np.log(2 * np.pi)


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
    if f.dtype.kind not in "fiu" or not np.isfinite(f).all() or np.any(f < 0):
        raise ValueError("Frequency must contain finite, nonnegative real values in Hz.")
    f = f.astype(np.float64, copy=False)
    if not np.isfinite((epsilon_inf, delta_epsilon, tau_s, sigma_dc_s_m)).all():
        raise ValueError("Permittivity parameters must be finite.")
    if epsilon_inf < 0 or delta_epsilon < 0 or tau_s <= 0 or sigma_dc_s_m < 0:
        raise ValueError("Require nonnegative permittivity, strength and conductivity, and positive tau.")
    if not (0 < alpha <= 1 and 0 < beta <= 1):
        raise ValueError("Require 0 < alpha, beta <= 1.")

    if sigma_dc_s_m > 0 and np.any(f == 0):
        raise ValueError("Nonzero DC conductivity requires positive frequency.")

    with np.errstate(over="ignore", under="ignore", invalid="ignore", divide="ignore"):
        argument = 2j * np.pi * f * tau_s
        magnitude = np.abs(argument)
        extreme = ~np.isfinite(magnitude) | (magnitude > 1e150) | ((f > 0) & (magnitude < 1e-150))
        if np.any(extreme):
            # Rescale 1 + exp(q + iφ) before taking its complex log.
            q = alpha * (_LOG_TWO_PI + np.log(f) + np.log(tau_s))
            scale = np.maximum(q, 0)
            direction = np.exp(1j * np.pi * alpha / 2)
            log_denominator = scale + np.log(np.exp(-scale) + np.exp(q - scale) * direction)
            # Applying Δε inside the exponent avoids intermediate amplitude underflow.
            log_amplitude = np.log(delta_epsilon) - beta * log_denominator.real
            dipolar = np.exp(log_amplitude) * np.exp(-1j * beta * log_denominator.imag)
            response = epsilon_inf + dipolar
        else:
            if alpha != 1:
                argument = argument ** alpha
            denominator = 1 + argument
            if beta != 1:
                denominator = denominator ** beta
            response = epsilon_inf + delta_epsilon / denominator

        if sigma_dc_s_m > 0:
            denominator = 2 * np.pi * f * EPSILON_0_F_M
            if np.any(~np.isfinite(denominator) | (denominator < 1e-290)):
                loss = np.exp(np.log(sigma_dc_s_m) - _LOG_TWO_PI - np.log(f) - np.log(EPSILON_0_F_M))
                conduction = np.zeros_like(response)
                conduction.imag = loss
            else:
                conduction = 1j * sigma_dc_s_m / denominator
            if not np.isfinite(conduction).all():
                raise OverflowError("Conductive loss is outside the finite float64 range.")
            response = response - conduction
    if not np.isfinite(response).all():
        raise OverflowError("Permittivity is outside the finite float64 range.")
    return response


def _log_peak_ratio(alpha, beta):
    if not (0 < alpha <= 1 and 0 < beta <= 1):
        raise ValueError("Require 0 < alpha, beta <= 1.")
    angle = alpha / (2 + 2 * beta)
    with np.errstate(over="ignore"):
        return (np.log(beta) + np.log(np.sinc(angle * beta)) - np.log(np.sinc(angle))) / alpha


def _positive_exp(log_value, label):
    with np.errstate(over="ignore", under="ignore"):
        value = np.exp(log_value)
    if not np.isfinite(value) or value == 0:
        raise OverflowError(f"{label} is outside the positive float64 range.")
    return value


def peak_time_ratio(alpha, beta):
    """Return τ_peak / τ for the dipolar term with positive strength."""
    if not (0 < alpha <= 1 and 0 < beta <= 1):
        raise ValueError("Require 0 < alpha, beta <= 1.")
    angle = np.pi * alpha
    divisor = 2 + 2 * beta
    if alpha >= .01 and beta >= .01:
        return (np.sin(angle * beta / divisor) / np.sin(angle / divisor)) ** (1 / alpha)
    return _positive_exp(_log_peak_ratio(alpha, beta), "Dipolar peak-time ratio")


def dipolar_peak_hz(tau_s, *, alpha=1.0, beta=1.0):
    """Return the dipolar loss peak in Hz, excluding the conductive term."""
    if not np.isfinite(tau_s) or tau_s <= 0:
        raise ValueError("Tau must be finite and positive.")
    if alpha >= .01 and beta >= .01 and 1e-150 <= tau_s <= 1e150:
        period = 2 * np.pi * tau_s * peak_time_ratio(alpha, beta)
        if period >= np.finfo(np.float64).tiny:
            return 1 / period
    log_frequency = -_LOG_TWO_PI - np.log(tau_s) - _log_peak_ratio(alpha, beta)
    return _positive_exp(log_frequency, "Dipolar peak frequency")
