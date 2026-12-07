"""Descriptive model checks on measured spectra with no assumed noise likelihood."""
import numpy as np
from scipy.optimize import least_squares, lsq_linear

from baseline import debye
from phase1 import (
    MATERIALS, OUTPUT, complex_permittivity, plt, read_archive, scan_manifest,
    trace_role, valid_rows, write_csv,
)

BOUNDS = ([1., 0., -13.], [6., 5., -7.])
WIDE = ([0., 0., -15.], [12., 20., -3.])


def stack(y):
    return np.r_[y.real, -y.imag]


def band_mask(x, scenario):
    floor, ceiling = (0.2e9, 20e9) if scenario == "down_to_200_MHz" else (1e9, 20e9)
    if scenario == "up_to_15_GHz":
        ceiling = 15e9
    f = x[:, 0]
    selected = (f >= floor) & (f <= ceiling)
    if scenario == "plus_100_kHz":
        selected |= f == 1e5
    return valid_rows(x) & selected


def profile(f, y, bounds):
    """For each log10(tau), fit bounded epsilon infinity and delta epsilon."""
    lower, upper = map(np.asarray, bounds)
    grid = np.linspace(lower[2], upper[2], 1 + int(round(40 * (upper[2] - lower[2]))))
    high = np.r_[np.ones(len(f)), np.zeros(len(f))]
    target = stack(y)
    rows = []
    for tau in grid:
        design = np.column_stack((high, stack(debye(f, (0, 1, tau)))))
        fit = lsq_linear(design, target, bounds=(lower[:2], upper[:2]), method="bvls")
        rows.append((tau, np.mean(fit.fun**2), *fit.x, int(fit.status)))
    return np.asarray(rows)


def fit_trace(f, y, bounds):
    lower, upper = map(np.asarray, bounds)
    constant = np.mean(y.real) - 1j * max(0., np.mean(-y.imag))

    def residual(p):
        return stack(debye(f, p) - y)

    prof = profile(f, y, bounds)
    best_grid = prof[np.argmin(prof[:, 1])]
    log_starts = np.linspace(lower[2] + .1, upper[2] - .1, 9)
    initial = [[np.clip(np.median(y.real) - .2, lower[0], upper[0]), .5, t]
               for t in log_starts]
    initial.append(list(best_grid[[2, 3, 0]]))
    fits = [least_squares(
        residual, p, bounds=bounds, x_scale=[1, 1, 1],
        ftol=1e-10, xtol=1e-10, gtol=1e-10, max_nfev=600,
    ) for p in initial]
    successful = [fit for fit in fits if fit.success]
    if not successful:
        raise RuntimeError("All starts failed for this trace")
    best = min(successful, key=lambda fit: fit.cost)
    return best, constant, initial, fits, prof


def rmse_components(residual):
    return np.sqrt(np.mean(residual.real**2)), np.sqrt(np.mean(residual.imag**2))


def run_fits(prn, representatives):
    summary, starts, profiles, diagnostics = [], [], [], {}
    for name, x in prn.items():
        if name != representatives[name] or not trace_role(name)[1]:
            continue
        scenarios = ["primary", "wide_bounds", "down_to_200_MHz", "up_to_15_GHz"]
        if np.any(valid_rows(x) & (x[:, 0] == 1e5)):
            scenarios.append("plus_100_kHz")
        for scenario in scenarios:
            bounds = WIDE if scenario == "wide_bounds" else BOUNDS
            b = x[band_mask(x, scenario)]
            f, y = b[:, 0], complex_permittivity(b)
            best, constant, initial, fits, prof = fit_trace(f, y, bounds)
            predicted = debye(f, best.x)
            const_mse = np.mean(stack(constant - y)**2)
            model_mse = np.mean(best.fun**2)
            near = prof[:, 1] <= model_mse + .05 * const_mse
            constant_real, constant_loss = rmse_components(constant - y)
            debye_real, debye_loss = rmse_components(predicted - y)
            summary.append(dict(
                trace=name, material=trace_role(name)[1], scenario=scenario, n=len(f),
                min_Hz=f[0], max_Hz=f[-1], negative_loss=np.sum(b[:, 2] < 0),
                high=best.x[0], strength=best.x[1], log10_tau_s=best.x[2],
                model_peak_GHz=1e-9/(2*np.pi*10**best.x[2]),
                active_bounds="|".join(map(str, best.active_mask)),
                constant_rmse_real=constant_real, constant_rmse_loss=constant_loss,
                debye_rmse_real=debye_real, debye_rmse_loss=debye_loss,
                constant_mse=const_mse, debye_mse=model_mse, failed_starts=sum(not fit.success for fit in fits),
                profile_failures=np.count_nonzero(prof[:, 4] <= 0),
                profile_near_lower=prof[near, 0].min() if near.any() else "",
                profile_near_upper=prof[near, 0].max() if near.any() else "",
            ))
            for p, fit in zip(initial, fits):
                starts.append(dict(
                    trace=name, scenario=scenario, start_high=p[0], start_strength=p[1], start_log10_tau_s=p[2],
                    final_high=fit.x[0], final_strength=fit.x[1], final_log10_tau_s=fit.x[2],
                    mse=np.mean(fit.fun**2), success=fit.success, status=fit.status, nfev=fit.nfev,
                ))
            for t, mse, high, strength, status in prof:
                profiles.append(dict(trace=name, scenario=scenario, log10_tau_s=t,
                                     mse=mse, high=high, strength=strength, solver_status=int(status)))
            if name.startswith("point1_"):
                diagnostics[name, scenario] = (f, y, predicted, constant, prof)
    return summary, starts, profiles, diagnostics


def plot_diagnostics(diagnostics):
    names = [f"point1_{material if material == 'PMMA' else material.lower()}" for material in MATERIALS]
    fig, axes = plt.subplots(2, 4, figsize=(15, 7), layout="constrained", sharex=True)
    for col, name in enumerate(names):
        f, y, prediction, constant, _ = diagnostics[name, "primary"]
        for i, ax in enumerate(axes[:, col]):
            observed_part = y.real if i == 0 else -y.imag
            for model, label, color in (
                (prediction, "Debye", "#006492"),
                (constant, "Constant", "#AD5A2A"),
            ):
                model_part = model.real if i == 0 else -model.imag
                ax.semilogx(f/1e9, observed_part-model_part, lw=1, color=color, label=label)
            ax.axhline(0, color=".4", lw=.7)
            ax.grid(alpha=.2)
        axes[0, col].set_title(MATERIALS[col])
        axes[1, col].set_xlabel("Frequency (GHz)")
    axes[0, 0].set_ylabel("ε′ residual")
    axes[1, 0].set_ylabel("ε″ residual")
    axes[0, 0].legend(fontsize=8)
    fig.suptitle("Position 1 residuals in the protocol band (observation minus fit)")
    fig.savefig(OUTPUT / "residuals.png", dpi=150)
    plt.close(fig)

    fig, axes = plt.subplots(1, 4, figsize=(15, 4.4), layout="constrained", sharey=True)
    for ax, name, material in zip(axes, names, MATERIALS):
        for (trace, scenario), (_, y, _, constant, prof) in diagnostics.items():
            if trace != name:
                continue
            shift = (prof[:, 1]-prof[:, 1].min()) / np.mean(stack(constant-y)**2)
            ax.plot(prof[:, 0], shift, lw=1.5, label=scenario.replace("_", " "),
                    linestyle="--" if scenario == "wide_bounds" else "-")
        ax.axhline(.05, color=".5", lw=.8, linestyle=":")
        ax.set_xlim(-13.25, -8.5)
        ax.set_title(material)
        ax.set_xlabel("log₁₀(τ / s)")
        ax.grid(alpha=.2)
    axes[0].set_ylabel("Excess MSE / constant-fit MSE")
    axes[-1].legend(fontsize=7)
    fig.suptitle("Position 1 cost profiles near the minima (full range in CSV)")
    fig.savefig(OUTPUT / "profiles.png", dpi=150)
    plt.close(fig)


def main():
    OUTPUT.mkdir(parents=True, exist_ok=True)
    prn, s1p = read_archive()
    _, representatives = scan_manifest(prn, s1p)
    summary, starts, profiles, diagnostics = run_fits(prn, representatives)
    write_csv("fit_summary.csv", summary)
    write_csv("fit_starts.csv", starts)
    write_csv("profiles.csv", profiles)
    plot_diagnostics(diagnostics)


if __name__ == "__main__":
    main()
