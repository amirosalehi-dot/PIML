"""Check bulk PPC spectra in Dryad Figure S3a and their dipolar peak fits."""
import argparse
import csv
import hashlib
import io
from pathlib import Path
from zipfile import ZipFile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import least_squares
from scipy.signal import find_peaks

from baseline import debye

SHA256 = "a1dfa4195c40e056d46fe8ed8f22cdbb9b1457714f1b2b4c3c85bac3a31381d2"
TEMPERATURES = (315, 319, 324, 330, 334)
WINDOWS = {
    "primary": (1, 1e5, 1),
    "low_cut": (3, 1e5, 1),
    "high_cut": (1, 3e4, 1),
    "full": (0, np.inf, 1),
    "loss_weighted": (1, 1e5, 3),
}


def read_spectra(path):
    with path.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != SHA256:
            raise ValueError("Archive does not match Dryad v440260.")
    with ZipFile(path) as archive:
        member = archive.read("Supplementary Information/Figure S3a.csv")
    rows = list(csv.reader(io.StringIO(member.decode("utf-8-sig"))))
    labels = [f"{t} K" for t in TEMPERATURES]
    if rows[3][0] != "Frequency (Hz)" or rows[4][2:7] != labels or rows[4][8:13] != labels:
        raise ValueError("Figure S3a has unexpected column labels.")
    values = np.array([[float(row[i]) for i in (0, *range(2, 7), *range(8, 13))]
                       for row in rows[6:] if any(row)])
    values = values[np.argsort(values[:, 0])]
    if not np.isfinite(values).all() or np.any(values[:, 0] <= 0) or np.any(np.diff(values[:, 0]) <= 0):
        raise ValueError("Invalid samples or repeated frequencies in Figure S3a.")
    return values[:, 0], values[:, 1:6] - 1j * values[:, 6:11]


def peak_ratio(alpha, beta):
    return (np.sin(np.pi * alpha * beta / (2 + 2 * beta))
            / np.sin(np.pi * alpha / (2 + 2 * beta))) ** (1 / alpha)


def predict(model, f, parameters):
    high, strength, log_peak, *shape = parameters
    tau_peak = 1 / (2 * np.pi * 10 ** log_peak)
    if model == "debye":
        return debye(f, (high, strength, np.log10(tau_peak)))
    alpha = shape[0]
    beta = shape[1] if model == "hn" else 1
    tau_hn = tau_peak / peak_ratio(alpha, beta)
    return high + strength / (1 + (2j * np.pi * f * tau_hn) ** alpha) ** beta


def fit_model(model, f, y, loss_weight):
    dimensions = {"debye": 0, "cole_cole": 1, "hn": 2}[model]
    bounds = ([1, 0, -2] + [.15] * dimensions, [4, 2, 8] + [1] * dimensions)
    outcomes = []

    def residual(params):
        diff = predict(model, f, params) - y
        return np.r_[diff.real, loss_weight * diff.imag]

    for log_peak in np.linspace(np.log10(f[0]), np.log10(f[-1]), 9):
        for shape_start in ((.45, .85) if dimensions else (1,)):
            start = [2.4, .30, log_peak] + [shape_start] * dimensions
            fit = least_squares(
                residual, start, bounds=bounds, max_nfev=1200,
                ftol=1e-10, xtol=1e-10, gtol=1e-10,
            )
            outcomes.append((start, fit))
    usable = [fit for _, fit in outcomes if fit.success and np.isfinite(fit.cost)]
    if not usable:
        raise RuntimeError(f"No converged {model} fits.")
    return min(usable, key=lambda fit: fit.cost), outcomes


def rmse(y, prediction):
    diff = prediction - y
    return np.sqrt(np.mean(diff.real ** 2)), np.sqrt(np.mean(diff.imag ** 2))


def write_rows(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def experiment(f, spectra, out):
    summaries, starts, observed = [], [], []
    primary_models = {}
    primary_low, primary_high, _ = WINDOWS["primary"]
    primary_mask = (f >= primary_low) & (f <= primary_high)
    for temperature, y in zip(TEMPERATURES, spectra.T, strict=True):
        for window, (low, high, loss_weight) in WINDOWS.items():
            mask = (f >= low) & (f <= high)
            x, signal = f[mask], y[mask]
            for model in ("constant", "debye", "cole_cole", "hn"):
                parameters, peak_hz, active = (), "", ""
                if model == "constant":
                    prediction = np.full(len(signal), np.mean(signal))
                else:
                    best, outcomes = fit_model(model, x, signal, loss_weight)
                    parameters = best.x
                    prediction = predict(model, x, parameters)
                    peak_hz = 10 ** parameters[2]
                    active = " ".join(map(str, best.active_mask))
                    for start, result in outcomes:
                        starts.append({
                            "temperature_K": temperature, "window": window, "model": model,
                            "start": " ".join(map(str, start)), "status": result.status,
                            "success": result.success, "cost": result.cost,
                            "solution": " ".join(map(str, result.x)), "message": result.message,
                        })
                error_real, error_loss = rmse(signal, prediction)
                summaries.append({
                    "temperature_K": temperature, "window": window, "model": model,
                    "n_frequencies": len(x), "first_Hz": x[0], "last_Hz": x[-1],
                    "loss_weight": loss_weight, "peak_Hz": peak_hz,
                    "peak_tau_s": 1 / (2 * np.pi * peak_hz) if peak_hz != "" else "",
                    "rmse_real": error_real, "rmse_loss": error_loss,
                    "parameters": " ".join(map(str, parameters)), "active_bounds": active,
                })
                if window == "primary" and model in ("debye", "hn"):
                    primary_models[temperature, model] = prediction
        x, loss = f[primary_mask], -y.imag[primary_mask]
        maxima, props = find_peaks(loss, prominence=0)
        for i, prominence in zip(maxima, props["prominences"], strict=True):
            observed.append({
                "temperature_K": temperature, "peak_Hz": x[i], "peak_loss": loss[i],
                "prominence": prominence, "primary_window_maximum": i == np.argmax(loss),
                "points_below": i, "points_above": len(x) - i - 1,
            })
    write_rows(out / "fits.csv", summaries)
    write_rows(out / "starts.csv", starts)
    write_rows(out / "observed_maxima.csv", observed)

    fig, axes = plt.subplots(2, 5, figsize=(15, 6), layout="constrained", sharex=True)
    for j, (temperature, y) in enumerate(zip(TEMPERATURES, spectra.T, strict=True)):
        for i, component in enumerate((np.real, lambda z: -np.imag(z))):
            ax = axes[i, j]
            ax.semilogx(f, component(y), ".-", label="Dryad export", color="#124559", markersize=3)
            for model, color in (("debye", "#66796f"), ("hn", "#bc4b27")):
                ax.semilogx(f[primary_mask], component(primary_models[temperature, model]),
                            color=color, label=model, lw=1.4)
            ax.axvspan(f[0], primary_low, color="#e9ecef", zorder=-1)
            ax.axvspan(primary_high, f[-1], color="#e9ecef", zorder=-1)
            ax.grid(alpha=.2)
        axes[0, j].set_title(f"{temperature} K")
        axes[1, j].set_xlabel("Frequency (Hz)")
    axes[0, 0].set_ylabel("Real permittivity ε′")
    axes[1, 0].set_ylabel("Loss factor ε″")
    axes[0, -1].legend(fontsize=8)
    fig.suptitle("Bulk PPC-100k spectra and joint dipolar fits | Dryad Fig. S3a")
    fig.savefig(out / "spectra.png", dpi=150)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--output", type=Path, default=Path("results/ppc"))
    args = parser.parse_args()
    f, spectra = read_spectra(args.archive)
    args.output.mkdir(parents=True, exist_ok=True)
    experiment(f, spectra, args.output)
    print(f"Processed {len(f)} frequencies at {spectra.shape[1]} temperatures.")


if __name__ == "__main__":
    main()
