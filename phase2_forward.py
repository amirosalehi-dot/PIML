"""Generate deterministic forward-model cases and verify their dipolar peak locations."""

import argparse
import csv
from dataclasses import asdict, dataclass, replace
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import minimize_scalar

from forward_models import dipolar_peak_hz, peak_time_ratio, relative_permittivity

BAND_HZ = (1.0, 1e5)
N_FREQUENCIES = 101
PEAK_RTOL = 1e-5
EPSILON_INF = 2.4
DELTA_EPSILON = .35
MODEL_SHAPES = {"Debye": (1., 1.), "Cole–Cole": (.7, 1.), "HN": (.68, .47)}
PEAK_TARGETS = {
    "below band": .1,
    "lower edge": BAND_HZ[0],
    "inside band": 333.,
    "upper edge": BAND_HZ[1],
    "above band": 1e6,
}


@dataclass(frozen=True)
class Case:
    case_id: str
    model: str
    peak_placement: str
    alpha: float
    beta: float
    target_peak_hz: float
    tau_s: float
    sigma_dc_s_m: float = 0.0

    def dipolar_spectrum(self, f):
        return self._evaluate(f, 0.0)

    def total_spectrum(self, f):
        return self._evaluate(f, self.sigma_dc_s_m)

    def _evaluate(self, f, sigma_dc_s_m):
        return relative_permittivity(
            f, EPSILON_INF, DELTA_EPSILON, self.tau_s,
            alpha=self.alpha, beta=self.beta, sigma_dc_s_m=sigma_dc_s_m,
        )


def cases():
    output = []
    for model, (alpha, beta) in MODEL_SHAPES.items():
        model_id = model.lower().replace("–", "_")
        ratio = peak_time_ratio(alpha, beta)
        for placement, peak in PEAK_TARGETS.items():
            case_id = f"{model_id}_{placement.replace(' ', '_')}"
            tau = 1 / (2 * np.pi * peak * ratio)
            output.append(Case(case_id, model, placement, alpha, beta, peak, tau))
    hn_interior = next(case for case in output if case.case_id == "hn_inside_band")
    output.append(replace(hn_interior, case_id="hn_inside_band_dc", sigma_dc_s_m=8e-10))
    return output


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def verify(case, frequency, dipolar, total):
    analytic = dipolar_peak_hz(case.tau_s, alpha=case.alpha, beta=case.beta)
    # The numerical search evaluates the spectrum without using the peak formula.
    result = minimize_scalar(
        lambda log_f: case.dipolar_spectrum(10**log_f).imag,
        bounds=(-2, 7), method="bounded", options={"xatol": 1e-10},
    )
    numerical = 10**result.x
    relative_error = abs(numerical / analytic - 1)
    if not result.success or not np.isfinite(relative_error) or relative_error >= PEAK_RTOL:
        raise RuntimeError(f"{case.case_id}: numerical dipolar peak check failed ({relative_error:.3g}).")
    if not np.isclose(analytic, case.target_peak_hz, rtol=1e-12, atol=0):
        raise RuntimeError(f"{case.case_id}: analytic peak differs from its specification.")
    if not np.isfinite(total).all() or np.any(total.imag > 0):
        raise RuntimeError(f"{case.case_id}: nonfinite spectrum or invalid loss sign.")
    at_peak = np.isclose(frequency, case.target_peak_hz, rtol=1e-12, atol=0)
    return {
        "case_id": case.case_id, "analytic_dipolar_peak_hz": analytic,
        "numerical_dipolar_peak_hz": numerical, "relative_peak_error": relative_error,
        "sampled_dipolar_max_hz": frequency[np.argmin(dipolar.imag)],
        "sampled_total_max_hz": frequency[np.argmin(total.imag)],
        "sampled_points_below_peak": np.count_nonzero((frequency < case.target_peak_hz) & ~at_peak),
        "sampled_points_above_peak": np.count_nonzero((frequency > case.target_peak_hz) & ~at_peak),
    }


def plot_cases(output, synthetic_cases):
    wide = np.geomspace(.03, 3e6, 600)
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.2), layout="constrained")
    colors = ("#5764ab", "#007886", "#237447", "#b76816", "#ac4035")
    for model, ax in zip(MODEL_SHAPES, axes.flat):
        model_cases = [c for c in synthetic_cases if c.model == model and c.sigma_dc_s_m == 0]
        for case, color in zip(model_cases, colors, strict=True):
            ax.semilogx(wide, -case.dipolar_spectrum(wide).imag, label=case.peak_placement, color=color)
            ax.plot(case.target_peak_hz, -case.dipolar_spectrum(case.target_peak_hz).imag,
                    "o", color=color, markersize=3.8)
        ax.set_title(model if model != "HN" else "Havriliak–Negami")
    dc = synthetic_cases[-1]
    ax = axes[-1, -1]
    ax.loglog(wide, -dc.dipolar_spectrum(wide).imag, label="Dipolar only", color="#237447")
    ax.loglog(wide, -dc.total_spectrum(wide).imag, label="With DC conduction", color="#ac4035")
    ax.axvline(dc.target_peak_hz, color="#237447", linestyle=":", linewidth=1)
    ax.set_title("Havriliak–Negami with conductivity")
    ax.legend(fontsize=8)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", ncols=5, fontsize=9)
    for ax in axes.flat:
        ax.axvspan(*BAND_HZ, color="#e9edee", zorder=-5)
        ax.set(xlabel="Frequency (Hz)", ylabel="Relative dielectric loss ε″")
        ax.grid(alpha=.2)
    fig.suptitle("Synthetic dielectric loss and dipolar peak coverage")
    fig.savefig(output / "peak_coverage.png", dpi=150)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results/phase2"))
    output = parser.parse_args().output
    output.mkdir(parents=True, exist_ok=True)
    grid = np.geomspace(*BAND_HZ, N_FREQUENCIES)
    synthetic_cases = cases()
    case_rows, spectral_rows, checks = [], [], []
    for case in synthetic_cases:
        case_rows.append(dict(source="synthetic", **asdict(case), epsilon_inf=EPSILON_INF,
                              delta_epsilon=DELTA_EPSILON,
                              tau_peak_s=1 / (2 * np.pi * case.target_peak_hz)))
        dipolar = case.dipolar_spectrum(grid)
        total = case.total_spectrum(grid)
        checks.append(verify(case, grid, dipolar, total))
        for f, pure, complete in zip(grid, dipolar, total, strict=True):
            spectral_rows.append(dict(case_id=case.case_id, frequency_hz=f,
                                      epsilon_real=complete.real, epsilon_loss=-complete.imag,
                                      dipolar_loss=-pure.imag))
    write_csv(output / "cases.csv", case_rows)
    write_csv(output / "spectra.csv", spectral_rows)
    write_csv(output / "peak_checks.csv", checks)
    plot_cases(output, synthetic_cases)
    worst = max(row["relative_peak_error"] for row in checks)
    print(f"Verified {len(checks)} cases and generated {len(spectral_rows)} samples. "
          f"Maximum relative peak error: {worst:.3g}.")


if __name__ == "__main__":
    main()
