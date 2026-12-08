"""Reproduce the Phase 2.1 instrument and reported-time audits from public exports."""
import csv
import io
from datetime import datetime
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from scipy.optimize import least_squares

from phase1 import plt, read_archive, scan_manifest, valid_rows
from ppc_audit import TEMPERATURES, fit_model, predict, read_spectra, rmse

OUTPUT = Path("results/phase21")
SUSPECT_HZ = (52916., 203280., 1530600.)


def save(filename, records):
    with (OUTPUT / filename).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(records[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def zenodo():
    prn, s1p = read_archive()
    manifest, reps = scan_manifest(prn, s1p)
    output = []
    traces = {}
    for entry in manifest:
        name = entry["trace"]
        data = prn[name]
        if name == "short":
            continue
        x = data[valid_rows(data) & (data[:, 0] >= 1e9) & (data[:, 0] <= 20e9)]
        f, real, loss = x.T
        traces[name] = x
        if not entry["material"]:
            continue
        allowance = .05 * np.hypot(real, loss)
        tan_delta = loss / real
        output.append(dict(
            trace=name, material=entry["material"], representative=reps[name],
            timestamp=entry["touchstone_timestamp"],
            n=len(x), median_tan_delta=np.median(tan_delta),
            fraction_tan_delta_below_005=np.mean(tan_delta < .05),
            median_real=np.median(real), median_loss=np.median(loss),
            median_component_accuracy_scale=np.median(allowance),
            fraction_loss_below_accuracy_scale=np.mean(np.abs(loss) < allowance),
            loss_max_hz=f[np.argmax(loss)], real_min_hz=f[np.argmin(real)],
        ))
    save("zenodo_trace_limits.csv", output)
    summaries = []
    for material in sorted({row["material"] for row in output}):
        rows = [row for row in output if row["material"] == material and row["trace"] == row["representative"]]
        x = np.concatenate([traces[row["trace"]] for row in rows])
        times = [datetime.strptime(row["timestamp"], "%A, %B %d, %Y %H:%M:%S") for row in rows]
        summaries.append(dict(
            material=material, distinct_traces=len(rows), pooled_points=len(x),
            pooled_median_tan_delta=np.median(x[:, 2]/x[:, 1]),
            pooled_fraction_below_005=np.mean(x[:, 2]/x[:, 1] < .05),
            first_time=min(times).isoformat(), last_time=max(times).isoformat(),
            min_peak_hz=min(row["loss_max_hz"] for row in rows),
            max_peak_hz=max(row["loss_max_hz"] for row in rows),
            min_real_trough_hz=min(row["real_min_hz"] for row in rows),
            max_real_trough_hz=max(row["real_min_hz"] for row in rows),
        ))
    save("zenodo_material_limits.csv", summaries)
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.7), layout="constrained")
    for name in ("point1_pe", "point1_pp", "point1_PMMA", "point1_tpe"):
        f, re, im = traces[name].T
        for ax, value in zip(axes, (im/re, im, re), strict=True):
            ax.plot(f/1e9, value, label=name.split("_")[1].upper())
    axes[0].axhline(.05, color="black", linewidth=.8, linestyle="--")
    axes[0].legend(fontsize=8)
    for ax, label in zip(axes, ("Loss tangent", "Positive dielectric loss", "Real permittivity"), strict=True):
        ax.set(xlabel="Frequency (GHz)", ylabel=label)
        ax.grid(alpha=.2)
    fig.savefig(OUTPUT/"zenodo_probe_limits.png", dpi=180)
    plt.close(fig)


def local_diagnostics(f, values):
    """Leave-one-out local line residual on log frequency, using up to two neighbors each side."""
    log_f = np.log10(f)
    residual = np.full(len(f), np.nan)
    for i in range(1, len(f)-1):
        neighbors = [j for j in range(max(0,i-2), min(len(f),i+3)) if j != i]
        coefficient = np.polyfit(log_f[neighbors]-log_f[i], values[neighbors], 1)
        residual[i] = values[i] - coefficient[1]
    return residual


def fitted(f, y, mask):
    fit, starts = fit_model("hn", f[mask], y[mask], 1)
    er, el = rmse(y[mask], predict("hn", f[mask], fit.x))
    return fit, dict(n=int(mask.sum()), fitted_peak_hz=10**fit.x[2],
                     rmse_real=er, rmse_loss=el, alpha=fit.x[3], beta=fit.x[4],
                     failed_starts=sum(not r.success for _,r in starts))


def ppc():
    data_path = Path("data/dryad_ppc.zip")
    f, y = read_spectra(data_path)
    rows, masks, deletion, fits = [], [], [], {}
    primary = (f>=1)&(f<=1e5)
    flagged = np.isin(f,SUSPECT_HZ)
    windows = {
        "historical_primary": primary,
        "primary_without_flagged_bins": primary & ~flagged,
        "below_first_suspect_step": primary & (f < SUSPECT_HZ[0]),
        "full": np.ones(len(f), dtype=bool),
        "full_without_flagged_bins": ~flagged,
    }
    for temp, z in zip(TEMPERATURES,y.T,strict=True):
        for label, v in (("real",z.real), ("loss",-z.imag)):
            first = np.r_[np.nan,np.diff(v)]
            second = np.r_[np.nan,np.diff(v,2),np.nan]
            residual = local_diagnostics(f,v)
            rows.extend(dict(temperature_K=temp, component=label, frequency_hz=f[i],
                             previous_hz=f[i-1] if i else "", value=v[i], first_difference=first[i],
                             second_difference_centered=second[i], local_residual=residual[i],
                             flagged_bin=f[i] in SUSPECT_HZ) for i in range(len(f)))
        for name, mask in windows.items():
            fit, stats = fitted(f,z,mask)
            residual = (z[mask]-predict("hn",f[mask],fit.x)).imag
            rho = np.corrcoef(residual[:-1],residual[1:])[0,1]
            fits[temp,name] = stats
            masks.append(dict(temperature_K=temp, window=name,
                              excluded_hz=" ".join(map(str,f[~mask])), lag1_loss_residual=rho, **stats))
        if temp in (319,324):
            # Fit each deletion with the same multistart procedure as the unmasked fit.
            indices = np.flatnonzero(primary)
            original = fits[temp,"historical_primary"]["fitted_peak_hz"]
            for width in (1,3,5):
                for i in range(len(indices)-width+1):
                    remove = indices[i:i+width]
                    keep = primary.copy()
                    keep[remove] = False
                    _, stats = fitted(f,z,keep)
                    deletion.append(dict(temperature_K=temp, bins_removed=width,
                                         first_removed_hz=f[remove[0]], last_removed_hz=f[remove[-1]],
                                         fractional_peak_change=stats["fitted_peak_hz"]/original-1, **stats))
    save("ppc_frequency_diagnostics.csv",rows)
    save("ppc_window_fits.csv",masks)
    save("ppc_block_deletion.csv",deletion)
    with ZipFile(data_path) as archive:
        raw = archive.read("Supplementary Information/Figure S3c.csv").decode("utf-8-sig")
        duplicate = archive.read("Supplementary Information/Figure S4.csv").decode("utf-8-sig")
    def published(content):
        return np.array([[float(row[2]),float(row[3])] for row in csv.reader(io.StringIO(content))
                         if len(row)>3 and row[2].replace(".","",1).isdigit()])
    values = published(raw)
    np.testing.assert_array_equal(values,published(duplicate))
    t, tau = values.T
    target = np.log10(tau[1:])
    coefficients = np.polyfit(1/t[1:],target,1)
    arrhenius = np.polyval(coefficients,1/t[0])
    vft = least_squares(lambda p:p[0]+p[1]/(t[1:]-p[2])-target,
                        [-12,500,260],bounds=([-100,0,0],[100,1e5,315]),xtol=1e-13,ftol=1e-13)
    a,b,t0 = vft.x
    vft_pred = a+b/(t[0]-t0)
    observed = f[primary][np.argmax(-y[primary,0].imag)]
    fitted_peak = fits[315,"historical_primary"]["fitted_peak_hz"]
    results = {
        "published_315_K":tau[0], "sampled_315_K":1/(2*np.pi*observed),
        "joint_HN_315_K":1/(2*np.pi*fitted_peak),
        "VFT_loo_315_K":10**vft_pred, "Arrhenius_loo_315_K":10**arrhenius,
        "published_bulk_VFT_formula_315_K":np.exp(-19.9+233.7/(t[0]-300.7)),
    }
    save("ppc_315k_time_comparison.csv",[
        dict(method=name,temperature_K=t[0],tau_s=value,peak_hz=1/(2*np.pi*value))
        for name,value in results.items()])
    save("ppc_temperature_trend.csv",[dict(temperature_K=ti,published_tau_s=ta,
         arrhenius_tau_s=10**np.polyval(coefficients,1/ti), refitted_vft_tau_s=10**(a+b/(ti-t0)))
         for ti,ta in values])
    fig, axes = plt.subplots(2,2,figsize=(11,7),layout="constrained")
    for temp,z in zip(TEMPERATURES,y.T,strict=True):
        axes[0,0].semilogx(f,-z.imag,marker=".",label=f"{temp} K")
        axes[0,1].semilogx(f[1:],np.diff(-z.imag),marker=".")
        axes[1,0].semilogx(f,local_diagnostics(f,z.real),marker=".")
    for ax,label in zip(axes.flat,("Loss","Adjacent loss difference","Local ε′ residual"),strict=False):
        for step in SUSPECT_HZ: ax.axvline(step,color=".5",linestyle=":",linewidth=.8)
        ax.set(xlabel="Frequency (Hz)",ylabel=label)
    axes[0,0].legend(fontsize=8)
    ax=axes[1,1]
    tx=np.linspace(t[0],t[-1],150)
    ax.semilogy(t,tau,"o",label="Published")
    ax.semilogy(tx,10**(a+b/(tx-t0)),label="VFT (319–334 K)")
    ax.semilogy(tx,10**np.polyval(coefficients,1/tx),label="Arrhenius (319–334 K)")
    ax.semilogy(t[0],results["sampled_315_K"],"x",label="315 K sampled")
    ax.set(xlabel="Temperature (K)",ylabel="Peak time (s)")
    ax.legend(fontsize=8)
    fig.savefig(OUTPUT/"ppc_diagnostics.png",dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    OUTPUT.mkdir(parents=True,exist_ok=True)
    zenodo()
    ppc()
