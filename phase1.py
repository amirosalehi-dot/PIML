"""Audit Zenodo exports and compare traces at exact matching frequencies."""
import csv
import hashlib
import io
import re
from pathlib import Path
from zipfile import ZipFile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

MATERIALS = ("PE", "PP", "PMMA", "TPE")
DATA_HASHES = {
    "protocol.docx": "8da74fbb3844078b7e0d2607a12d42f9addc37b709071886999aecf847b565a0",
    "zenodo.zip": "247341674531347dc8e7229cfeacebe6f00e6030e6b917dfc78bc3a410643514",
}
OUTPUT = Path("results/phase1")


def write_csv(name, rows):
    with (OUTPUT / name).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def valid_rows(x):
    """Instrument sentinels and invalid frequencies only. Keep signed loss."""
    missing = (x[:, 1:] == 9999).any(axis=1)
    short_code = (x[:, 1:] == -1e6).all(axis=1)
    return np.isfinite(x).all(axis=1) & (x[:, 0] > 0) & ~missing & ~short_code


def complex_permittivity(x):
    return x[:, 1] - 1j * x[:, 2]


def trace_role(name):
    key = name.lower()
    if key.startswith("point"):
        return "position_label", key.split("_")[-1].upper()
    if key.startswith("repet_"):
        return "repeat_label", "PMMA"
    if key.startswith("repro_"):
        return "repro_label", re.sub(r"[0-9]", "", key.split("_")[-1]).upper()
    return "reference_or_standard", ""


def touchstone(contents):
    lines = contents.decode("ascii").splitlines()
    if next(line.split() for line in lines if line.startswith("#")) != [
        "#", "GHz", "S", "DB", "R", "50.00",
    ]:
        raise ValueError("Unexpected Touchstone format")
    stamp = next(line.removeprefix("! Date: ") for line in lines if line.startswith("! Date: "))
    raw = np.loadtxt(io.StringIO("\n".join(line for line in lines if line[:1] not in ("!", "#"))))
    raw[:, 0] *= 1e9
    return stamp, raw


def read_archive():
    for name, expected in DATA_HASHES.items():
        data = (Path("data") / name).read_bytes()
        if hashlib.sha256(data).hexdigest() != expected:
            raise ValueError(f"Unexpected SHA-256 for {name}")
    prn, s1p = {}, {}
    with ZipFile("data/zenodo.zip") as archive:
        for member in sorted(archive.namelist()):
            path = Path(member)
            if path.suffix == ".prn":
                raw = archive.read(member)
                if raw.splitlines()[0].split() != [b"frequency", b"e'", b"e''"]:
                    raise ValueError(f"Unexpected permittivity header in {path.name}")
                prn[path.stem] = np.loadtxt(io.BytesIO(raw), skiprows=1)
            if path.suffix == ".s1p":
                s1p[path.stem] = touchstone(archive.read(member))
    return prn, s1p


def scan_manifest(prn, s1p):
    rows, representatives = [], {}
    for name, x in prn.items():
        role, material = trace_role(name)
        pairing = "same_stem"
        sname = name
        if name == "Repet_PMMA 2":
            sname, pairing = "Repet_PMMA_1", "unconfirmed_unmatched_name_candidate"
        stamp, reflection = s1p[sname]
        same_grid = x.shape == reflection.shape and np.allclose(
            x[:, 0], reflection[:, 0], rtol=5e-6, atol=0.1,
        )
        if not same_grid or not np.all(np.diff(x[:, 0]) > 0):
            raise ValueError(f"Unexpected frequency grid for {name}")
        aliases = [
            other for other, y in prn.items() if other != name and np.array_equal(x, y)
        ]
        s_aliases = [
            other for other, (_, y) in s1p.items()
            if other != sname and np.array_equal(reflection, y)
        ]
        group = sorted([name, *aliases])[0]
        representatives[name] = group
        ok = valid_rows(x)
        band = ok & (x[:, 0] >= 1e9) & (x[:, 0] <= 20e9)
        y = x[band]
        delta = np.diff(x[:, 0])
        rows.append(dict(
            trace=name, material=material, role=role, s1p=sname, pairing=pairing,
            touchstone_timestamp=stamp, exact_prn_group=group, prn_aliases="|".join(aliases),
            s1p_aliases="|".join(s_aliases), rows=len(x), first_frequency_Hz=x[0, 0],
            second_frequency_Hz=x[1, 0], median_step_Hz=np.median(delta),
            max_grid_difference_Hz=np.max(np.abs(x[:, 0] - reflection[:, 0])),
            invalid_codes=np.count_nonzero(~ok), valid_rows_below_1_GHz=np.count_nonzero(ok & (x[:, 0] < 1e9)),
            negative_loss_valid=np.count_nonzero(ok & (x[:, 2] < 0)),
            first_real=x[0, 1], first_loss=x[0, 2],
            primary_rows=len(y), primary_min_Hz=y[0, 0] if len(y) else "",
            primary_max_Hz=y[-1, 0] if len(y) else "",
            negative_loss_primary=np.count_nonzero(y[:, 2] < 0),
        ))
    return rows, representatives


def matched_ranges(traces):
    """Return exact-grid pointwise ranges in the protocol's primary band."""
    common = traces[0][:, 0]
    for trace in traces[1:]:
        common = np.intersect1d(common, trace[:, 0])
    f = common[(common >= 1e9) & (common <= 20e9)]
    stacked = np.stack([trace[np.searchsorted(trace[:, 0], f), 1:] for trace in traces])
    return f, np.ptp(stacked, axis=0)


def variability(prn, representatives):
    rows = []
    for material in MATERIALS:
        for role in ("position_label", "repeat_label", "repro_label"):
            names = [name for name in prn if trace_role(name) == (role, material)]
            unique = sorted({representatives[name] for name in names})
            if len(unique) < 2:
                continue
            traces = [prn[name][valid_rows(prn[name])] for name in unique]
            f, ranges = matched_ranges(traces)
            med, p95, largest = np.percentile(ranges, [50, 95, 100], axis=0)
            rows.append(dict(
                material=material, role=role, traces="|".join(names), unique_exports=len(unique),
                matched_frequencies=len(f), median_real=med[0], median_loss=med[1],
                p95_real=p95[0], p95_loss=p95[1], max_real=largest[0], max_loss=largest[1],
            ))
    return rows


def features(prn, representatives):
    rows = []
    for name, x in prn.items():
        if representatives[name] != name or name == "short":
            continue
        y = x[valid_rows(x) & (x[:, 0] >= 1e9) & (x[:, 0] <= 20e9)]
        f, real, loss = y.T
        low = (f >= 2e9) & (f <= 3e9)
        high = (f >= 14e9) & (f <= 16e9)
        peak, trough = np.argmax(loss), np.argmin(real)
        rows.append(dict(
            trace=name, material=trace_role(name)[1],
            loss_max_GHz=f[peak]/1e9, loss_max=loss[peak],
            loss_max_above_low_flank=loss[peak]-np.median(loss[low]),
            loss_max_above_high_flank=loss[peak]-np.median(loss[high]),
            real_min_GHz=f[trough]/1e9, real_end_minus_min=real[-1]-real[trough],
        ))
    return rows


def plot_audit(prn, representatives):
    fig, axes = plt.subplots(2, 4, figsize=(15, 7), layout="constrained", sharex=True)
    colors = {"position_label": "#1D6584", "repro_label": "#AD5A2A", "repeat_label": "#557336"}
    for col, material in enumerate(MATERIALS):
        seen = set()
        for name, data in prn.items():
            role, family = trace_role(name)
            if family != material or representatives[name] != name:
                continue
            x = data[valid_rows(data) & (data[:, 0] >= 25e6)]
            for i in range(2):
                ax = axes[i, col]
                ax.semilogx(x[:, 0]/1e9, x[:, i+1], color=colors[role], alpha=.78,
                            lw=1, label=role.replace("_label", "") if role not in seen else "")
                ax.axvspan(.025, 1, color="0.94", zorder=-1)
                ax.grid(alpha=.17)
            seen.add(role)
        axes[0, col].set_title(material)
        axes[0, col].legend(fontsize=8)
        axes[1, col].set_xlabel("Frequency (GHz)")
    axes[0, 0].set_ylabel("Relative permittivity ε′")
    axes[1, 0].set_ylabel("Reported loss ε″")
    fig.suptitle("Polymer exports with exact duplicates counted once")
    fig.savefig(OUTPUT / "spectra.png", dpi=150)
    plt.close(fig)

    fig, axes = plt.subplots(2, 3, figsize=(13, 7), layout="constrained")
    for col, (names, title) in enumerate((
        (("freespace", "freespace_fin"), "Air checks"),
        (("water",), "Water reference"),
    )):
        for name in names:
            x = prn[name]
            x = x[valid_rows(x) & (x[:, 0] >= 25e6)]
            for i in range(2):
                axes[i, col].semilogx(x[:, 0]/1e9, x[:, i+1], lw=1, label=name)
                axes[i, col].axvspan(.025, 1, color="0.94", zorder=-1)
        axes[0, col].set_title(title)
        axes[0, col].legend(fontsize=8)
        axes[1, col].set_xlabel("Frequency (GHz)")
    for col in (0, 1):
        axes[0, col].set_ylabel("Relative permittivity ε′")
        axes[1, col].set_ylabel("Reported loss ε″")
    for i, ylabel in enumerate(("Relative permittivity ε′", "Reported loss ε″")):
        ax = axes[i, 2]
        for j, material in enumerate(MATERIALS):
            values = [x[0, i+1] for n, x in prn.items() if trace_role(n)[1] == material
                      and representatives[n] == n and valid_rows(x[:1])[0]]
            ax.scatter(np.full(len(values), j), values, s=18)
        ax.set_xticks(range(len(MATERIALS)), MATERIALS)
        ax.set_ylabel(ylabel)
        ax.grid(alpha=.17)
    axes[0, 2].set_title("Isolated 100 kHz polymer values")
    fig.savefig(OUTPUT / "references.png", dpi=150)
    plt.close(fig)


def main():
    OUTPUT.mkdir(parents=True, exist_ok=True)
    prn, s1p = read_archive()
    manifest, representatives = scan_manifest(prn, s1p)
    write_csv("scans.csv", manifest)
    write_csv("repeat_ranges.csv", variability(prn, representatives))
    write_csv("spectral_features.csv", features(prn, representatives))
    plot_audit(prn, representatives)


if __name__ == "__main__":
    main()
