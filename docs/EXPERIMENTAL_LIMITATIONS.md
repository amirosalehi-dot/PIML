# Experimental limitations and working classifications

The archived FTPO protocol explicitly names the N1501A high-temperature coaxial probe. The applicable network analyzer range is 200 MHz–20 GHz, with a material-dependent upper limit of 110/|√εr*| GHz. The protocol specifies 1–20 GHz for these measurements. Keysight recommends tan δ > 0.05 and ε′ < 100, and lists ±5% of |ε*| for each component for the high-temperature probe. The slim probe has ±10% and differs in frequency range and specimen geometry. The stated typical accuracy is an application-level scale. Applying it as a per-frequency noise standard deviation would be unjustified. [Keysight specifications](https://helpfiles.keysight.com/csg/N1500A/Opt.004_Probe_Characteristics_and_Specifications.htm) · [Overall accuracy](https://helpfiles.keysight.com/csg/N1500A/Opt.004_Overall_Measurement_Accuracy.htm) · [Zenodo protocol](https://doi.org/10.5281/zenodo.15662398)

The high-temperature geometry recommendation is diameter >20 mm and thickness ≥20/|√εr*| mm, roughly 12–14 mm for ε′ around 2–3. The guide assumes a homogeneous, isotropic, nonmagnetic specimen, with a single smooth flat surface and gap-free contact. The archived protocol describes air/short/water calibration, lift-and-lower contact and a final water check. The specimen dimensions, contact pressure, calibration temperatures, and full acquisition setup PDF are absent. Calibration verification requires the error contributions from the standards and probe model. [Keysight specifications](https://helpfiles.keysight.com/csg/N1500A/Opt.004_Probe_Characteristics_and_Specifications.htm) · [Zenodo protocol](https://doi.org/10.5281/zenodo.15662398)

| Material | Position 1 median tan δ | Position 1 below 0.05 | Distinct pooled below 0.05 | Position 1 median loss / median typical accuracy scale | Current use |
|---|---:|---:|---:|---:|---|
| PE | 0.03344 | 61.76% | 62.31% | 0.0751 / 0.1097 | Instrument-limited robustness and reconstruction |
| PP | 0.03477 | 67.28% | 65.97% | 0.0652 / 0.0940 | Instrument-limited robustness, retain position |
| PMMA | 0.04335 | 55.45% | 55.58% | 0.1063 / 0.1210 | Instrument-limited robustness, retain position and repeat labels |
| TPE | 0.04014 | 57.42% | 57.53% | 0.1106 / 0.1351 | Instrument-limited robustness and reconstruction |
| PPC 319 K | — | — | — | — | Primary experimental reference for stability and reconstruction |
| PPC 324 K | — | — | — | — | Secondary reference, with meaningful window sensitivity |
| PPC 315 K | — | — | — | — | Published-time discrepancy investigation |
| PPC 330 K | — | — | — | — | Limited high-frequency flank and conductivity stress |
| PPC 334 K | — | — | — | — | Observed maximum falls on suspect bin, unreliable peak evidence |

The magnitude comparison uses 0.05 hypot(ε′, ε″) per sample. Pooling gives equal weight to the 761 common-band frequencies in each unique export after exact alias grouping. Separate per-trace counts and timestamps are available. [Trace audit](../results/phase21/zenodo_trace_limits.csv) · [Material summaries](../results/phase21/zenodo_material_limits.csv) · [Figure](../results/phase21/zenodo_probe_limits.png)

Keep Zenodo for discrepancy analysis, measurement robustness, exploratory spectral reconstruction, artifact investigations and out-of-distribution tests. Use fitted values as model outputs. PPC is a separate capacitor-based experiment with different hardware and frequency range. Its published dipolar times are model-derived comparators, and the archive has one complex export per temperature without individual experimental repeats. [PPC instrument analysis](INSTRUMENT_ARTIFACT_ANALYSIS.md)
