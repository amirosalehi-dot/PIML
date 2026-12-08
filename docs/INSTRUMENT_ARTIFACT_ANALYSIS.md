# Shared spectral features and instrument hypotheses

## Zenodo

The 22 unique traces show loss maxima between 5.75 and 7.18 GHz and real minima between 10.45 and 10.60 GHz. The materials were mostly collected in sequential timestamp blocks (PMMA, PP, PE, then TPE), so drift and material are confounded. The material timestamps span about 33 minutes and the sequence from initial air to final water spans about 43 minutes. The air and water scans bound neither solid-specific contact nor the absolute error. A common fixture or calibration response, contact and geometry variation, and extraction error all remain plausible. Real chemistry, multiple relaxation processes and other missing physics could contribute. A direct discrimination experiment would measure a low-loss certified reference along with randomized repositioned solid scans, documented geometry and repeated calibrations. [Trace and timestamp audit](../results/phase21/zenodo_trace_limits.csv) · [Phase 1 reference checks](../results/feasibility.md)

## Dryad PPC

All five exported curves step up in loss at 52.916 kHz, 203.28 kHz and 1.5306 MHz. The adjacent 37.797→52.916 kHz increases are 0.003741, 0.003278, 0.002211, 0.001196 and 0.001836 at 315 through 334 K. At 203.28 kHz the increases span 0.00444–0.00699, and at 1.5306 MHz 0.00831–0.00892. Centered second differences and leave-one-out local log-frequency line residuals show sharp common features. The ±2-neighbor local line lacks a calibrated null for correlated errors. With five temperatures from one series, these are candidate discontinuities at specified bins. A formal change-point significance claim would require stronger dependence and smoothness assumptions. The 334 K sampled maximum at 52.916 kHz is coincident with the first suspect bin. [Frequency diagnostics](../results/phase21/ppc_frequency_diagnostics.csv) · [Diagnostic figure](../results/phase21/ppc_diagnostics.png)

The paper describes a Novocontrol Alpha-A, short/open corrections and a 35 μm bulk spacer. Novocontrol documents selectable hardware ranges and multiple input voltage ranges. The archive has derived permittivities and MATLAB code but no per-sample range flags, raw standard spectra, or original instrument state, so range switching remains a hypothesis. Alternate explanations include fixture effects, processing, or a common feature superimposed on physical dispersion. [Article](https://doi.org/10.1021/acs.macromol.5c01457) · [Manufacturer](https://www.novocontrol.de/php/ana_alpha_main.php) · [Archive](https://doi.org/10.5061/dryad.5tb2rbpgs)

| T | Historical primary | Primary omit flagged bin | Primary cap 37.797 kHz | Full | Full omit 3 flagged bins |
|---|---:|---:|---:|---:|---:|
| 315 K | 17.70 Hz | 18.33 Hz | 19.56 Hz | 15.77 Hz | 16.88 Hz |
| 319 K | 115.22 Hz | 118.06 Hz | 123.73 Hz | 135.68 Hz | 142.31 Hz |
| 324 K | 1072.99 Hz | 1077.09 Hz | 1082.09 Hz | 1481.15 Hz | 1500.52 Hz |
| 330 K | 9125.62 Hz | 8840.76 Hz | 7969.54 Hz | 13679.56 Hz | 13529.93 Hz |
| 334 K | 30783.18 Hz | 29275.07 Hz | 22398.62 Hz | 54323.51 Hz | 53940.25 Hz |

These are same-objective joint HN fits without conductivity. Raw rows stay in the archive, masks list each removed frequency, and the three-bin exclusion is a sensitivity analysis rather than a corrected dataset. At 319 K deleting one bin moves the peak −1.2% to +3.6%, five contiguous bins −8.2% to +14.4%, and the full window +17.8%. At 324 K the corresponding changes are −1.8% to +0.9%, −7.1% to +5.6%, and +38.0%. Full-window fitting still shifts after deleting suspect bins. Adding tails changes both the spectral balance and the fitted α/β and baseline, while one deletion only perturbs a single point. The fit residual autocorrelation describes structured mismatch, including potential instrumental effects. That statistic cannot recover an independently measured noise covariance. [Window fits](../results/phase21/ppc_window_fits.csv) · [Contiguous deletion fits](../results/phase21/ppc_block_deletion.csv)
