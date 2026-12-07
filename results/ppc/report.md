# Bulk PPC feasibility | Dryad Figure S3a

**Use 319 K and 324 K as the first retrospective sparse-complex-spectrum cases.** Both have a measured loss maximum, measured points on each side, and joint Havriliak–Negami fits broadly consistent with the published peak times. A single exported curve per temperature supports a spectrum-level comparison. It cannot establish measurement repeatability or independent relaxation-time truth.

## Provenance and observed peaks

The user-supplied 148,932-byte ZIP matches the SHA-256 recorded by Dryad v440260. The original bytes are preserved as `data/dryad_ppc.zip`. The ZIP lists 18 figure CSVs and the authors' MATLAB function. Figure S3a has 52 shared, distinct, approximately geometrically spaced frequencies from 0.10583 Hz to 3 MHz, with a median adjacent ratio of 1.4. It contains one finite ε′ column and one finite ε″ column per temperature, with no missing or negative loss values. All 52 samples and reported signs were retained. The headers confirm 315, 319, 324, 330 and 334 K, resolving the temperature discrepancy with the README. The CSV has no molar-mass convention or batch identifiers. The manuscript gives nominal number-average molar mass, while the README uses the symbol Mw. Keep the PPC-100k specimen label and cite the manuscript for its stated Mₙ. [Dryad](https://doi.org/10.5061/dryad.5tb2rbpgs) · [Supporting Information](https://doi.org/10.1021/acs.macromol.5c01457.s001)

| Temperature | Observed maximum within 1 Hz–100 kHz | Loss prominence | Joint HN peak | Peak from published time | Disposition |
|---|---:|---:|---:|---:|---|
| 315 K | 23.05 Hz | 0.03419 | 17.70 Hz | 2.39 Hz | Measured peak present. Keep the published-time discrepancy visible. |
| 319 K | 123.96 Hz | 0.02773 | 115.22 Hz | 124.34 Hz | First reconstruction candidate, with 14 lower and 19 higher measured points in the fit window. |
| 324 K | 933.36 Hz | 0.01692 | 1,073.04 Hz | 1,007.31 Hz | First reconstruction candidate, with 20 lower and 13 higher measured points in the fit window. |
| 330 K | 7.028 kHz | 0.00485 | 9.126 kHz | 7.879 kHz | Secondary case with a shallow high-frequency flank. |
| 334 K | 52.916 kHz | 0.00092 | 30.783 kHz | 33.577 kHz | Weak peak in this window, with one higher measured point before the cutoff. Use for sensitivity checks. |

Prominence is the observed loss peak's height above the higher of its two bases in the diagnostic window. The observed maximum is a sampled bin and has finite grid resolution. Published frequencies were converted as 1/(2π τ) from the bulk `Tau_(max)` entries in the archive member `Figure S3c.csv`. They describe the fitted dipolar contribution. The 315 K entry corresponds to 66.5 ms, versus 8.99 ms for this joint HN fit, with a visible loss maximum at 23.05 Hz. The published estimate and joint fit use different objectives and may use different preprocessing. The available exports do not establish the cause of the discrepancy. [Article, Eqs. 1–3](https://doi.org/10.1021/acs.macromol.5c01457) · [Observed maxima](observed_maxima.csv)

## Joint real-and-loss fits

The descriptive comparison fits a constant, Debye, Cole–Cole and Havriliak–Negami (HN) to both components under the convention ε* = ε′ − iε″. A direct frequency-of-peak parameter uses the paper's HN conversion for the pure dipolar term. The primary diagnostic window is 1 Hz–100 kHz, broadly covering the range used in the published panel and reducing the influence of the outer-band departures. It contains 34 frequencies, from 1.1155 Hz to 74.082 kHz. Test changes with a 3 Hz lower cutoff, a 30 kHz upper cutoff, the full band and tripled loss-residual weighting. Equal residual weights in the primary fit are a modeling choice in the absence of replicate-level noise estimates. No additional conductivity, electrode or fixture term was fitted. The 1,125 starts and their solver statuses are recorded.

| Temperature | Constant RMSE ε′ / ε″ | Debye RMSE ε′ / ε″ | Cole–Cole RMSE ε′ / ε″ | HN RMSE ε′ / ε″ |
|---|---:|---:|---:|---:|
| 319 K | 0.09427 / 0.01405 | 0.02463 / 0.02274 | 0.00418 / 0.00669 | 0.00161 / 0.00304 |
| 324 K | 0.08591 / 0.01939 | 0.01954 / 0.02064 | 0.00365 / 0.00507 | 0.00114 / 0.00223 |

HN represents both components better inside the diagnostic window. At 319 K the HN peak lies between 111 and 136 Hz across the tested windows and loss weighting. At 324 K it ranges from 1.02 to 1.12 kHz in the restricted-window and weighting checks, and shifts to 1.48 kHz across the full sweep. Full-band HN loss RMSE is 0.0124 at 319 K and 0.0135 at 324 K. Several spectra show a low-frequency increase in loss and a shared high-frequency rebound in the real part. The latter cannot be represented by the single positive-strength HN component. Its physical or instrumental origin remains unverified. These are in-sample, window-dependent diagnostics. [Spectrum overlays](spectra.png) · [Fit summaries](fits.csv) · [Optimizer starts](starts.csv)

## Author code and reconstruction limits

`Codes/BDS_analysis.m` takes sample, short and air impedance inputs as well as fixture parameters. These impedance traces and repeat IDs are absent from the figure archive. The routine converts Hz to rad/s, fits positive loss, tries two HN terms plus conductivity, one HN plus conductivity, and one HN without conductivity, and selects by MSE. Its shipped active calls use one start each. The supplement describes manual restarts and selective low-frequency preprocessing. In the two-HN fit expression, the second term's final denominator power uses the second shape exponent in the frequency product where Eq. 1 implies the second relaxation time. The supplied function also calls a plotting helper absent from the ZIP. The function was read for provenance, and the independent analysis implements the published single-dipolar equations directly. [Supporting Information, §7](https://doi.org/10.1021/acs.macromol.5c01457.s001)

For a later held-out evaluation, freeze a common in-band grid and use 5- and 13-frequency budgets on the two candidate traces. The 34-frequency diagnostic window cannot support the planned 49-frequency setting with held-out observations. Treat the temperature series as one dataset group. Use simulations with known parameters for recovery error and independent cases for generalization. The measured data can support held-out spectrum errors and consistency with published comparators. No adaptive or sparse benchmark was run during this audit.

Reproduce from the project directory:

```sh
python -m unittest -v
python ppc_audit.py data/dryad_ppc.zip
```
