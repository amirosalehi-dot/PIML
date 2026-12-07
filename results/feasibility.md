# Phase 1 feasibility | Zenodo polymer measurements

December 7, 2026. **All four polymers are provisionally suitable for retrospective reconstruction of the exported spectra within the protocol band. None supports interpreting the fitted single-Debye time as an intrinsic material relaxation time.** The strongest evidence against that interpretation is the disagreement between the observed loss maximum and the fitted maximum, together with the high-frequency recovery in real permittivity. The cause of the shared shape is unresolved. [Zenodo record and protocol](https://doi.org/10.5281/zenodo.15662398)

The later upload review matched both copies of each Zenodo file to the originals by SHA-256. The additional PPC papers provide an external candidate for a separate instrument and frequency band. See the [full-text follow-up](../docs/SOURCE_REVIEW.md).

## Measurement audit

- Verified both bundled files against their published MD5 values and recorded SHA-256 in the analysis. The study used a Keysight N1501A open-ended coaxial probe, with an open, short and water calibration described in the Word protocol. The protocol gives a **1–20 GHz polymer range** and quotes a generic probe lower limit of 200 MHz. The separate PDF mentioned there was neither bundled nor listed in the Zenodo v1 file manifest. Contact pressure, specimen identities, thickness, temperature and the mapping of repeat labels to physical repositioning remain unverified.
- There are 31 PRN exports and 31 Touchstone exports. Touchstone declares GHz and supplies S11 in dB and degrees at 50 Ω. PRN headers give ε′ and ε″. Its frequencies match Touchstone after conversion to Hz and allowance for PRN rounding (maximum difference 50 kHz). The convention used here is ε* = ε′ − iε″. The protocol describes both loss factor and loss tangent, but the polymer extraction text and PRN header explicitly identify ε″. Signed values are preserved.
- Five pairs have identical numerical PRN and S11 sweeps and matching S11 timestamps. They are `point1_*` with `repro_*2` for all four materials, plus `Repet_PMMA_2` with `repro_PMMA`. This leaves 22 unique polymer exports across four families and four standards/reference exports. Same-stem pairs were treated as paired representations, with `Repet_PMMA 2.prn` and `Repet_PMMA_1.s1p` listed as an unconfirmed unmatched-name candidate. `point`, `Repet` and `repro` denote position, repeat and reproducibility labels. Treat within-label spreads as descriptive, since the scan sequence and independent specimens are unverified.
- Each export has an isolated 100 kHz reading followed by 25.0999 MHz and approximately 25 MHz linear spacing through 20 GHz. Twelve PRN files flag the 100 kHz values with 9999. The short has `-1000000` in both permittivity columns in its other 800 rows and is a calibration standard. Use 761 points per polymer export from 1.0001–20 GHz. Keep valid low-frequency rows for diagnostics. No polymer losses are negative in the primary band. There are 65 negative values in the 27 polymer files across all valid exported rows before deduplication. Both negative and positive out-of-band values are visible in the spectral plots and the 100 kHz diagnostic panel. Shading denotes frequencies below the polymer protocol band.
- The early and late air records have in-band real permittivity means of 0.9817 and 0.9786. At matched frequencies the median absolute difference is 0.0029 in ε′ and 0.0017 in ε″, and the maxima are 0.0181 and 0.0117. Air loss ranges from about −0.010 to +0.014 across both scans. The water reference shows ε′ decreasing from 79.02 to 38.29 and a loss maximum of 37.08 around 17.1 GHz. The protocol describes end-of-campaign water validation. The single supplied water record, its timestamp after the polymer sweeps and its plausible shape are consistent with that role. The record is insufficient to quantify absolute calibration accuracy without a temperature and an independently documented reference curve. Air differences are diagnostics in air and cannot bound contact or calibration errors in solids.

See [scan manifest](phase1/scans.csv), [spectra](phase1/spectra.png), [references and 100 kHz diagnostic](phase1/references.png) and [matched-frequency repeat ranges](phase1/repeat_ranges.csv).

## What the fits show

At fixed τ the single-Debye model predicts
```text
ε′  = ε∞ + Δε / (1 + (2πfτ)^2)
ε″ = Δε (2πfτ) / (1 + (2πfτ)^2)
```
For Δε > 0 the real part decreases monotonically and the positive loss peaks at f = 1/(2πτ). If all observations lie far below the peak, ε′ mostly sees the sum ε∞ + Δε and the loss mostly sees the product Δετ. Far above the peak the loss mostly sees Δε/τ. Both flanks improve the prospects for separating these quantities, but the shape of both components should agree with the model.

Fit an independent constant for each component, with nonnegative constant loss, and a constrained three-parameter Debye model. Each valid frequency and component gets equal weight for the descriptive fit. Equal weight reflects the absence of a defensible covariance estimate. The grid is approximately linear in frequency, so this objective gives greater weight per decade at higher frequencies. All inputs stay in Hz. The cost profile fixes log₁₀(τ/s) every 0.025 decades and fits ε∞ and Δε by bounded linear least squares. Multistart nonlinear fits use nine deterministic log-time starts and one profile-informed start per scenario. The primary bounds are ε∞ ∈ [1, 6], Δε ∈ [0, 5], and log₁₀(τ/s) ∈ [−13, −7]. The sensitivity run uses [0, 12], [0, 20] and [−15, −3]. The plotted 0.05 threshold corresponds to an excess MSE of 5% of the constant-fit MSE on the same window. This is a descriptive scale for the cost shape. It has no confidence interpretation.

| Material and trace IDs | Median position range ε′ / ε″ | Observed and Debye loss maxima, GHz | Position 1 RMSE ε′ / ε″, constant → Debye | Decision and rationale |
|---|---:|---:|---|---|
| PE · `point1_pe`–`point3_pe`, `repro_pe`, `repro_pe1`, `repro_pe2` | 0.05510 / 0.00560 | 6.18–7.15 / 3.90–3.96 | 0.080 / 0.057 → 0.041 / 0.035 | Reconstruction only. Position-to-position amplitude varies. The measured real part rebounds by 0.103–0.121 from its minimum to 20 GHz. |
| PP · `point1_pp`–`point3_pp`, `repro_pp`, `repro_pp1`, `repro_pp2` | 0.21694 / 0.01408 | 5.75–7.18 / 3.96–4.16 | 0.058 / 0.039 → 0.031 / 0.024 | Reconstruction only, with position retained. Position variation exceeds the spread within the reproducibility-labeled series. The real rebound is 0.074–0.095. |
| PMMA · `point1_PMMA`–`point3_PMMA`, `Repet_PMMA*`, `repro_PMMA*` | 0.36518 / 0.02620 | 7.00–7.05 / 3.93–4.17 | 0.102 / 0.070 → 0.050 / 0.042 | Reconstruction only, with position retained. The repeat-labeled curves agree closely while the positions differ substantially. The real rebound is 0.132–0.149. |
| TPE · `point1_tpe`–`point3_tpe`, `repro_tpe`, `repro_tpe1`, `repro_tpe2` | 0.01036 / 0.00424 | 6.90–7.00 / 3.81–3.83 | 0.118 / 0.090 → 0.063 / 0.059 | Reconstruction only. Consistent across positions, with a real rebound of 0.185–0.201 and structured fit residuals. |

All values are for the shared 1.0001–20 GHz grid. The position range is computed across the three position-labeled traces at each frequency, then summarized by the median across frequency. For PMMA the corresponding repeat-labeled median ranges are 0.00146 in ε′ and 0.00114 in ε″. Observed and modeled maxima and rebounds span the distinct exports in each material. Alias groups and exact identifiers are in the manifest. Reference and group differences cannot be substituted for an observation-noise likelihood.

Across 101 trace/window combinations, all 1,010 starts returned a successful SciPy status, and the profiles had no failed grid solves. The 22 primary minima were interior and essentially unchanged under widened bounds. Position 1 minima shifted by about 0.06–0.08 decades when the sweep was truncated at 15 GHz and by about 0.01–0.02 when extended down to 200 MHz. Adding the isolated 100 kHz reading shifted PE, PP and TPE position 1 by 1.60–1.88 decades and drove the strength to its upper bound. PMMA position 1 flags that reading, so this sensitivity case was skipped for that trace. A stable minimum in the primary band and lower error than a constant are both compatible with a physically inadequate model. The high-frequency real minima occur around 10.45–10.60 GHz across all four material families. This shared frequency invites checks of geometry, contact and extraction before trying more flexible relaxation laws. The small air residuals do not show a loss maximum of comparable size in the same band.

See [spectral features](phase1/spectral_features.csv), [fit summaries](phase1/fit_summary.csv), [start-level outcomes](phase1/fit_starts.csv), [profile grid](phase1/profiles.csv), [residuals](phase1/residuals.png) and [cost profiles](phase1/profiles.png).

## Reproduction and remaining evidence

From the project root with the bundled requirements installed:

```sh
python -m unittest -v
python phase1.py
python phase1_fit.py
```

The original run was reproduced separately with Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0 and Matplotlib 3.10.8. Its 31-row inventory matched the archive reference, all 150 synthetic fits succeeded and the median absolute log-time errors were 0.009393, 0.004548 and 0.002528 decades for the three budgets. The original OpenPoly audit also reproduced its stored tables in a separate working copy. The Phase 1 fits themselves are deterministic and use no train/test split. A later reconstruction benchmark requires frozen grouped splits and an independent evaluation grid.

Before reconsidering a Zenodo relaxation-time interpretation, obtain the protocol PDF or independent provenance for that instrument. The separately acquired bulk PPC data have been verified and audited. See the [PPC report](ppc/report.md) for the cases with visible flanks, and the [Phase 1 closeout](../docs/PHASE1.md) for both datasets. Reconstruction is scoped to held-out frequencies within the recorded band and needs its own validation. These four material families are exploratory and give no independent material-wide generalization estimate. The Phase 0 comparison and citation verification levels are in [Phase 0 notes](../docs/PHASE0.md) and [literature.csv](../docs/literature.csv).
