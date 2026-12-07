# Phase 1 closeout

**Ready for project-owner review.** This release records the measurement audits and feasibility decisions. The next phase requires the project owner's approval.

## Questions answered

The goal was to determine where public measurements support reconstruction of a complex dielectric spectrum and where the loss data are consistent with a physically meaningful relaxation time. We checked file provenance, frequency coverage, units, sign, repeated or aliased exports, and the sensitivity of descriptive fits to model, frequency window, initialization and bounds. Reported quantities are in-sample diagnostics from the public exports. Parameter recovery against known truth was evaluated only in the original synthetic check. [Protocol](PLAN.md) · [Methods](METHODS.md)

| Dataset and case | Phase 1 evidence | Decision |
|---|---|---|
| Zenodo PE | Five distinct exports. Observed loss maxima 6.18–7.15 GHz versus 3.90–3.96 GHz for Debye. | In-band reconstruction only. Keep position variation visible. |
| Zenodo PP | Five distinct exports. Observed loss maxima 5.75–7.18 GHz versus 3.96–4.16 GHz for Debye. | In-band reconstruction only, with position retained. |
| Zenodo PMMA | Seven distinct exports. The repeat-labeled curves agree closely and the positions differ substantially. Observed loss maxima 7.00–7.05 GHz versus 3.93–4.17 GHz for Debye. | In-band reconstruction only, with position retained. |
| Zenodo TPE | Five distinct exports. The real-permittivity rebound and loss residuals are consistent across scans. Observed loss maxima 6.90–7.00 GHz versus 3.81–3.83 GHz for Debye. | In-band reconstruction only. |
| Dryad PPC, 319 K and 324 K | Measured loss maxima at 123.96 and 933.36 Hz. Joint HN peaks at 115.22 and 1,073.04 Hz, compared with 124.34 and 1,007.31 Hz implied by published fit times. | First cases for retrospective 5- and 13-frequency reconstruction. Published fit times can serve as comparators. |
| Dryad PPC, 315 K | Observed loss maximum at 23.05 Hz, while the published fit time implies 2.39 Hz. The available exports leave the cause unresolved. | Retain as a discrepancy case. |
| Dryad PPC, 330 K and 334 K | Shallow high-frequency flanks. At 334 K the peak and shape estimates are sensitive to the frequency window. | Retain as sensitivity cases. |

Full trace IDs, calibration and position diagnostics, residuals, and fit profiles are in the [Zenodo report](../results/feasibility.md). The [PPC report](../results/ppc/report.md) documents observed peak prominence, joint model comparisons, fit windows, and the comparison to the authors' analysis. [Zenodo data](https://doi.org/10.5281/zenodo.15662398) · [Dryad data](https://doi.org/10.5061/dryad.5tb2rbpgs) · [PPC article](https://doi.org/10.1021/acs.macromol.5c01457)

## Limits that carry forward

- **Zenodo provenance.** Five alias pairs leave 22 unique polymer exports and four standard or reference exports. Repeat and position labels do not establish independent specimens. The acquisition PDF referred to by the protocol is absent, leaving contact, specimen, and acquisition details open. The 1.0001–20 GHz primary band excludes a 100 kHz reading and the other frequencies below the stated protocol band. The real-component rebound occurs near the same frequency across materials and its origin remains unresolved. [Scan manifest](../results/phase1/scans.csv) · [Matched-frequency ranges](../results/phase1/repeat_ranges.csv) · [Zenodo spectra](../results/phase1/spectra.png)
- **PPC provenance and model limits.** The archive contains one exported complex curve per temperature, without the raw fixture impedance traces or independent repeat IDs. The 34-frequency diagnostic window supports 5- and 13-frequency budgets with held-out samples. Full-band PPC fits are poorer, and the 324 K fitted peak moves to about 1.48 kHz when the full sweep is used. Treat the temperature series as one dataset group. [PPC spectra](../results/ppc/spectra.png) · [PPC fits](../results/ppc/fits.csv)
- **Interpretation.** Optimizer convergence and an interior minimum demonstrate a stable numerical solution under the assumed fitting setup. They do not establish model adequacy or uncertainty. The descriptive cost profiles and observed ranges do not provide confidence intervals. [Zenodo profiles](../results/phase1/profiles.png) · [Zenodo fit starts](../results/phase1/fit_starts.csv) · [PPC fit starts](../results/ppc/starts.csv)
- **Comparators.** Prior work covers supervised Cole–Cole inversion and robust impedance design. A later frequency-selection comparison should use matched observation budgets, a common held-out grid, and fixed and sequential controls, including a robust fixed design tuned with training scenarios. Novelty remains open. [Phase 0 review](PHASE0.md) · [Source review](SOURCE_REVIEW.md) · [Bibliography](literature.csv)

## What to review

1. Check that the per-material limits and the 315 K discrepancy are represented faithfully.
2. Check source attribution, recorded checksums, and the reviewable tables and figures. The three input files can be checked with the commands in the [repository README](../README.md). [Data provenance](../data/SOURCE.md)
3. Confirm the initial Phase 2 scope below. The roadmap has separate milestones for forward-model verification, identifiability, and classical sparse inversion. [Roadmap](ROADMAP.md)

## Proposed next step after approval

Verify the Phase 2 forward model on synthetic cases with known parameters. Test the Debye, Cole–Cole and Havriliak–Negami limits, frequency and time units, the positive loss convention, and peak locations for in-band, edge-of-band, and off-band cases. Keep the Phase 1 reports as reference evidence for the later identifiability and sparse reconstruction comparisons.
