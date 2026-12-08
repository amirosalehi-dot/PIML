# Phase 2.1 corrections

December 8, 2026. Origin's Phase 1 and Phase 2 tips were the reviewed commits `8c58be7` and `6026842`. The baseline passed all 19 original tests and original entry points in a clean copy. One full review package was supplied (SHA-256 `66f252afe1b2a3386ea14c69358f6c4a13270c37bb1b44d9cd5bb6fbbaaff4d3`). The pasted brief summarizes a second review. Its complete report was unavailable. These are independent checks against the public archives and code, with historical branches and results retained.

| Audit finding | Disposition and reason |
|---|---|
| Zenodo loss is instrument-limited | Reproduced first positions and all 27 named polymer scans across 22 unique exports. The manufacturer's stated typical accuracy is comparable to median loss. Adopt narrower dataset role. |
| Shared Zenodo features prove probe artifacts | Cause remains unresolved. Chemistry, measurement order and contact were confounded. |
| PPC has common discontinuities | Reproduced first differences, centered second differences and local regression residuals. Adopt explicit masks and influence analysis. |
| PPC features prove instrument range switching | Range changes are a candidate mechanism. No acquisition log or range-setting trace for these spectra was released. |
| 315 K publication time may be one decade off | The published value and its inconsistency with the other temperatures are verified. A transcription error remains a hypothesis. |
| Fit residual correlations quantify instrument noise | Structured residuals include model inadequacy and measurement effects. Use AR(1) and step sizes as synthetic stresses. |
| Conductivity was ambiguous in the case API | Fixed with explicit dipolar and total methods. The total method reads the case's stored conductivity. |
| Extreme values can produce silent NaN or infinite peaks | Rescale complex fractional powers and evaluate problematic peak factors in logs. Raise on unrepresentable requested outputs. |
| All relative permittivity below one is unphysical | Keep mathematical domain and synthetic material domain distinct. Zero offset is useful for isolating susceptibility. Synthetic material distributions use physically motivated positive offsets. |
| Narrow profile necessarily establishes a physical parameter | Use recovery and false-confidence audits under documented mismatch in Phase 3. |

[Instrument limitations and working classifications](EXPERIMENTAL_LIMITATIONS.md) · [Discontinuity audit](INSTRUMENT_ARTIFACT_ANALYSIS.md) · [315 K discrepancy](PPC_DISCREPANCY_ANALYSIS.md) · [Numerical domain](NUMERICAL_STABILITY.md)

The corrected core regenerated all three Phase 2 data CSVs and both prior experimental fit-summary CSVs byte-for-byte against the independently rerun baseline. Reproduce with `python -m unittest -v` and `python phase21.py` from the repository root. The script writes separate outputs under `results/phase21` and verifies existing source hashes via the original readers.
