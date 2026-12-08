# Research decision log

| Date | Decision | Evidence and alternative |
|---|---|---|
| December 8, 2026 | Extend the existing Phase 2 commit on a separate branch. | Both remote tips matched reviewed commits. Keep original source inputs, historical figures and 16 fixtures. |
| December 8, 2026 | Use the Keysight specification as a scale comparison and keep Zenodo for stress/reconstruction. | Typical probe accuracy and low loss constrain material inference. Reject treating it as Gaussian noise or assigning shared features to verified hardware artifacts. |
| December 8, 2026 | Keep PPC raw bins and compare transparent sensitivity masks. | Common jumps reproduce. The case-specific range state is missing and dropping three bins leaves the full-sweep shift. |
| December 8, 2026 | Preserve published 315 K time as a discrepant comparator. | Two figure CSVs agree on the published number. Leave-one-temperature trends favor a higher peak frequency. A transcription hypothesis remains unverified. |
| December 8, 2026 | Use log dipolar peak time and whiten observations with explicit covariance. | Peak time has a common definition across HN limits. Log coordinates improve traceability, and whitened SVD avoids a fragile Fisher inverse. Widths alone cannot exclude misspecification. |
| December 8, 2026 | Use a budgeted scrambled Sobol study followed by paired controls. | Lower space-filling discrepancy and a bounded pilot runtime favor this over a large crossed factorial. Case groups preserve paired draws and noise/model controls. |
| December 8, 2026 | Record the preregistered coarse profiles and refine crossings in a supplementary study. | Refinement changes inclusion materially. Retain thresholds and conclusions as protocol-conditioned; avoid tuning a decision threshold on the same confirmation cases. |
| December 8, 2026 | Treat Phase 4 as conditional on review and a new benchmark freeze. | Controlled error is high in some regimes and sometimes slips past uncertainty gates. The benchmark must separate known parameter truth, prediction, and selective risk. |

[Protocol history](PHASE3_PROTOCOL_NOTES.md) · [Correction decisions](PHASE2_1_CORRECTIONS.md) · [Phase 4 readiness](PHASE4_READINESS.md)
