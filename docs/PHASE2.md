# Phase 2 | Forward-model verification

The shared evaluator reproduces the analytic dipolar peaks across 16 deterministic synthetic cases. The largest relative difference from direct numerical maximization was about 3.32 × 10⁻⁸, below the acceptance tolerance of 10⁻⁵. [Research issue](https://github.com/amirosalehi-dot/PIML/issues/2) · [Peak checks](../results/phase2/peak_checks.csv)

## Model and conventions

The evaluator uses frequency f in Hz, angular frequency ω = 2πf, relaxation scale τ in seconds, and ε* = ε′ − iε″. For positive frequencies,

```text
ε*(ω) = ε∞ + Δε / [1 + (iωτ)^α]^β + σdc/(iωε0).
```

With α = β = 1 this is Debye. With β = 1 and 0 < α < 1 it is Cole–Cole. With 0 < β < 1 it gives the asymmetric Havriliak–Negami (HN) cases used here. The dipolar term tends to ε∞ + Δε at zero frequency and ε∞ at large frequency. A positive DC conductivity term, in S/m, contributes positive loss σdc/(ωε0). Its zero-frequency singularity is outside the evaluator's domain when conductivity is nonzero. The evaluator fixes ε0 at 8.8541878128 × 10⁻¹² F/m. [Evaluator](../forward_models.py) · [Unit tests](../test_forward_models.py)

For a positive-strength dipolar relaxation, τpeak = 1/(2πfpeak). The scale τ in the model and τpeak have the ratio

```text
τpeak / τ = [sin(παβ/(2 + 2β)) / sin(πα/(2 + 2β))]^(1/α).
```

For the HN shape used here, α = 0.68 and β = 0.47, this ratio is about 0.3652. The 333 Hz HN case therefore has a model scale of about 1.309 ms and a dipolar peak time of about 0.478 ms. Keeping both quantities in the case manifest avoids comparing unlike time parameters later. [Published peak conversion and source review](SOURCE_REVIEW.md) · [Case manifest](../results/phase2/cases.csv)

## Cases and checks

The synthetic band is a nominal 1 Hz–100 kHz, chosen to match the diagnostic limits used for PPC in Phase 1. The observation grid is 101 logarithmically spaced synthetic frequencies including both endpoints. Every case has ε∞ = 2.4 and Δε = 0.35. Debye uses (α, β) = (1, 1), Cole–Cole uses (0.7, 1), and HN uses (0.68, 0.47). Each of the three shapes is evaluated at five known peak locations. A sixteenth case repeats the 333 Hz HN dipolar response and adds σdc = 8 × 10⁻¹⁰ S/m. [Generator](../phase2_forward.py) · [Synthetic spectra](../results/phase2/spectra.csv)

| Synthetic placement | True dipolar peak | Sampled dipolar maximum | Samples below / above true peak |
|---|---:|---:|---:|
| Below band | 0.1 Hz | 1 Hz | 0 / 101 |
| Lower edge | 1 Hz | 1 Hz | 0 / 100 |
| Interior between samples | 333 Hz | 316.23 Hz | 51 / 50 |
| Upper edge | 100 kHz | 100 kHz | 100 / 0 |
| Above band | 1 MHz | 100 kHz | 101 / 0 |

All three shapes give the same sampled maximum locations in the table. The broadening changes the peak shape and height. The edge and outside cases both produce a maximum at the endpoint of the sampled frequency grid, so that endpoint alone cannot distinguish an edge peak from a peak outside the band. The 333 Hz case illustrates finite grid resolution even with noiseless spectra and both flanks. [Peak checks](../results/phase2/peak_checks.csv)

The analytic relation sets the model scale for each target. With that scale held fixed, SciPy independently searches the forward evaluator for the maximum dipolar loss over a fixed extended log-frequency interval of 0.01 Hz–10 MHz. The objective evaluates the complex prediction directly. The conductive HN case keeps its 333 Hz dipolar peak, while its sampled total-loss maximum is at 1 Hz. The plot uses gray shading for the synthetic observation band and dots for true dipolar maxima. [Peak coverage figure](../results/phase2/peak_coverage.png)

These are noiseless forward-verification fixtures with deterministic parameters, so they use no random seed. The CSVs contain 16 case IDs and 1,616 spectral samples. No split is assigned at this milestone. Keep samples from the same case together in later splits, and keep the matched conductive and nonconductive HN controls in the same group. Each model family here uses one shape setting. Identifiability under broader shapes, bandwidths, and noise belongs to Phase 3.

## Reproduction and review

From the repository root with the pinned requirements installed:

```sh
python -m unittest -v
python phase2_forward.py
```

All 19 unit tests passed. The original synthetic reference checks and both Phase 1 audits reproduced after the forward evaluator was shared. The regenerated Zenodo and PPC fitted peak locations matched the published Phase 1 tables numerically. The Phase 2 CSVs reproduced exactly on the pinned environment across repeated runs. The existing `run.py`, `phase1.py`, `phase1_fit.py`, and `ppc_audit.py data/dryad_ppc.zip` entry points remain the Phase 1 reproduction commands. The reviewed raw files, reports, and outputs are preserved. [Phase 1 closeout](PHASE1.md)

## Proposed next step after review

In Phase 3, freeze a broader synthetic design and evaluate sensitivity singular values and profile widths as functions of bandwidth, noise, and peak position. Start with log peak time and dielectric strength. Use the phase-2 edge and conductivity cases as controls, and define an explicit evidence threshold before comparing inversion algorithms. [Roadmap](ROADMAP.md)
