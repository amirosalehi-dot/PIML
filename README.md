# PIML | Dielectric spectroscopy inverse problems

Can a measurement policy choose fewer frequencies while preserving the ability to reconstruct the unmeasured complex spectrum and estimate a relaxation time when the data support it?

**Phase 3 is ready for review.** Start with the [identifiability results](docs/PHASE3_RESULTS.md), [Phase 2.1 correction log](docs/PHASE2_1_CORRECTIONS.md), and [Phase 4 readiness recommendation](docs/PHASE4_READINESS.md). Earlier [Phase 1 measurements](docs/PHASE1.md) and [Phase 2 verification fixtures](docs/PHASE2.md) are preserved.

## Start with the findings

Read the [Phase 1 closeout](docs/PHASE1.md) for the decisions, evidence, limitations, and review checklist.

- **Zenodo polymers.** PE, PP, PMMA, and TPE support exploratory in-band reconstruction. The single-Debye fits put loss peaks near 4 GHz, below the observed maxima at about 5.75–7.18 GHz, and miss the high-frequency recovery in real permittivity. [Detailed audit](results/feasibility.md) · [Spectra](results/phase1/spectra.png) · [Residuals](results/phase1/residuals.png) · [Profile costs](results/phase1/profiles.png)
- **Dryad bulk PPC.** The 319 K and 324 K traces are the first candidates for 5- and 13-frequency held-out reconstruction. Each has measured samples on both sides of its loss maximum and a joint HN fit that describes both components in the diagnostic window. The published relaxation times are model-derived comparators. [Detailed audit](results/ppc/report.md) · [Spectrum overlays](results/ppc/spectra.png) · [Fit results](results/ppc/fits.csv)
- **Synthetic feasibility check.** The seed-42 Debye experiment reproduced 150 fits across 50 cases and three budgets. Its median absolute log-time errors were 0.00939, 0.00455, and 0.00253 decades at 5, 13, and 49 frequencies. This exercise used in-band peaks, the generating model for fitting, and budget-dependent evaluation grids. [Synthetic output](results/synthetic.csv) · [Methods](docs/METHODS.md)

The [roadmap](docs/ROADMAP.md) and [research protocol](docs/PLAN.md) describe the planned sequence. The [Phase 0 review](docs/PHASE0.md), [full-text source review](docs/SOURCE_REVIEW.md), [evidence ledger](docs/EVIDENCE.md), and [bibliography](docs/literature.csv) record the source checks and distinguish screened abstracts from inspected methods. The [handoff](HANDOFF.md) records the current checkpoint and research history. The [OpenPoly audit](related/openpoly/README.md) is a separate research direction.

## Reproduce Phase 1

Use Python 3.12 and the pinned dependencies. Reviewed with Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, and Matplotlib 3.10.8. The three immutable research inputs and their checksums are documented in [data provenance](data/SOURCE.md). After installing the Python packages, the commands below use the included data offline.

```sh
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python run.py
python phase1.py
python phase1_fit.py
python ppc_audit.py data/dryad_ppc.zip
```

`run.py` runs the unit tests, checks the original reference outputs, and regenerates the synthetic sanity check, Zenodo inventory, and overview. The remaining commands regenerate the figures and machine-readable audit tables. The checked-in reports document the analysis settings, candidate regimes, and open provenance questions.

## Reproduce Phase 2

```sh
python -m unittest -v
python phase2_forward.py
```

The generator writes the [case manifest](results/phase2/cases.csv), [noiseless spectra](results/phase2/spectra.csv), [peak checks](results/phase2/peak_checks.csv), and [coverage figure](results/phase2/peak_coverage.png).

## Reproduce Phases 2.1 and 3

See the [Phase 3 reproduction commands](docs/PHASE3_RESULTS.md#reproduce-and-inspect-the-deliverables) for the instrument audit, preregistered runs, supplementary diagnostic controls and figures.
