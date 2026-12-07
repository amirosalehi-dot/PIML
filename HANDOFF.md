# Handoff

## Current checkpoint

The project owner approved Phase 1 and authorized a draft Phase 2 PR. See the [Phase 2 report](docs/PHASE2.md) and [Phase 1 closeout](docs/PHASE1.md). The shared evaluator covers Debye, Cole–Cole and HN, with an optional DC conductivity term. The deterministic study produced 16 cases and verified all analytic peak frequencies against direct numerical maximization. Review the held-band edge and conductivity diagnostics before designing the Phase 3 identifiability study. Wait for explicit approval before starting Phase 3.

## Original starting prompt

Read README.md, AGENTS.md and the Python files. I am a chemical engineering MASc graduate preparing for physics-informed ML and inverse problems in semiconductor metrology. Teach me the math as we work. Only public experimental data and clearly labeled simulations are allowed.

The Zenodo inventory, synthetic Debye check and three unit tests are complete. Start with milestone 1 only. Reproduce the outputs, check the measurement protocol and classify the scans. Plot real permittivity and positive-convention loss against frequency, preserving negative observations for inspection. Quantify repeatability and determine if any relaxation time can be identified using profile fits, multi-start optimization and sensitivity to parameter bounds. Check units and sign with tests. Do not assume a Debye peak is present. Produce an evidence-based go/no-go report per material, reproducible code and figures. If parameters are unsupported, recommend reconstruction or another public dataset. No neural network yet. Update this file with results and open decisions.

## December 7, 2026 checkpoint

The original tests, 31-PRN inventory and 150 synthetic fits reproduced in a separate copy. The original archive, reference files and OpenPoly materials were preserved. The Phase 0 targeted review added verified metadata and inspection status to `docs/literature.csv`. Read `docs/PHASE0.md` for the nearest classical, learned and design comparators and the narrowed fixed-budget question. Further full-text comparison is open. At that checkpoint, the primary outstanding sources were the Zenodo acquisition PDF, Sanchez and Rojas's robust design paper, and the Venkatesh et al. paper and supporting information. Dryad v440260 metadata and manifest were available. Its dataset archive API and file download returned 401 and 403 respectively.

Phase 1 has a provisional reconstruction-only decision for PE, PP, PMMA and TPE in the 1.0001–20 GHz protocol band. Five alias pairs were identified in both PRN and S11. At the position and repeat level, the largest differences depend on the material and labels. Debye lowers in-band descriptive residuals but its loss maxima are offset from measured maxima and it cannot reproduce the shared real-component rebound. No fitted time is interpreted as intrinsic. See `results/feasibility.md`, and regenerate audit and fit outputs with `python phase1.py` and `python phase1_fit.py`. Run `python -m unittest -v`.

Before testing adaptive selection, freeze the independent reconstruction grid and grouped splits as specified in the existing plan, count all sampled frequencies and compare identical data budgets. Improve the experimental provenance or qualify alternate public spectra before making any claim of measured relaxation recovery. The current work stops at the Phase 0 and Phase 1 boundary.

## Uploaded-source review

Reviewed the supplied Sanchez and Rojas paper, Venkatesh et al. paper, and Supporting Information. Updated the evidence levels in `docs/literature.csv` and recorded the methods, limitations and input hashes in `docs/SOURCE_REVIEW.md`. The 2014 paper motivates a fixed robust design comparator based on training scenarios. It does not test a fixed-count sequential VNA design. In PPC, prioritize the Fig. S3a bulk complex data once available. Resolve the 315 K label and the number-average versus weight-average molar-mass discrepancy before labeling records. Evaluate published HN peak times as model-derived comparators. Numerical checks on synthetic HN curves verified the distinction between the fitted time scale and the dipolar peak time.

All four FTPO uploads match the previously audited files. The separate acquisition PDF remains outstanding. Dryad's file endpoint still returns HTTP 403 and the direct file API returns 401. The remaining data request is the archive `DryadUpload_ACSMacromolecules_ma-2025-01457b.zip` or at least `Figure S3a.csv` with `Codes/BDS_analysis.m`. The review did not change the Zenodo material decisions. No model implementation or experimental data processing was added in this follow-up.

## Dryad archive follow-up

The user supplied `DryadUpload_ACSMacromolecules_ma-2025-01457b.zip` and it matched the Dryad v440260 SHA-256. The original bytes are in `data/dryad_ppc.zip`. The Figure S3a headers confirm 315, 319, 324, 330 and 334 K. Read `results/ppc/report.md` for the observed peaks, joint component fits, and source code differences. For a later retrospective PPC benchmark start with 319 and 324 K at budgets 5 and 13 using a frozen held-out grid. The primary window contains only 34 frequencies. One exported trace per temperature and model-derived published peak times limit validation. Preserve the large 315 K published-time discrepancy and the weak 330 and 334 K high-frequency flanks as sensitivity cases. Run `python ppc_audit.py data/dryad_ppc.zip` to regenerate tables and figure. No benchmark or Phase 2 implementation was undertaken in this upload follow-up.
