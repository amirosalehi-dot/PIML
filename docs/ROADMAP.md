# Research roadmap • phases 0–11
The primary project is physics-informed machine learning for inverse reconstruction and optimal experimental design in dielectric spectroscopy. The secondary polymer project is documented independently. Start with 0 and 1. The existing simulation jumps ahead to test feasibility. It does not complete phases 2–4.

|Phase|Question and work|Deliverable and decision|
|---|---|---|
|0 Literature|Which methods already solve this? Review dispersion fitting, identifiability, inverse ML and adaptive measurement design.|Expand literature.csv with verified methods, datasets and strongest comparator. Establish a gap or narrow the question.|
|1 Data|Can the public spectra resolve relaxation? Check protocol, frequency windows, repeats and noise.|Per-material decision table with plots and exclusions. Follow PLAN.md.|
|2 Forward physics|Implement Debye, then broaden to Cole–Cole and Havriliak–Negami only when needed.|Test limiting cases, sign, units, peak locations and grid mismatch. Generate labeled synthetic cases.|
|3 Identifiability|Which parameters can be distinguished? Inspect Jacobian singular values, sensitivity and profile costs across bandwidths.|Map recoverable regimes. Drop poorly supported parameters or switch to reconstruction.|
|4 Classical inversion|Compare interpolation, constant response, constrained multistart fitting and regularization.|Frozen benchmark with shared test grid, seeds, budgets and failure rates.|
|5 Learned inverse|Can a small model recover parameters from sparse triplets?|Compare a supervised network to phase 4 on unseen cases with equal information and budget.|
|6 Physics-informed learning|Does a forward consistency term improve recovery?|Ablate loss terms and test under mismatched physics. Report negative outcomes.|
|7 Measurement selection|Which next frequency adds useful information?|Random, linear, log-spaced and adaptive designs at fixed total budgets. Count pilot samples.|
|8 Uncertainty|Do reported intervals cover truth?|Calibration, interval widths, parameter bias and failure rates by noise and bandwidth.|
|9 Public measurements|Do simulated benefits transfer?|Hold out groups and frequencies. Report repeat variability and residuals without assuming true parameters.|
|10 Imaging transfer|Does the approach extend to a two-dimensional inverse problem?|Simulate blurred line pairs, unknown width and contrast, focus selection at fixed photon budget. Validate on public images only if a suitable source exists.|
|11 Communication|Can another researcher reproduce and challenge it?|Pinned environment, data hashes, split manifests, figures, limitations, repo and manuscript draft. Assess novelty before publication.|

## Planning assumption
An earlier 8–12 week full-time prototype estimate was tentative. Weeks 1–2 cover prior work, audit and physics. Weeks 3–4 cover identifiability and baseline comparisons. Weeks 5–6 cover learned estimators and ablations. Weeks 7–8 cover adaptive design and uncertainty. Weeks 9–12 cover public validation and reporting. Imaging may require a separate cycle. Evidence governs progress.

## Why this project
The applicant has an MASc in chemical engineering, experience with conductive polymer composites, rheo-dielectric measurements, DOE, sensor readout and Python. No private thesis measurements are authorized. The target ARCNL project involves ASML, CWI and University of Amsterdam AI4Science. See https://www.arcnl.nl/jobs/1333971/ for context, not an assertion of an open vacancy. Map noise to measurement uncertainty, unknown structure to unknown parameters, measurement settings to selected frequencies and reconstruction to inverse fitting. One-dimensional spectra do not demonstrate image reconstruction or industrial chip performance. The optional imaging stage addresses part of this gap. No institutional affiliation is implied.
