# Phase 3 preregistration

Frozen design dated December 8, 2026. Version 2026-12-08-v1. This document and its configuration specify the initial confirmatory design before any main outcomes are computed. Derivative unit checks and Phase 2.1 measurement diagnostics preceded this design. [Configuration](../configs/phase3.json) · [Phase 2.1 corrections](PHASE2_1_CORRECTIONS.md)

## Questions and hypotheses

Primary question: when can the dipolar peak time be recovered under finite band, sparse sampling and imperfect observations? The target is log₁₀(τpeak/s). Other active parameters are nuisance quantities. Secondary questions concern local information loss after nuisance adjustment, empirical coverage of a nominal profile set, and selective error under mismatch.

- H1: well-bracketed interior peaks have lower log-time error than edge and outside peaks.
- H2: a broader band alone does not guarantee better recovery at fixed sample count. Fixed linear spacing, off-band placement, broad shapes or a conductive background can reduce useful peak information.
- H3: low spectral error and locally sharp profiles can coexist with large peak-time bias under forward-model discrepancy.
- H4: a predeclared profile/absolute-fit rejection rule trades coverage of cases for lower error among accepted predictions. Check its false-confidence rate rather than inferring reliability from width.

## Primary experiment

Use four independently scrambled Sobol blocks with seeds 260208–260211 and 256 synthetic systems per block. Each design dimension selects frequency band (2–6 decades), sample budget (5/13/34/49/101), spacing (log, linear or sorted log jitter with fixed endpoints), model family, noise scale, noise mode and peak placement. The geometric center is 10²·⁵ Hz. Below and above placements sample departures of 0.2–1.2 decades. Boundary cases coincide with the band edge. Near-edge placements occupy 0.03–0.20 and 0.80–0.97 of the log interval. Interior placement spans 0.20–0.80. Vary nuisance parameters with separate Sobol coordinates as specified in the registry. Debye, Cole–Cole, Cole–Davidson, HN and HN+DC form distinct known-model controls.

The Gaussian modes are independent, reference-relative, frequency-heteroscedastic, AR(1) at 0.60 and 0.85, and cross-component correlated. A realization has fixed covariance conditional on the grid and the specified noise arm. The AR model uses sample order, and parameters are held fixed while fitting. One realization per primary system, RNG seed derived from its block and row number. The nominal noise magnitudes are 0.0005, 0.002 and 0.008 absolute permittivity in the loss channel before mode-dependent scaling. The primary fit uses the true model family and supplied covariance. It is a controlled verification of recoverability under stated assumptions.

Use two deterministic multistart seeds per fit based on the observed maximum and band center. Bounds, scaling and penalty-free least squares are identical across the stated diagnostic tasks. Use scaled, whitened Jacobian spectra and nuisance projection at known parameters for local analysis. Compare unweighted real-only, loss-only and combined observations. In every sixteenth row per block, profile log peak time over a fixed offset grid and both bounds with multistart nuisance reoptimization. The resulting 64 profiles are a preselected diagnostic subcohort. Coverage and selective metrics report this denominator separately. Treat a χ²₁ difference of 3.841459 as a nominal reference threshold. Compare with empirical coverage for correctly specified models. Open or coarse profiles, constraints and model discrepancy limit confidence statements.

## Paired ablations and experimental check

Use 32 Sobol systems from seed 9607 in a separate HN family, each with two common-random-number realizations per comparison. Compare matched HN, Debye and Cole–Cole fit to HN, a conducting HN fit with and without conductivity, a second weak dipolar process with α/β different from the main response, fixed-frequency steps, a smooth bias, an isolated outlier, a missing band, incorrect iid covariance on correlated data, and a noiseless verification. Secondary process strength is 25% of the primary and its peak is 1.4 decades higher. Its comparison estimates the dominant generating component's time. Instrument steps are up to 0.004 in loss. The four observation contributions are saved separately. Keep related arms and repeated draws together by system ID. Select four paired systems in advance for profiles under every arm, first realization only. This checks failure mechanisms without claiming precise arm-specific coverage.

In PPC 319 K and 324 K, compare HN and HN+DC across historical, suspect-bin exclusion, conservative cutoff, full and full-bin-excluded windows. Use nominal absolute scale 0.003 for descriptive profile costs, with wider peak bounds as a sensitivity case. Profile strength and α/β as secondary examples. Include 315, 330 and 334 K as stress cases. Use a fixed common held-out subset from the conservative grid for 5- and 13-frequency PPC fits. Preserve the full temperature series as one group. Published times are comparators. Zenodo is represented by Phase 2.1 discrepancy and repeat diagnostics.

## Decisions and statistics

A recovery success has |log₁₀ τestimate−log₁₀ τtrue| ≤0.10. Count optimization failures in the denominator as unsuccessful. Summarize median signed error, median and 90th-percentile absolute error, spectral RMSE and failure rates. Report 80% recovery as an engineering candidate gate, without treating it as a scientific standard. Show variability across the independent Sobol blocks for primary maps and descriptive paired bootstrap intervals resampling systems for ablations. Small cells stay marked as exploratory.

For profiled cases a closed, single-component width ≤0.10 decades and adequate absolute residual fit is labeled identifiable under the stated design. A closed width of 0.10–0.30 with adequate fit is weak. An open, disconnected, failed or wider profile, or a fit with χ² upper-tail p <0.01 under the working covariance, abstains. In mismatched cases that p-value is a diagnostic score. Report rejection, conditional error among accepted fits, nominal-set truth inclusion, and false confidence (accepted but target error >0.10). Compare widths and cost shapes under widening bounds. Edge max alone is recorded as a warning and cannot be a hard rejection rule because conductivity can dominate it.

## Sampling and computational budget

Before the main study compare scrambled Sobol, Latin hypercube and Monte Carlo lower-dimensional coverage at 64/128/256/512/1024 points using fixed seeds and discrepancy. Run a separate 16-system pilot with seed 1729, record timing and fit failures, and retain it separately. Total planned primary systems 1,024, with paired controls organized into 32 independent systems and up to two draws per arm. This project uses CPU and existing pinned numerical libraries. No assumption of 1,000 cases per crossed category. Freeze and retain this protocol before confirmation. Document any deviations separately with dates and reasons.
