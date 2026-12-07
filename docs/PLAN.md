# Research protocol and acceptance criteria

## Milestone 1 — Can the instrument resolve a relaxation?
Read the acquisition notes. Record which samples are genuine replicates, which are different locations and which are references. Compare .s1p and .prn provenance before counting observations. Inspect frequency spacing, flagged values, negative loss, calibration drift and the large gap after the first point. Do not interpolate over missing bands without a sensitivity analysis. Compare repeated curves at matched frequencies and show ranges when repeat counts are small.

Use the convention ε* = ε′ − i ε″. Debye response is ε∞ + Δε/(1 + i 2π f τ), with f in Hz and τ in seconds. A resolved peak at 1/(2π τ) should have observable flanks. Fit a constant baseline and a constrained Debye model. Report residuals separately for real and loss components. Vary initialization and bounds. Profile log10 τ while refitting the other parameters. A flat profile, a solution stuck to a bound or sensitivity to a single frequency makes the estimate suspect. Do not label a cost profile as a confidence interval without a justified noise model.

Deliver a table per polymer with trace IDs, valid frequency range, noise evidence, residual plots, sensitivity, decision and rationale. Choose parameter estimation, spectrum reconstruction only, or insufficient data. Include negative results.

## Literature work
Search for dielectric parameter identifiability, optimal sampling of dielectric relaxation, inverse spectroscopy and physics-informed reconstruction. Record the DOI, assumptions, validation data, strongest baseline and limitation in docs/literature.csv. Verify each source before citation. A literature gap remains unconfirmed.

## Milestones 2 onward
Follow README.md. Freeze grouped splits and a shared independent evaluation grid before comparisons. Initial algorithm comparison uses paired 5, 13 and 49 point budgets. Estimate reconstruction error separately from parameter recovery. Test a misspecified forward model. Build ML only after establishing baseline failure modes. Document the outcome even if a conventional fit wins. Transfer to simulated imaging only after completing the spectroscopy benchmark.
