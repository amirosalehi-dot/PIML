# Protocol record and supplementary analyses

- December 8, 2026, commit `3d9f579` froze the preregistration and configuration before the separate 16-system pilot. Preregistration SHA-256 `0039181070d5fb648fde3df856ce46e5138f4597640c1be226bcd92cd1fde84c`; configuration SHA-256 `7c32ac1b90efac55c43cd669e929d927f8df04b642bc5a2deb5763e7d24a5f30`. Two pilot systems had neither start converge. The study retained the optimizer and protocol to measure that failure rate. Final confirmatory records were generated from the frozen version.
- December 8, 2026, after confirmation. The nominal profile sets had lower inclusion than the theoretical reference. A supplementary analysis refines existing profile crossings by bisection with full nuisance reoptimization. The original profiles and original evaluation remain the formal result. Also added one six-parameter illustrative profile series, paired noise covariance perturbations at fixed shape, and a width threshold sensitivity table. These are exploratory and do not select a new threshold on the confirmatory data.
- The fixed-frequency step arm lies outside half the tested ablation grids. Report sensitivity both over all systems and among the step-exposed subset. The number of crossing bins is design-dependent.

[Preregistration](PHASE3_PREREGISTRATION.md) · [Controls implementation](../phase3_controls.py)

- The 319 K conservative-window preregistered profiles hit the iteration limit at a far-tail target. A supplementary retry raises the limit only for those recorded failed ordinates to 1,200 function evaluations. The primary profile rows and solver logs are preserved alongside the retry.
