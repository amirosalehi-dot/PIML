# Model and validation notes
Forward measurement y = F(p, s) + noise. Here p describes material response and s selects a frequency or configuration. Reconstruction estimates p from observed y. Design chooses the next s using only available measurements.

Use f in Hz, ω = 2πf, τ in seconds, and ε* = ε′ − iε″ with positive loss. For ω > 0,
ε*(ω) = ε∞ + Δε / [1 + (iωτ)^α]^β + σdc/(iωε0).
ε∞ is the high-frequency limit, Δε the relaxation strength, α and β control broadening and asymmetry, σdc is DC conductivity in S/m, ε0 is vacuum permittivity. Use 0 < α,β ≤ 1 under this convention. With zero conduction, α=β=1 gives Debye and β=1 gives Cole–Cole. The synthetic sanity check implements Debye without conductivity. The PPC audit also evaluates conductivity-free Cole–Cole and Havriliak–Negami spectra. For asymmetric broadening, the fitted HN scale differs from the time associated with the dipolar loss maximum. The shared Phase 2 evaluator implements the three dipolar limits and optional DC conduction. See the [peak conversion, numerical verification and synthetic case design](PHASE2.md).

Classical inverse objective: minimize the squared norm of W(F(p,s)−y) plus λR(p). Stack real and loss residuals with consistent sign. Use noise-informed W when supported. Justify any Tikhonov penalty R and tune λ on validation cases only. Optimize log10 τ for scale. Correlated parameters can have nearly identical spectra. Inspect profiles rather than relying on optimizer convergence.

Planned learned loss: weighted sum of parameter error on labeled simulations, spectral misfit through the differentiable forward model at observed points and physical constraint penalties. No hidden labels from experimental scans. A model trained to reproduce its generating equation needs tests under alternate physics, off-band peaks and heteroscedastic noise.

Planned adaptive policy: form the weighted sensitivity matrix J at the current estimate. Compare candidate improvements to log determinant of JᵀJ with a declared regularizer. Include a target-specific variance criterion for log τ, plus random and fixed-grid controls. Bayesian information gain and active learning are extensions. Never use generating truth to pick experimental frequencies. Match time or sample budgets. The earlier 800-to-20 illustration was a hypothesis only.

Freeze group splits before fitting. Keep all observations from a simulated case or material group together. Report per-component held-out RMSE, absolute log10 τ error in decades where truth is known, coverage, bias, interval width and failed-fit fraction. Resample independent cases. Four material groups cannot establish broad generalization. Use identical evaluation frequencies across methods. The current smoke test has different withheld grids and uses the same model for generation and inversion.

Core stack: Python, NumPy, SciPy, Matplotlib. Optional later tools: PyTorch, PyMC, BoTorch, scikit-rf, scikit-image. Use CPU on an M1 Mac first. Add libraries only for an identified experiment.
