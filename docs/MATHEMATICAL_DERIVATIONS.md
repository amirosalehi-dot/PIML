# Mathematical derivations

For Debye put x=ωτ. Then ε′=ε∞+Δε/(1+x²) and ε″=Δεx/(1+x²). The log-time derivatives of the dipolar terms are −2Δε x² ln(10)/(1+x²)² and Δε x(1−x²) ln(10)/(1+x²)². The real derivative is strongest near x=1, while the loss derivative crosses zero at the peak and has opposite signs on the two flanks. A loss measurement exactly at its peak is sensitive to strength despite its zero first derivative with respect to moving the peak.

For HN, define r=τpeak/τ, z=(iωτ)^α, h=log(1+z), q=z/(1+z), A=Δε exp(−βh). The complex observation is ε∞+A−iσ/(ωε0). With ℓ=log₁₀τpeak, τ=10^ℓ/r. Differentiate log z at fixed frequency:

```text
∂ℓ log z = α ln 10
∂α log z = log(iωτ) − α ∂α log r
∂β log z = −α ∂β log r
∂α log A = −β q ∂α log z
∂β log A = −h − β q ∂β log z
∂ℓ A = −β q α ln(10) A
```

Let c=πα/[2(1+β)], d=βc. With L=log sin(d)−log sin(c), log r=L/α. Then ∂α log r=(d cot d−c cot c−L)/α² and ∂β log r=c(cot d+cot c)/[α(1+β)]. The strength derivative in log coordinates is ln(10)A and the log conductivity derivative is ln(10) times the conductive term. Each column becomes [real, minus imaginary] before covariance operations.

At x≪1, Debye has ε′≈ε∞+Δε and ε″≈Δεωτ. The leading observations constrain the sum and product. At x≫1, ε″≈Δε/(ωτ), which similarly confounds strength with time. HN high-frequency response scales as (ωτ)^(-αβ), which couples α and β on a single tail. Its low-frequency departure scales as (ωτ)^α, which helps separate the two shape exponents.

Independent finite differences at step sizes 10⁻⁴, 10⁻⁵ and 10⁻⁶ check the analytic columns in each model. For positive loss, the minus-imaginary transform applies to both the response and each derivative. [Implementation](../identifiability.py) · [Tests](../test_identifiability.py)
