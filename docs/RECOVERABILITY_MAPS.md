# Recoverability maps

Each map cell is the empirical fraction with absolute log₁₀ peak-time error ≤0.10 decade among attempted synthetic systems. Denominators include failed optimizations. Colors and annotations are generated from row-level results. The Cartesian panels pool over the other Sobol design dimensions. Marginal rates can mix model families and do not isolate individual factor interactions.

| Panel | Population | Result |
|---|---|---|
| Bandwidth × noise | 1,024 synthetic systems, one realization each | At noise 0.0005 performance ranges from 92% at two decades to 75% at six. Greater nominal span at finite design budget spreads measurements over less informative regions. |
| Peak position × budget | Same 1,024 systems | Inside and near-edge strata are usually better than outside. Off-band curves remain difficult even at the highest budget. |
| α × β | HN and HN+DC only | The joint lower-shape cell recovers 37% (68 systems) versus 69% (134 systems) at higher values in both coordinates. |
| Conductivity × strength | HN+DC only | Strength dominates these descriptive bins. The high-conductivity marginal effect is not uniformly negative once the correct term is fitted. Omission has a much larger effect in the paired ablation. |

[Figure](../results/phase3/summary/recoverability_maps.png) · [Cell denominators, rates, block spread and errors](../results/phase3/summary/recoverability_map_cells.csv)

Additional paired diagnostics compare mismatch against matched fits on 32 systems and two common-noise draws. They show which ablation shifts inferred time and the shape of the spectral-error distribution. In the 64 paired covariance controls with fixed grid, median target standard-deviation lower bounds relative to iid were 1.31 (unequal iid), 1.56 (AR 0.60), 1.35 (AR 0.85), and 1.81 (cross-component mode). AR 0.85 ratios spanned 0.75–2.04, showing that correlation relative to a fixed marginal-noise reference can help the contrast directions as well as harm them. [Matched differences and bootstrap](../results/phase3/summary/ablation_paired.csv) · [Covariance and PPC stability figure](../results/phase3/summary/covariance_and_window.png)
