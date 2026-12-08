# PPC 315 K published-time discrepancy

Figure S3c and Figure S4 contain the same bulk time values, including 0.0665 s at 315.15 K. The data frequency header is Hz, while the HN model uses ω = 2πf. Its dipolar peak time is τpeak = 1/(2π fpeak). The formula for HN scale-to-peak conversion is in article Eq. 3 and depends on the fitted shapes. The published label is already a peak time. Multiplying or dividing by 2π would not be supported by the labels, and the other temperatures do not show the same factor error. [Article](https://doi.org/10.1021/acs.macromol.5c01457) · [Supporting Information](https://doi.org/10.1021/acs.macromol.5c01457.s001)

| Method | Peak time | Equivalent frequency |
|---|---:|---:|
| Published value preserved | 66.50 ms | 2.393 Hz |
| Exported loss maximum | 6.905 ms | 23.048 Hz |
| Joint HN, historical window | 8.992 ms | 17.700 Hz |
| VFT, 319–334 K only | 7.237 ms | 21.991 Hz |
| Arrhenius, 319–334 K only | 5.732 ms | 27.768 Hz |
| Published bulk VFT equation at 315.15 K | 24.065 ms | 6.613 Hz |

The independent Arrhenius and VFT regressions fit log₁₀τ against 1/T and A+B/(T−T₀), respectively, withholding 315 K. Their sample is four published model estimates. VFT has three parameters and only one residual degree of freedom. Fig. S4 prints a bulk natural-log equation with A=−19.9, B=233.7 K and T₀=300.7 K; its comparison is separate from the refit. [Computed comparisons](../results/phase21/ppc_315k_time_comparison.csv) · [Trends](../results/phase21/ppc_temperature_trend.csv)

The released MATLAB routine and paper fit loss with potential low-frequency background and selective preprocessing. The joint fit uses both components and the stated masks. Neither the original fit inputs nor its per-case selection record are in the archive. The 315 K joint fit stays around 15.8–19.6 Hz across tested windows; the published peak remains lower by roughly one decade relative to the sampled maximum. A hypothetical time of 6.65 ms gives 23.9 Hz, so a transcription explanation is plausible. Preserve the 66.5 ms value and its status as an unexplained published comparator. An author clarification or original raw fit record would distinguish transcription, objective and preprocessing effects. [Source code review](SOURCE_REVIEW.md) · [Window sensitivity](../results/phase21/ppc_window_fits.csv)
