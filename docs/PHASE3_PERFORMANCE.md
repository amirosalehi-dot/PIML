# Phase 3 computational performance

Measured on the task's CPU-only Linux x86-64 workspace, Python 3.12.14, NumPy 2.3.5 and SciPy 1.17.0, with one OpenBLAS thread per run. Peak RSS is process maximum resident memory. Runs shared the host, so times are indicative. The Apple Silicon M1 runtime remains unmeasured.

| Stage | Work performed | Elapsed | Peak RSS |
|---|---|---:|---:|
| Coverage study | 5 sizes × 3 designs × 4 seeds | 0.21 s | 110 MiB |
| Exploratory pilot | 16 systems, 16 profile points | 1.22 s | 109 MiB |
| Confirmatory | 1,024 cases, 1,020 profile points across four blocks | 104.5 s | 117 MiB |
| Paired ablations | 768 fits, 805 profile points | 71.9 s | 118 MiB |
| PPC diagnostics | 50 window fits, 8 held-out fits, plus profiles | 63.0 s | 107 MiB |

The bounded optimizer uses analytic derivatives and reuses the Cholesky factor on every evaluation for a case. SVD avoids directly inverting ill-conditioned Fisher matrices. Each confirmatory block is written separately. Peak-grid refinements and retries are supplementary and use the same lightweight routines.

The five-dimensional space-filling check at 1,024 points gave median centered discrepancy 2.41×10⁻⁵ for Sobol, 4.10×10⁻⁴ for Latin hypercube and 1.50×10⁻³ for Monte Carlo across four seeds. This checks geometric coverage and justifies scrambling in blocks of 256 under the compute budget. It does not show that every category's outcome rate has converged. When increasing precision, increase the power of two per scramble and the number of scrambles and first inspect paired cell-wise variability. [Sampling records](../results/phase3/coverage/sampling_coverage.csv) · [Main performance JSON](../results/phase3/confirmatory/performance.json) · [Ablation performance JSON](../results/phase3/ablation/performance.json) · [PPC performance JSON](../results/phase3/ppc/performance.json)
