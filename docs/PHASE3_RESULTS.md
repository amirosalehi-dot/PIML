# Phase 3 | When can dielectric peak time be recovered?

## Executive research summary

Across 1,024 confirmatory synthetic systems, 715 (69.8%) recovered their known dipolar peak time to within 0.10 decade. Recovery reached 120/145 (82.8%) for interior peaks and fell to 56/145 (38.6%) below and 54/146 (37.0%) above the measured band. All 37 systems with no successful start count as unsuccessful. The four independently scrambled blocks ranged from 66.8% to 73.4% overall. These are results for the declared design mix and known forward families. [Primary summary](../results/phase3/summary/primary_summary.csv) · [Preregistration](PHASE3_PREREGISTRATION.md)

**Most important finding.** Measurement count alone cannot rescue peak time when the response is near a single asymptotic tail or when nuisance effects explain the same changes. Combining real and loss components helps, but the median HN+DC target-information fraction after nuisance projection is only 0.28% of the conditional value in this design. Off-band recovery remains poor even in the higher sample-count cells. [Numerical maps](RECOVERABILITY_MAPS.md) · [Local sensitivity](SENSITIVITY_ANALYSIS.md)

**Strongest evidence against a single-process inference assumption.** On 32 paired systems with two draws each, recovery was 60/64 with the correct single HN model, 24/64 with an unmodeled second relaxation, and 35/64 when the correct conductivity term was omitted (versus 60/64 fitted with it). One second-relaxation case passed the abstention checks with 0.215-decade target error. Observable fit agreement and sensible-looking profile curvature leave room for incorrect underlying physics. [Ablations](../results/phase3/summary/ablation_paired.csv) · [False-confidence diagnostic](PRACTICAL_IDENTIFIABILITY.md)

**Uncertainty finding.** The preregistered available profile sets contained truth in 45/57 cases. Refining crossings without changing the profile objective increased that to 55/57 on the same cases. Coarse grid interpolation was part of the under-inclusion. Independent calibration of refined uncertainty and rejection remains open. [Nominal profile results](PRACTICAL_IDENTIFIABILITY.md)

## Research decisions and contrary evidence

- The synthetic design's larger budgets help on average, with 60.0% recovery at 5 and 75.0% at 101, but 13 and 34 are nonmonotonic in the unpaired, mixed strata. A wider band spreads a fixed budget and performed worse overall in this design (75.5% at two decades and 65.2% at six). These aggregate differences do not prove how any one specimen responds to a change of budget or bandwidth. [Map cells](../results/phase3/summary/recoverability_map_cells.csv)
- Recovery at noise scale 0.0005 was 81.8%, falling to 55.1% at 0.008. The paired covariance control isolates a different mechanism: correlated errors change the direction of problem information. Relative to a same-variance iid reference, AR(1) at 0.85 raised the median local target standard-deviation lower bound by 35%, with individual ratios both below and above one. [Covariance control](../results/phase3/controls/paired_covariance_information.csv)
- The fixed step arm changed neither recovery count nor the overall paired median in this experiment. Half the cases never measured the first step frequency. In the exposed subset median absolute time error increased by about 0.00079 decade. Do not generalize this result to windows centered on a severe step or to the PPC shared features. The calibration and outlier arms show independent stress effects. [Threshold and step sensitivity](../results/phase3/controls/threshold_and_step_sensitivity.csv)
- PPC 319/324 K are useful descriptive references. Full sweeps and conductive assumptions move fitted peak times, and sparse held-out errors depend on the component. We lack the original independent repeat spectra, calibration range logs and external physical peak-time truth needed for empirical uncertainty coverage. The 315 K published value remains unresolved. [Experimental application](EXPERIMENTAL_APPLICATION.md)
- The independently verified Phase 2.1 classifications and finite arithmetic checks supersede the working interpretation of the raw spectra without rewriting the reviewed records. Zenodo is instrument-limited and both acquisition setup and the specific origin of the shared features remain open. [Phase 2.1](PHASE2_1_CORRECTIONS.md)

## Reproduce and inspect the deliverables

Use Python 3.12 and the pinned requirements. Run from the project root.

```sh
python -m unittest -v
python phase21.py
OPENBLAS_NUM_THREADS=1 python phase3_analysis.py --stage coverage
OPENBLAS_NUM_THREADS=1 python phase3_analysis.py --stage pilot
OPENBLAS_NUM_THREADS=1 python phase3_analysis.py --stage confirmatory
OPENBLAS_NUM_THREADS=1 python phase3_analysis.py --stage ablation
OPENBLAS_NUM_THREADS=1 python phase3_analysis.py --stage ppc
OPENBLAS_NUM_THREADS=1 python phase3_controls.py
python phase3_summary.py
```

The main stage writes independently reviewable blocks. Each includes the case manifest, observations and model predictions with explicit provenance components, per-case recovery, profile grids, optimizer logs and local information tables. The exact frozen config and Git base are in the performance records. The synthetic master data are stored separately from PPC diagnostic outputs. [Outputs](../results/phase3) · [Config](../configs/phase3.json)

| Technical topic | Record |
|---|---|
| Plan, literature and parameter domains | [Research plan](PHASE3_RESEARCH_PLAN.md) · [Factors and gates](PHASE3_PREREGISTRATION.md) · [Protocol notes](PHASE3_PROTOCOL_NOTES.md) · [Literature](PHASE3_LITERATURE_REVIEW.md) · [Parameter registry](PARAMETER_REGISTRY.csv) |
| Derivatives, rank and information | [Derivations](MATHEMATICAL_DERIVATIONS.md) · [Sensitivity](SENSITIVITY_ANALYSIS.md) · [Structural identifiability](STRUCTURAL_IDENTIFIABILITY.md) · [Fisher information](FISHER_INFORMATION.md) |
| Uncertainty, discrepancy and recovery | [Profiles](PROFILE_LIKELIHOOD.md) · [Practical identifiability](PRACTICAL_IDENTIFIABILITY.md) · [Noise and discrepancy](NOISE_AND_DISCREPANCY.md) · [Maps](RECOVERABILITY_MAPS.md) |
| Experiments and review | [Experimental diagnostics](EXPERIMENTAL_APPLICATION.md) · [Performance](PHASE3_PERFORMANCE.md) · [Scientific limitations](PHASE3_LIMITATIONS.md) · [Adversarial review](PHASE3_INTERNAL_REVIEW.md) · [Decision log](RESEARCH_DECISIONS.md) · [Readiness](PHASE4_READINESS.md) · [Interview questions](PHASE3_INTERVIEW.md) |
