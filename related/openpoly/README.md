# Parallel project 1 — polymer thermal property prediction and inverse design
This is an independent branch. Keep it out of the dielectric training pipeline. Molecular structure records do not contain frequency-resolved signals.

Source: OpenPoly experimental polymer database, distributed by mkarim14 at https://huggingface.co/datasets/mkarim14/OpenPoly/blob/main/README.md. Original database https://cleanenergymaterials.cn/polymer/polymer_database/experiment_polymer_database . Distributor identifies CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/). Workbook is unchanged from that mirror. SHA-256 `5d0fc37a2a9b23c8858245334bea4545394c94171ea1d5342568d3057e53f53a`. Counts and statistics are our derived files. Preserve credit. Verify upstream provenance before publishing models.

In a separate environment install pandas and openpyxl and run python audit_thermal.py here. The downloaded workbook has 13,116 rows, 42 fields and 12,804 unique PSMILES strings. 8,471 Tg labels cover 8,388 strings. There are 170 Tm and 175 Td labels, with 167 complete triples. Distinct strings can still encode equivalent polymers. See column_counts.csv and thermal_stats.csv. Check units, repeat-unit endpoints, provenance and conflicting values before modeling.

Research question: can uncertainty-aware screening find high-Tg candidates using fewer measured labels? Start with Tg. Explore Tg/Tm/Td multitask learning with masked missing labels only after establishing independent baselines. Avoid complete-case selection as the main cohort.
1. Normalize repeat units, track rejected records, group structures and chemical families before splitting. Reserve unfamiliar families for external-style assessment.
2. Compare RDKit descriptors, fingerprints and graph representations. Begin with linear regression, random forest and XGBoost. Candidate extensions include SVR, Gaussian processes, neural nets and GNNs.
3. Evaluate MAE in kelvin, paired uncertainty, calibration, out-of-domain degradation and learning curves. Fit preprocessing within training folds.
4. For retrospective active learning, hide labels in a training pool. Compare random acquisition, uncertainty and Bayesian optimization at fixed budgets. Keep evaluation families untouched.
5. Candidate screening is limited to an explicit library with known feasibility constraints. Predicted Tg alone cannot establish synthesis feasibility. Require actual mechanistic justification before calling a model physics-informed.
Outputs planned: cleaned index, split manifest, baseline report, uncertainty plots, screening shortlist and manuscript. Only the data audit is implemented here.
