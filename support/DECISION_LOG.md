# DECISION_LOG: Scientific Rationale

| Date | Decision | Rationale |
| :--- | :--- | :--- |
| 2025-12-25 | Standardized Subsetting | Implemented `av_subset()` to ensure statistical validity for gene-specific analysis. |
| 2025-12-25 | BH-Correction | BH-method chosen for P-adjustment to balance Power and FDR in large-scale variant screens. |
| 2025-12-25 | Absolute Scores for Stats | Core enrichment stats use `abs(score)` because AlphaGenome quantile scores represent effect magnitude regardless of direction. |
| 2026-02-02 | Wilcoxon for Group Comparison | Wilcoxon-Mann-Whitney test chosen for `av_compare_groups()` as non-parametric method robust to outliers and non-normal distributions (TASK_02). |
| 2026-02-02 | Minimum Sample Size n >= 5 | Groups with < 5 observations per item are skipped to ensure statistical validity of Wilcoxon test. |
| 2026-02-02 | Alphabetical Group Ordering | Groups sorted alphabetically (A, B) for consistent, reproducible output across runs. |
| 2026-02-02 | Wilcoxon for Group Comparison | Wilcoxon-Mann-Whitney test chosen for `av_compare_groups()` as non-parametric method robust to outliers and non-normal distributions. |
| 2026-02-02 | Minimum Sample Size n >= 5 | Groups with < 5 observations are skipped to ensure statistical validity of Wilcoxon test. |
| 2026-02-02 | Alphabetical Group Ordering | Groups are sorted alphabetically (A, B) for consistent, reproducible output across runs. |
```