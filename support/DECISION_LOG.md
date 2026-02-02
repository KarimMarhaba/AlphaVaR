# DECISION_LOG: Scientific Rationale

| Date | Decision | Rationale |
| :--- | :--- | :--- |
| 2025-12-25 | Standardized Subsetting | Implemented `av_subset()` to ensure statistical validity for gene-specific analysis. |
| 2025-12-25 | BH-Correction | BH-method chosen for P-adjustment to balance Power and FDR in large-scale variant screens. |
| 2025-12-25 | Absolute Scores for Stats | Core enrichment stats use `abs(score)` because AlphaGenome quantile scores represent effect magnitude regardless of direction. |