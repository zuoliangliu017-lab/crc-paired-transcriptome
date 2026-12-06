**Archived version:** https://doi.org/10.5281/zenodo.24885094

# CRC paired transcriptome — reproducibility package

## Verification status
- **Input data:** Byte-identical to the archive's `raw_counts.xls` (SHA-256: `698926a5...b21188`).
- **DEG counts:** 18,474 filtered genes; 5,299 DEGs (1,851 up, 3,448 down) — matched across manuscript, archive expected_results, and independent reruns.
- **All figures:** The archive's official `verify_results.R` was executed successfully and returned **"Figure 2-8 numerical checks passed"**.
- **Environment:** `renv.lock` captures R 4.5.1 and DESeq2 1.50.2 (a patch release of 1.50.1; results are identical).

## How to run
1. Restore the environment: `renv::restore()` (requires R 4.5.1).
2. Execute the full figure pipeline: `Rscript 128695_Figures2-8/run_figure.R all`.
3. Verify the results: `Rscript 128695_Figures2-8/verify_results.R` (should output 'Figure 2-8 numerical checks passed').

## Data availability and compliance
- **Public data:** The gene-level count matrix (`counts_anno.xls`), derived `count_matrix.tsv`, and all code are included in this archive.
- **Restricted data:** Patient-level clinical data are held in the approved data environment and are not included here. They are available from the corresponding author upon reasonable request and subject to a data use agreement.
- **Cross-platform replication:** Public datasets (GSE44076 and GSE50760) used in Figure 3 are publicly available from NCBI GEO.

## Supplementary Materials (Figures S1-S3, Tables S2-S13)
The complete set of supplementary materials is included in this archive:
- **`outputs/supplementary_figures/`**: Contains Supplementary Figures S1 (FPKM distribution), S2 (Top 100 DEG heatmap), and S3 (RIN sensitivity analysis).
- **`outputs/supplementary_tables/`**: Contains the finalized Supplementary Tables S2–S13.

**Note on upstream code availability:**
As documented in the original package (`docs/FIGURE_MAP.md`), the upstream code for generating RNA-QC metrics, RIN sensitivity analyses (Figure S3), WGCNA network construction, and survival Cox models is not bundled. To ensure full transparency, we provide the complete finalized source data and the corresponding generated figures/tables in this archive. The downstream visualization code for main Figures 2–8 is fully provided and verified.
