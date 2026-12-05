# Validation record

The numerical reference checks use results from prior completed runs on Windows 11 with R 4.5.1 and the figure code on which this package is based. Figure 2 used DESeq2 1.50.2. Figures 3–8 were run with the same analysis input tables or objects now bundled. The archive checksum validation covers all bundled inputs and reference outputs. The selected source tables are checked by `verify_results.R`.

Figure 2 in the updated runner read the bundled count matrix and reported 18,474 genes after filtering. Automated execution stopped during that rerun after the preliminary count check. The new all-figure run, the new Figure 2 vector PDF export, and fresh restoration of the dependency lockfile remain to be tested. The bundled Figure 2 PNG, editable PowerPoint, legends and source tables come from the previous completed run, and its TIFF is a lossless conversion of the reference PNG.

| Figure | Reference checks |
| --- | --- |
| 2 | 18,474 tested genes, 5,299 DEGs (1,851 up and 3,448 down), PC1 41.61%, PC2 11.31% |
| 3 | 3,516/3,799 concordant measurable genes for GSE44076 and 3,559/4,021 for GSE50760. Among DEGs in both cohorts, 1,455/1,460 and 592/597 were concordant, respectively. |
| 4 | DNA replication NES 2.988824 and calcium signaling NES −2.346445 |
| 5 | PPI network of 3,134 nodes and 17,709 edges. TF results of 105 TFs, 2,712 distinct targets and 7,102 edges. |
| 6 | 61 shared genes and Jaccard index 0.171831 |
| 7 | 61 shared genes and six selected hub candidates |
| 8 | 17 pooled estimates. The lowest four nominal pooled P values were for UTP18, UTP15, CDC20 and WDR43. |
