# Figure-to-input mapping

| Figure | Reproduction starts from | What the included code computes | Code and inputs to add for a full manuscript release |
| --- | --- | --- | --- |
| 2 | Bundled Sichuan gene count matrix and coded paired sample labels | Paired DESeq2, PCA and Pearson correlation on variance-stabilized expression, differential-expression counts and volcano plot | Sequencing-data accession and retrieval, explicit pair map, alignment and count-generation workflow, RNA-QC data and RIN sensitivity code |
| 3 | Gene-level overlap tables for GSE44076 and GSE50760 | Concordance, overlap summaries and effect-size comparisons. Cohort-level DEG and sample totals are values taken from the manuscript | GEO retrieval, metadata and pair selection, preprocessing, probe-to-gene mapping, paired models, and generation of both overlap tables. Compute the hard-coded totals from those upstream outputs in the release workflow |
| 4 | GO, KEGG, Reactome and WikiPathways enrichment tables and GO/KEGG GSEA result objects | Selected enrichment plots and DNA replication and calcium signaling GSEA curves | Code to generate the enrichment inputs, gene universe and identifier mapping, versioned gene sets, ranked genes, permutations and seeds where applicable |
| 5 | STRING nodes and edges, TF edges and central TF table | Network summaries, selected PPI subnetworks and TF displays | Database versions or dated snapshots, evidence and score filters, gene mapping, network construction and selection rules |
| 6 | Module–trait correlations and module-comparison statistics | Heatmaps, log(CEA) correlations and Jaccard overlap display | WGCNA construction for tumor and adjacent samples, clinical trait coding, variance/MAD feature filtering, correlation and multiplicity settings, module selection and robustness analysis |
| 7 | Checked Supplementary Table S11 workbook | Cross-method hub-candidate plot and paired log₂ fold-change display | Code to regenerate the workbook, per-network MM/GS and FDR, sign checks, sensitivity/resampling analysis and the DESeq2 output joined to the hub table |
| 8 | TCGA-COAD/READ and GSE39582 Cox summary estimates for 17 candidate genes | Random-effects REML meta-analysis and exploratory forest plot | Cohort retrieval and inclusion rules, endpoints and censoring, covariate coding, 1-SD expression scaling, missing-data policy and Cox models with patient-level data acquired through approved channels |

## Settings visible in the bundled workflow

- Figure 2 uses `~ patient_id + tissue_type`, tumor versus adjacent, and filters to counts ≥ 10 in ≥ 10 samples. Differential expression requires BH-adjusted P < 0.05 and absolute log₂ fold change > 1. VST is applied with `blind = FALSE`.
- Figure 3 compares directions in all measurable Sichuan DEGs and also summarizes DEGs meeting both cutoffs in each cohort. The two populations use different denominators.
- Figure 4 displays direction-specific results with q < 0.05. The GSEA curves use GO:0006260 (DNA replication) and hsa04020 (calcium signaling pathway).
- Figure 5 uses seed 123 for layout and displays up to 18 nodes in each representative PPI subnetwork. Figure 6 marks nominal P < 0.05, 0.01 and 0.001 with superscripts a, b and c, respectively.
- Figure 7 applies the manuscript candidate rules to each full-cohort network, including absolute MM ≥ 0.80, absolute GS ≥ 0.50, the two adjusted P cutoffs, and matching GS directions across networks. The drawn guides refer to the plotted averages.
- Figure 8 uses REML on log hazard ratios with standard errors derived from their cohort confidence intervals. Estimates are expressed per 1-SD increase in gene expression. The four displayed genes have the smallest nominal pooled P values among the 17 genes in the bundled run. The final multiple-testing family covers the 17 candidates.
