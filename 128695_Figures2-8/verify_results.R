#!/usr/bin/env Rscript
file_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
root <- dirname(normalizePath(sub("^--file=", "", file_argument[[1L]]),
                               winslash = "/", mustWork = TRUE))
args <- commandArgs(TRUE)
if (length(args) > 1L) stop("Usage: Rscript verify_results.R [result directory]")
result_root <- if (length(args)) args[[1L]] else {
  Sys.getenv("CRC_RESULTS_DIR", unset = file.path(root, "results"))
}
result_table <- function(figure, filename) {
  read.csv(file.path(result_root, figure, filename), stringsAsFactors = FALSE,
           check.names = FALSE)
}
expect_equal <- function(actual, expected, label) {
  if (!isTRUE(all.equal(actual, expected, check.attributes = FALSE))) {
    stop(label, " differs from reference. Observed ", paste(actual, collapse = ", "),
         ". Expected ", paste(expected, collapse = ", "), ".", call. = FALSE)
  }
}

expected <- read.csv(file.path(root, "expected_results", "DESeq2_paired_T_vs_H_DEG_summary.csv"))
counts <- result_table("Figure2", "Figure2_source_data/Figure2_DEG_counts.csv")
expect_equal(counts$Count[match(c("Upregulated", "Downregulated"), counts$Direction)],
             c(expected$Upregulated_in_tumour, expected$Downregulated_in_tumour), "Figure 2 DEG counts")
expect_equal(sum(counts$Count), expected$Total_DEGs, "Figure 2 total DEGs")
pca <- result_table("Figure2", "Figure2_source_data/Figure2_PCA_variance.csv")
expect_equal(round(pca$variance_pct[1:2], 2), c(41.61, 11.31), "Figure 2 PC1 and PC2 variance")

replication <- result_table("Figure3", "Figure3_summary.csv")
expect_equal(replication$measurable, c(3799, 4021), "Figure 3 measurable overlaps")
expect_equal(replication$same, c(3516, 3559), "Figure 3 same-direction overlaps")
expect_equal(replication$both, c(1460, 597), "Figure 3 significant overlaps")
expect_equal(replication$same_both, c(1455, 592), "Figure 3 significant same-direction overlaps")

enrichment <- result_table("Figure4", "Figure4_selected_GSEA_gene_sets.csv")
expect_equal(round(enrichment$NES, 6), c(2.988824, -2.346445), "Figure 4 normalized enrichment scores")

networks <- result_table("Figure5", "Figure5_network_summary.csv")
ppi <- networks[networks$Network == "PPI source", ]
tf <- networks[networks$Network == "TF source", ]
expect_equal(c(ppi$Nodes, ppi$Edges), c(3134, 17709), "Figure 5 PPI network counts")
expect_equal(c(tf$TFs, tf$Targets, tf$Edges), c(105, 2712, 7102), "Figure 5 TF network counts")

modules <- result_table("Figure6", "Figure6D_overlap_source_data.csv")
expect_equal(modules$Shared, 61, "Figure 6 shared genes")
expect_equal(round(modules$Jaccard_index, 6), 0.171831, "Figure 6 Jaccard index")

shared <- result_table("Figure7", "Figure7A_shared_gene_source_data.csv")
hubs <- result_table("Figure7", "Figure7B_candidate_gene_source_data.csv")
expect_equal(c(nrow(shared), nrow(hubs)), c(61, 6), "Figure 7 shared genes and candidates")

survival <- result_table("Figure8", "Figure8_REML_meta_analysis_all_17_genes.csv")
expect_equal(nrow(survival), 17, "Figure 8 pooled estimates")
expect_equal(survival$Gene[order(survival$P)[1:4]], c("UTP18", "UTP15", "CDC20", "WDR43"),
             "Figure 8 four smallest nominal pooled P values")

message("Figure 2-8 numerical checks passed: ", normalizePath(result_root, winslash = "/"))
