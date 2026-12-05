# Figure 2 | WJGO submission version | Manuscript 128695
#
# From the archive root, use Rscript run_figure.R Figure2.
# raw_counts.xls is tab-delimited text.
#
# Usage:
#   Rscript Figure2_WJGO_v2.R [count_file] [sample_qc_file_or_-] [output_dir]
#
# The second argument is optional. A QC file can be a CSV/TSV with sample_id
# and RIN columns or the Supplementary Table S3 Excel workbook. Use "-" to
# skip QC. The count file supports both T16/H16 and P01_T/P01_H style IDs.
# If neither a QC file nor a recognised default is available, the figure
# includes tissue type, and the script reports that RIN could not be plotted.
#
# Primary outputs: Figure_2_WJGO_600dpi.png and Figure_2_WJGO_editable.pptx.
# Two additional PNGs display the full anonymised sample identifiers for
# panels A and B. Figure2_source_data/ holds the data used in the panels.
#
# Paired DESeq2 model: ~ patient_id + tissue_type. Tumor vs adjacent.
# Manuscript prefilter: count >= 10 in >= 10 samples. Wald test with BH
# adjustment. DEG threshold: adjusted P < 0.05 and |log2 fold change| > 1.
# Tahoma regular and bold must be available in the Windows or R font database.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 3L) stop("Supply at most three arguments. See the script header.")

ROOT_DIR <- Sys.getenv("FIGURE2_ROOT", unset = "inputs/Figure2")
if (length(args) >= 1L) {
  COUNT_FILE <- args[[1L]]
} else {
  candidates <- file.path(ROOT_DIR, c("raw_counts.xls", "raw_counts.tsv",
                                     "raw_counts.txt", "raw_counts"))
  candidates <- candidates[file.exists(candidates)]
  if (!length(candidates)) {
    stop("Cannot find raw_counts.xls, .tsv, .txt or raw_counts in ", ROOT_DIR,
         ". Supply a tab-delimited count file as the first argument.")
  }
  COUNT_FILE <- candidates[[1L]]
}
if (!file.exists(COUNT_FILE)) stop("Count file does not exist: ", COUNT_FILE)

QC_FILE <- if (length(args) >= 2L) args[[2L]] else ""
if (!nzchar(QC_FILE)) {
  qc_names <- c("paired_metadata.tsv", "Figure2_sample_qc.csv",
                "Supplementary_Table_S3_RNA_seq_QC_complete.xlsx")
  qc_candidates <- file.path(dirname(COUNT_FILE), qc_names)
  qc_candidates <- qc_candidates[file.exists(qc_candidates)]
  if (length(qc_candidates)) QC_FILE <- qc_candidates[[1L]]
}
if (identical(QC_FILE, "-")) QC_FILE <- ""
if (nzchar(QC_FILE) && !file.exists(QC_FILE)) {
  stop("Sample QC file does not exist: ", QC_FILE)
}
OUTPUT_DIR <- if (length(args) >= 3L) args[[3L]] else {
  "results/Figure2"
}

# Combined width 167.64 mm and height 152.4 mm, both within WJGO limits.
FIGURE_WIDTH_IN <- 6.6
FIGURE_HEIGHT_IN <- 6.0
OUTPUT_DPI <- 600
PANEL_GAP_MM <- 4
BASE_FONT <- "Tahoma"
DEG_ALPHA <- 0.05
DEG_LFC <- 1

cran_packages <- c("ggplot2", "pheatmap", "ggrepel", "scales", "ragg",
                   "systemfonts", "officer", "rvg", "xml2", "zip")
if (nzchar(QC_FILE) && tolower(tools::file_ext(QC_FILE)) == "xlsx") {
  cran_packages <- c(cran_packages, "readxl")
}
missing_cran <- cran_packages[
  !vapply(cran_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_cran)) {
  stop("Missing R packages: ", paste(missing_cran, collapse = ", "), call. = FALSE)
}
if (!requireNamespace("DESeq2", quietly = TRUE)) {
  stop("Install DESeq2 in the documented R environment before running Figure 2.", call. = FALSE)
}
suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(pheatmap)
})
if (as.character(utils::packageVersion("DESeq2")) != "1.50.2") {
  warning("This archive was verified with DESeq2 1.50.2. The current version is ",
          utils::packageVersion("DESeq2"), ". Compare the generated statistics with the reference results.")
}
installed_fonts <- systemfonts::system_fonts()
tahoma_fonts <- installed_fonts[tolower(installed_fonts$family) == "tahoma", ]
if (!nrow(tahoma_fonts) || !any(grepl("bold", tahoma_fonts$style, ignore.case = TRUE))) {
  stop("WJGO requires Tahoma regular and bold. Install both font faces and ",
       "restart R before running this script.")
}
source_dir <- file.path(OUTPUT_DIR, "Figure2_source_data")
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

write_source <- function(x, name, row_names = FALSE) {
  utils::write.csv(x, file.path(source_dir, paste0(name, ".csv")),
                   row.names = row_names, na = "")
}
set.seed(123)

raw_data <- read.delim(
  COUNT_FILE,
  header = TRUE,
  sep = "\t",
  quote = "",
  comment.char = "",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

if (!"id" %in% names(raw_data)) {
  stop("The raw-count file must contain a gene identifier column named 'id'.")
}

sample_columns <- grep("^([TH][0-9]+|P[0-9]+_[TH])$", names(raw_data), value = TRUE)

if (length(sample_columns) != 60L) {
  stop(
    "Expected 60 sample columns such as T16/H16 or P01_T/P01_H, but found ",
    length(sample_columns), "."
  )
}

if (anyDuplicated(sample_columns)) stop("Duplicate sample IDs in the count file.")
if (anyNA(raw_data$id) || any(!nzchar(trimws(as.character(raw_data$id))))) {
  stop("Every count row must have a gene identifier.")
}

count_matrix <- as.matrix(raw_data[, sample_columns, drop = FALSE])
storage.mode(count_matrix) <- "numeric"

if (anyNA(count_matrix)) {
  stop("Missing or non-numeric values were detected in the count matrix.")
}

if (any(count_matrix < 0)) {
  stop("Negative values were detected in the count matrix.")
}

if (any(abs(count_matrix - round(count_matrix)) > 1e-8)) {
  stop("DESeq2 requires raw integer counts, but non-integer values were detected.")
}

count_matrix <- round(count_matrix)
rownames(count_matrix) <- make.unique(as.character(raw_data$id))

# Build and validate the matched pairs. IDs come directly from the count file.
suffix_format <- grepl("^P", sample_columns)
sample_info <- data.frame(
  sample_id = sample_columns,
  tissue_type = factor(ifelse(suffix_format, sub("^.*_", "", sample_columns),
                              substr(sample_columns, 1L, 1L)), levels = c("H", "T")),
  patient_id = factor(ifelse(suffix_format, sub("_[TH]$", "", sample_columns),
                             sub("^[TH]", "", sample_columns))),
  row.names = sample_columns
)
pair_table <- table(sample_info$patient_id, sample_info$tissue_type)
if (nrow(pair_table) != 30L || !all(pair_table == 1L)) {
  stop("The supplied sample IDs must identify exactly 30 complete tumor-adjacent pairs.")
}

read_sample_qc <- function(path, sample_ids) {
  ext <- tolower(tools::file_ext(path))
  if (ext == "xlsx") {
    sheets <- readxl::excel_sheets(path)
    if ("Sample_level_QC" %in% sheets) {
      qc <- readxl::read_excel(path, sheet = "Sample_level_QC", skip = 2L)
    } else {
      qc <- readxl::read_excel(path)
    }
  } else if (ext == "csv") {
    qc <- utils::read.csv(path, check.names = FALSE)
  } else {
    qc <- utils::read.delim(path, check.names = FALSE)
  }
  names(qc) <- tolower(gsub("[^[:alnum:]]", "", names(qc)))
  id_columns <- intersect(c("sampleid", "qcid"), names(qc))
  if (!length(id_columns) || !"rin" %in% names(qc)) {
    stop("QC metadata must contain a Sample ID or QC ID column and a RIN column.")
  }
  for (id_column in id_columns) {
    keys <- toupper(trimws(as.character(qc[[id_column]])))
    if (anyDuplicated(keys[keys %in% toupper(sample_ids)])) next
    matches <- match(toupper(sample_ids), keys)
    if (!anyNA(matches)) {
      rin <- suppressWarnings(as.numeric(qc$rin[matches]))
      if (any(!is.finite(rin) | rin < 1 | rin > 10)) {
        stop("RIN is missing or outside 1-10 for some matched samples.")
      }
      return(rin)
    }
  }
  stop("Could not match all 60 samples to unique QC records. Use the same ",
       "deidentified IDs as in the count file or supply a matching QC ID column.")
}

if (nzchar(QC_FILE)) {
  sample_info$RIN <- read_sample_qc(QC_FILE, sample_info$sample_id)
} else {
  message("No sample QC file supplied. RIN annotations are omitted.")
}
write_source(sample_info, "Figure2_sample_metadata")

dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData = sample_info,
  design = ~ patient_id + tissue_type
)

keep <- rowSums(counts(dds) >= 10) >= 10L
if (sum(keep) == 0L) stop("No genes pass the manuscript expression filter.")
dds <- dds[keep, ]
message("Genes tested after filtering: ", sum(keep))
dds <- DESeq(dds, test = "Wald", quiet = TRUE)

res <- results(
  dds,
  contrast = c("tissue_type", "T", "H"),
  alpha = DEG_ALPHA,
  pAdjustMethod = "BH"
)

res_df <- as.data.frame(res)
res_df$gene <- rownames(res_df)

res_df$regulation <- "Other genes"

res_df$regulation[
  !is.na(res_df$padj) &
    res_df$padj < DEG_ALPHA &
    res_df$log2FoldChange > DEG_LFC
] <- "Up"

res_df$regulation[
  !is.na(res_df$padj) &
    res_df$padj < DEG_ALPHA &
    res_df$log2FoldChange < -DEG_LFC
] <- "Down"

res_df$regulation <- factor(
  res_df$regulation,
  levels = c("Down", "Other genes", "Up")
)

write_source(res_df, "Figure2_DESeq2_paired_results")

calculated_up <- sum(res_df$regulation == "Up", na.rm = TRUE)
calculated_down <- sum(res_df$regulation == "Down", na.rm = TRUE)

message(
  "Recalculated DEGs: Up = ", calculated_up,
  "; Down = ", calculated_down
)

reference <- data.frame(
  metric = c("Genes tested", "Upregulated", "Downregulated"),
  fitted = c(nrow(res_df), calculated_up, calculated_down),
  manuscript = c(18474L, 1851L, 3448L)
)
reference$matches <- reference$fitted == reference$manuscript
write_source(reference, "Figure2_manuscript_count_check")
if (!all(reference$matches)) {
  warning("This run differs from the manuscript counts. See ",
          "Figure2_source_data/Figure2_manuscript_count_check.csv. ",
          "Panels C and D both use the current fitted results. ",
          "Reconcile the inputs before submission.")
}

# Variance-stabilising transformation

vsd <- vst(dds, blind = FALSE)
vsd_matrix <- assay(vsd)


# WJGO style. Nominal text 7 pt. Axis lines and ticks about 0.1 mm.
group_colors <- c("Adjacent" = "#2166A5", "Tumor" = "#D97913")
deg_colors <- c("Downregulated" = "#2166A5", "Other genes" = "#A3A7AD",
                "Upregulated" = "#D97913")
body_theme <- theme_classic(base_size = 7, base_family = BASE_FONT) +
  theme(
    text = element_text(color = "black", lineheight = 10/7),
    axis.title = element_text(face = "bold", size = 7),
    axis.title.x = element_text(margin = margin(t = 1, unit = "mm")),
    axis.title.y = element_text(margin = margin(r = 1, unit = "mm")),
    axis.text = element_text(size = 7, color = "black"),
    axis.text.x = element_text(margin = margin(t = 1, unit = "mm")),
    axis.text.y = element_text(margin = margin(r = 1, unit = "mm")),
    axis.line = element_line(linewidth = 0.13, color = "black"),
    axis.ticks = element_line(linewidth = 0.13, color = "black"),
    axis.ticks.length = grid::unit(1, "mm"),
    legend.title = element_text(face = "bold", size = 7),
    legend.text = element_text(size = 7),
    legend.position = "bottom",
    legend.key.size = grid::unit(3, "mm"),
    legend.spacing.x = grid::unit(1, "mm"),
    legend.margin = margin(),
    plot.subtitle = element_text(size = 7, margin = margin(b = 1, unit = "mm")),
    plot.margin = margin(1, 2, 1, 2, unit = "mm")
  )

# A. PCA coordinates and sample metadata use the same order as the score matrix.
pca <- prcomp(t(vsd_matrix), center = TRUE, scale. = FALSE)
pca_variance <- 100 * pca$sdev^2 / sum(pca$sdev^2)
pca_df <- data.frame(
  sample_info[rownames(pca$x), , drop = FALSE],
  PC1 = pca$x[, 1L], PC2 = pca$x[, 2L], row.names = NULL
)
pca_df$Tissue <- factor(ifelse(pca_df$tissue_type == "T", "Tumor", "Adjacent"),
                        levels = names(group_colors))
write_source(pca_df, "Figure2_PCA_coordinates")
write_source(data.frame(PC = seq_along(pca_variance), variance_pct = pca_variance),
             "Figure2_PCA_variance")

panel_a <- ggplot(pca_df, aes(PC1, PC2, color = Tissue, shape = Tissue)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.14, color = "#A5A9AE") +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.14, color = "#A5A9AE") +
  geom_point(size = 1.6, alpha = 0.9) +
  scale_color_manual(values = group_colors, name = "Tissue") +
  scale_shape_manual(values = c("Adjacent" = 16, "Tumor" = 17), name = "Tissue") +
  labs(x = sprintf("PC1 (%.2f%%)", pca_variance[1]),
       y = sprintf("PC2 (%.2f%%)", pca_variance[2])) +
  body_theme

panel_a_annotated <- panel_a +
  ggrepel::geom_text_repel(
    aes(label = sample_id), family = BASE_FONT, size = 5/ggplot2::.pt,
    seed = 123, max.overlaps = Inf, max.iter = 20000, max.time = 2,
    box.padding = grid::unit(0.7, "mm"), point.padding = grid::unit(0.5, "mm"),
    min.segment.length = 0, segment.color = "#747A81", segment.size = 0.12,
    show.legend = FALSE
  ) +
  scale_x_continuous(expand = expansion(mult = 0.12)) +
  scale_y_continuous(expand = expansion(mult = 0.12))

# B. Preserve clustering of Pearson correlation profiles from the original
# script. Extend the correlation scale if values fall below the old 0.70 limit.
sample_correlation <- cor(vsd_matrix, method = "pearson")
if (any(!is.finite(sample_correlation))) stop("The sample correlation matrix contains non-finite values.")
write_source(sample_correlation, "Figure2_sample_correlation_matrix", row_names = TRUE)

annotation <- data.frame(
  Tissue = factor(ifelse(sample_info$tissue_type == "T", "Tumor", "Adjacent"),
                  levels = names(group_colors)),
  row.names = sample_info$sample_id
)
annotation_colors <- list(Tissue = group_colors)
if ("RIN" %in% names(sample_info)) {
  annotation$RIN <- sample_info$RIN
  annotation_colors$RIN <- c("#F7F7F7", "#5C3F86")
}

cor_min <- min(0.7, floor(min(sample_correlation) * 10) / 10)
cor_colors <- grDevices::colorRampPalette(c("#F5FAFD", "#B8D2E7", "#4B81AE", "#123A60"))(100)
cor_breaks <- seq(cor_min, 1, length.out = length(cor_colors) + 1L)
cor_ticks <- pretty(c(cor_min, 1), n = 4)
cor_ticks <- sort(unique(c(cor_min, cor_ticks[cor_ticks > cor_min & cor_ticks < 1], 1)))
cor_tree <- hclust(dist(sample_correlation), method = "complete")
write_source(data.frame(order = seq_along(cor_tree$order),
                        sample_id = colnames(sample_correlation)[cor_tree$order]),
             "Figure2_heatmap_sample_order")

# pheatmap measures labels on its own temporary PDF device, which only
# knows core PDF fonts. Apply Tahoma to the editable text before drawing
# the returned grob on the final PNG or PowerPoint device.
set_heatmap_font <- function(grob) {
  if (inherits(grob, "text")) grob$gp$fontfamily <- BASE_FONT
  if (length(grob$grobs)) grob$grobs <- lapply(grob$grobs, set_heatmap_font)
  if (length(grob$children)) {
    grob$children <- do.call(grid::gList, lapply(grob$children, set_heatmap_font))
  }
  grob
}

make_heatmap <- function(show_ids, tree_height) {
  # pheatmap measures fixed cell dimensions in points (72 per inch).
  side_mm <- if (show_ids) 114 else 54
  cell_pt <- side_mm * 72 / (25.4 * nrow(sample_correlation))
  heatmap <- pheatmap::pheatmap(
    sample_correlation, color = cor_colors, breaks = cor_breaks,
    cellwidth = cell_pt, cellheight = cell_pt,
    cluster_rows = cor_tree, cluster_cols = cor_tree,
    show_rownames = show_ids, show_colnames = show_ids, angle_col = "90",
    annotation_row = annotation["Tissue"], annotation_col = annotation,
    annotation_names_row = FALSE, annotation_names_col = FALSE,
    annotation_colors = annotation_colors,
    legend_breaks = cor_ticks, legend_labels = formatC(cor_ticks, digits = 2, format = "f"),
    border_color = NA, fontsize = 7, fontsize_row = 5, fontsize_col = 5,
    treeheight_row = tree_height, treeheight_col = tree_height, silent = TRUE
  )$gtable
  for (i in which(heatmap$layout$name %in% c("row_tree", "col_tree"))) {
    heatmap$grobs[[i]]$gp$lwd <- 0.45
  }
  key <- heatmap$layout[heatmap$layout$name == "legend", ]
  title <- grid::textGrob(expression(bold(Pearson)~italic(r)), x = grid::unit(0, "npc"),
    y = grid::unit(1, "npc") + grid::unit(2, "mm"), just = c("left", "bottom"),
    gp = grid::gpar(fontfamily = BASE_FONT, fontsize = 7, fontface = "bold"))
  heatmap <- gtable::gtable_add_grob(heatmap, title, t = key$t, l = key$l,
                                     clip = "off", name = "correlation_title")
  heatmap <- gtable::gtable_add_cols(heatmap, grid::unit(3, "mm"))
  set_heatmap_font(heatmap)
}

# C. Use the same DESeq2 fit as panel D. Never import historical bar heights.
deg_counts <- data.frame(
  Direction = factor(c("Downregulated", "Upregulated"),
                     levels = c("Downregulated", "Upregulated")),
  Count = c(calculated_down, calculated_up)
)
write_source(deg_counts, "Figure2_DEG_counts")
panel_c <- ggplot(deg_counts, aes(Direction, Count, fill = Direction)) +
  geom_col(width = 0.58) +
  geom_text(aes(label = scales::comma(Count)), vjust = -0.38,
            size = 7/ggplot2::.pt, family = BASE_FONT, fontface = "bold") +
  scale_fill_manual(values = deg_colors, guide = "none") +
  scale_y_continuous(labels = scales::label_comma(),
                     expand = expansion(mult = c(0, 0.15), add = c(0, 1))) +
  labs(x = NULL, y = "Number of DEGs") +
  body_theme

# D. Use the unshrunken tumor-versus-adjacent fold changes and BH-adjusted P.
volcano <- res_df
volcano$neg_log10_padj <- -log10(pmax(volcano$padj, .Machine$double.xmin))
volcano$Direction <- factor(
  c("Down" = "Downregulated", "Other genes" = "Other genes",
    "Up" = "Upregulated")[as.character(volcano$regulation)],
  levels = names(deg_colors)
)
volcano <- volcano[is.finite(volcano$log2FoldChange) & is.finite(volcano$neg_log10_padj), ]
if (!nrow(volcano)) stop("No finite adjusted P values and fold changes for panel D.")
write_source(volcano, "Figure2_volcano_points")
genes_to_label <- c("KRT80", "CDH3", "CLDN1", "ATP1A2", "SYNM")
label_data <- volcano[volcano$gene %in% genes_to_label & volcano$regulation != "Other genes", ]
label_data <- label_data[match(intersect(genes_to_label, label_data$gene), label_data$gene), ]
# Spread the five labels in the headroom above the points, preserving
# their horizontal order within each direction to avoid crossing leaders.
label_data$label_x <- numeric(nrow(label_data))
peak <- max(volcano$neg_log10_padj)
label_data$label_y <- rep(peak * 1.09, nrow(label_data))
for (side in c(-1, 1)) {
  idx <- which(sign(label_data$log2FoldChange) == side)
  if (!length(idx)) next
  idx <- idx[order(label_data$log2FoldChange[idx])]
  limit <- max(4, abs(volcano$log2FoldChange[sign(volcano$log2FoldChange) == side]))
  slots <- if (length(idx) == 1L) 0.6 else seq(0.33, 0.89, length.out = length(idx))
  label_data$label_x[idx] <- sort(side * slots * limit)
}
write_source(label_data, "Figure2_volcano_labels")

panel_d <- ggplot(volcano, aes(log2FoldChange, neg_log10_padj, color = Direction)) +
  geom_point(shape = 16, size = 0.48, stroke = 0, alpha = 0.68) +
  geom_vline(xintercept = c(-DEG_LFC, DEG_LFC), linetype = "dashed",
             linewidth = 0.16, color = "#646971") +
  geom_hline(yintercept = -log10(DEG_ALPHA), linetype = "dashed",
             linewidth = 0.16, color = "#646971") +
  geom_segment(data = label_data, aes(xend = label_x, yend = label_y),
               linewidth = 0.14, color = "#444444", show.legend = FALSE) +
  geom_point(data = label_data, size = 1.1, show.legend = FALSE) +
  geom_label(
    data = label_data, aes(x = label_x, y = label_y, label = gene), family = BASE_FONT, fontface = "italic",
    size = 7/ggplot2::.pt, color = "black", fill = "white",
    linewidth = 0, label.padding = grid::unit(0.4, "mm"), show.legend = FALSE
  ) +
  scale_color_manual(values = deg_colors, drop = FALSE, name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0.075, 0.10))) +
  scale_y_continuous(expand = expansion(mult = c(0.01, 0.055))) +
  labs(x = expression(bold(log)[2]*bold("(Fold change)")),
       y = expression(-bold(log)[10]*"(" * bold("BH-adjusted")~italic(P)~bold("value") * ")")) +
  guides(color = guide_legend(nrow = 1, override.aes = list(size = 1.5, alpha = 1))) +
  body_theme

# Physical composition using grid viewports. A-D labels align to the
# upper-left of their subpanels. The gutters are exactly 4 mm.
panel_at <- function(plot_grob, letter, x_mm, top_mm, width_mm, height_mm) {
  panel_body <- grid::grobTree(
    plot_grob,
    vp = grid::viewport(x = grid::unit(0, "npc"), y = grid::unit(0, "npc"),
                        width = grid::unit(1, "npc"),
                        height = grid::unit(1, "npc") - grid::unit(5.2, "mm"),
                        just = c("left", "bottom"))
  )
  tag <- grid::textGrob(
    letter, x = grid::unit(1.1, "mm"),
    y = grid::unit(1, "npc") - grid::unit(0.7, "mm"), just = c("left", "top"),
    gp = grid::gpar(fontfamily = BASE_FONT, fontface = "bold", fontsize = 10, col = "black")
  )
  grid::grobTree(panel_body, tag, vp = grid::viewport(
    x = grid::unit(x_mm, "mm"), y = grid::unit(1, "npc") - grid::unit(top_mm, "mm"),
    width = grid::unit(width_mm, "mm"), height = grid::unit(height_mm, "mm"),
    just = c("left", "top")
  ))
}

# Construct text metrics inside each actual graphics device. The same drawing
# code renders the lossless RGB PNG and the editable PPTX objects.
draw_figure <- function() {
  width_mm <- FIGURE_WIDTH_IN * 25.4
  height_mm <- FIGURE_HEIGHT_IN * 25.4
  upper_h <- 73
  lower_y <- upper_h + PANEL_GAP_MM
  lower_h <- height_mm - lower_y
  grid::grid.newpage()
  left_w <- 71
  right_x <- left_w + PANEL_GAP_MM
  right_w <- width_mm - right_x
  a <- ggplotGrob(panel_a)
  c_plot <- ggplotGrob(panel_c)
  shared_widths <- grid::unit.pmax(a$widths, c_plot$widths)
  a$widths <- shared_widths
  c_plot$widths <- shared_widths
  grid::grid.draw(panel_at(a, "A", 0, 0, left_w, upper_h))
  grid::grid.draw(panel_at(make_heatmap(FALSE, 14), "B", right_x, 0, right_w, upper_h))
  grid::grid.draw(panel_at(c_plot, "C", 0, lower_y, left_w, lower_h))
  grid::grid.draw(panel_at(ggplotGrob(panel_d), "D", right_x, lower_y, right_w, lower_h))
}

export_png <- function(filename, draw, width = FIGURE_WIDTH_IN, height = FIGURE_HEIGHT_IN) {
  ragg::agg_png(filename, width, height, units = "in", res = OUTPUT_DPI,
                background = "white", bitsize = 8)
  on.exit(grDevices::dev.off(), add = TRUE)
  draw()
}

export_pptx <- function(filename) {
  doc <- officer::read_pptx()
  layouts <- officer::layout_summary(doc)
  blank <- layouts[layouts$layout == "Blank", , drop = FALSE]
  if (!nrow(blank)) stop("Cannot find the blank layout in the PowerPoint template.")
  doc <- officer::add_slide(doc, layout = blank$layout[[1L]], master = blank$master[[1L]])
  doc <- officer::ph_with(
    doc, rvg::dml(code = draw_figure(), bg = "white", editable = TRUE),
    location = officer::ph_location(left = 0, top = 0,
                                    width = FIGURE_WIDTH_IN, height = FIGURE_HEIGHT_IN)
  )
  # Officer uses the template canvas size. Align the canvas to the figure
  # footprint without resizing any editable DrawingML objects.
  draft_pptx <- tempfile(fileext = ".pptx")
  unpacked <- tempfile()
  dir.create(unpacked)
  on.exit(unlink(c(draft_pptx, unpacked), recursive = TRUE), add = TRUE)
  print(doc, target = draft_pptx)
  utils::unzip(draft_pptx, exdir = unpacked)
  presentation_path <- file.path(unpacked, "ppt", "presentation.xml")
  presentation <- xml2::read_xml(presentation_path)
  slide_size <- xml2::xml_find_first(presentation, "//*[local-name()='sldSz']")
  if (inherits(slide_size, "xml_missing")) stop("Cannot locate the PowerPoint slide size.")
  xml2::xml_set_attrs(slide_size, c(
    cx = as.character(round(FIGURE_WIDTH_IN * 914400)),
    cy = as.character(round(FIGURE_HEIGHT_IN * 914400))
  ))
  xml2::write_xml(presentation, presentation_path)
  filename <- file.path(normalizePath(dirname(filename), winslash = "/"), basename(filename))
  zip::zipr(filename, list.files(unpacked, all.files = TRUE, no.. = TRUE), root = unpacked,
            include_directories = FALSE)
}

export_png(file.path(OUTPUT_DIR, "Figure_2_WJGO_600dpi.png"), draw_figure)
export_main_formats <- function() {
  tiff_path <- file.path(OUTPUT_DIR, "Figure_2_WJGO_600dpi.tiff")
  ragg::agg_tiff(tiff_path, FIGURE_WIDTH_IN, FIGURE_HEIGHT_IN, units = "in",
                 res = OUTPUT_DPI, background = "white", compression = "lzw")
  tryCatch(draw_figure(), finally = grDevices::dev.off())

  pdf_path <- file.path(OUTPUT_DIR, "Figure_2_WJGO_vector.pdf")
  grDevices::cairo_pdf(pdf_path, FIGURE_WIDTH_IN, FIGURE_HEIGHT_IN, family = BASE_FONT)
  tryCatch(draw_figure(), finally = grDevices::dev.off())
}
export_main_formats()
# Larger companion panels permit sample IDs to be read at journal size.
export_png(file.path(OUTPUT_DIR, "Figure2_A_PCA_sample_IDs_600dpi.png"), function() {
  grid::grid.newpage()
  grid::grid.draw(panel_at(ggplotGrob(panel_a_annotated), "A", 0, 0,
                          FIGURE_WIDTH_IN * 25.4, 4.8 * 25.4))
}, height = 4.8)
export_png(file.path(OUTPUT_DIR, "Figure2_B_heatmap_sample_IDs_600dpi.png"), function() {
  grid::grid.newpage()
  grid::grid.draw(panel_at(make_heatmap(TRUE, 16), "B", 0, 0,
                          FIGURE_WIDTH_IN * 25.4, FIGURE_WIDTH_IN * 25.4))
}, height = FIGURE_WIDTH_IN)

writeLines(c(
  "Figure 2 Paired transcriptomic analysis of colorectal tumors and matched adjacent non-tumor tissues.",
  sprintf("A, Principal component analysis of variance-stabilized counts from 30 patients (60 samples). Blue circles represent adjacent non-tumor tissues and orange triangles represent tumors. PC1 and PC2 explained %.2f%% and %.2f%% of the variance, respectively.", pca_variance[1], pca_variance[2]),
  paste("B, Pairwise Pearson correlations (r) between samples based on variance-stabilized counts. Darker blue indicates a higher correlation. Rows and columns follow complete-linkage clustering using Euclidean distances between correlation profiles. Blue and orange annotation bars indicate adjacent and tumor tissues, respectively.",
        if ("RIN" %in% names(sample_info)) "The additional track shows the RNA integrity number (RIN)." else ""),
  sprintf("C, Paired DESeq2 analysis accounting for patient identity identified %s differentially expressed genes (DEGs). Of these, %s were downregulated and %s were upregulated in tumors relative to matched adjacent tissues.", scales::comma(calculated_down + calculated_up), scales::comma(calculated_down), scales::comma(calculated_up)),
  sprintf("D, Each point represents a gene with a finite log2 fold change and an available Benjamini-Hochberg (BH)-adjusted Wald P value. Dashed lines mark the thresholds. DEGs met both criteria (absolute log2 fold change > %g and adjusted P < %g). In C and D, blue indicates downregulation and orange indicates upregulation. Gray points in D failed one or both criteria. Leader lines identify selected genes.", DEG_LFC, DEG_ALPHA),
  "PC, principal component."
), file.path(OUTPUT_DIR, "Figure2_legend.txt"), useBytes = TRUE)

capture.output(sessionInfo(), file = file.path(OUTPUT_DIR, "Figure2_sessionInfo.txt"))
export_pptx(file.path(OUTPUT_DIR, "Figure_2_WJGO_editable.pptx"))
message("Figure 2 outputs: ", normalizePath(OUTPUT_DIR, winslash = "/"))
