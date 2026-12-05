#!/usr/bin/env Rscript

# Figure 7 | Cross-method prioritization of tumor WGCNA hub candidates
# Run in RStudio with Source, or provide the following optional arguments:
#   Rscript Figure7_WJGO.R [S11 workbook] [output directory] [manuscript|reference]
# manuscript (default): display the fixed cutoffs on the mean-metric axes.
# reference: display the 75th percentiles of the plotted means, as in the TIFF.
# Both modes apply the strict hub criteria to each network separately.

entry <- if (sys.nframe() > 0L) sys.frame(1)$ofile else NULL
if (is.null(entry)) {
  file_argument <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(file_argument)) entry <- sub("^--file=", "", file_argument[[1L]])
}
package_dir <- if (length(entry) && file.exists(entry)) {
  dirname(normalizePath(entry, winslash = "/", mustWork = TRUE))
} else {
  getwd()
}

workbook_name <- "Supplementary_Table_S11_WGCNA_results_checked.xlsx"
bundled_input <- file.path("input", workbook_name)
input_file <- file.path(package_dir, bundled_input)
output_dir <- file.path(package_dir, "figure")
guide_mode <- "manuscript"

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 3L) stop("Usage: Rscript Figure7_WJGO.R [S11 workbook] [output directory] [manuscript|reference]")
if (length(args) >= 1L) input_file <- args[[1L]]
if (length(args) >= 2L) output_dir <- args[[2L]]
if (length(args) >= 3L) guide_mode <- args[[3L]]
if (!file.exists(input_file) || dir.exists(input_file)) {
  stop("Cannot find the S11 workbook: ", input_file,
       "\nExtract the complete submission ZIP, or pass the workbook path as the first argument.",
       call. = FALSE)
}
input_file <- normalizePath(input_file, winslash = "/", mustWork = TRUE)
message("S11 workbook: ", input_file)
if (!guide_mode %in% c("reference", "manuscript")) {
  stop('Choose guide_mode = "reference" or "manuscript".', call. = FALSE)
}

required_packages <- c("ggplot2", "readxl", "ragg", "systemfonts", "officer", "rvg", "xml2", "zip")
available <- vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
if (!all(available)) {
  stop("Install the missing R packages: ", paste(required_packages[!available], collapse = ", "),
       call. = FALSE)
}
library(ggplot2)
library(grid)
BASE_FONT <- "Tahoma"
font_table <- systemfonts::system_fonts()
tahoma <- font_table$style[tolower(font_table$family) == "tahoma"]
if (!any(grepl("regular", tahoma, ignore.case = TRUE)) ||
    !any(grepl("bold", tahoma, ignore.case = TRUE))) stop("Install Tahoma regular and bold.")

# Use the shared-gene worksheet with column headings in Excel row 4.
shared <- as.data.frame(readxl::read_excel(input_file, sheet = "Shared_61_genes", skip = 3))
correlation_columns <- c("Var_MM", "MAD_MM", "Var_GS", "MAD_GS")
fdr_columns <- c("Var_MM_FDR", "MAD_MM_FDR", "Var_GS_FDR", "MAD_GS_FDR")
required_columns <- c("Gene", correlation_columns, fdr_columns, "Paired_log2FC")
missing_columns <- setdiff(required_columns, names(shared))
if (length(missing_columns)) {
  stop("Missing columns in Shared_61_genes: ", paste(missing_columns, collapse = ", "),
       call. = FALSE)
}
shared$Gene <- trimws(as.character(shared$Gene))
if (nrow(shared) != 61L || anyNA(shared$Gene) || any(!nzchar(shared$Gene)) ||
    anyDuplicated(shared$Gene)) {
  stop("Shared_61_genes must have one row for each of the 61 shared genes.", call. = FALSE)
}

for (column in c(correlation_columns, fdr_columns, "Paired_log2FC")) {
  shared[[column]] <- suppressWarnings(as.numeric(shared[[column]]))
}
valid_correlations <- vapply(shared[correlation_columns], function(x) {
  all(is.finite(x) & abs(x) <= 1)
}, logical(1))
valid_fdr <- vapply(shared[fdr_columns], function(x) {
  all(is.finite(x) & x >= 0 & x <= 1)
}, logical(1))
if (!all(c(valid_correlations, valid_fdr))) {
  stop("Invalid or missing values in: ",
       paste(names(which(!c(valid_correlations, valid_fdr))), collapse = ", "), call. = FALSE)
}

mm_cutoff <- 0.80
gs_cutoff <- 0.50
fdr_cutoff <- 0.05
shared$Mean_abs_MM <- (abs(shared$Var_MM) + abs(shared$MAD_MM)) / 2
shared$Mean_abs_GS <- (abs(shared$Var_GS) + abs(shared$MAD_GS)) / 2
shared$Strict_hub <- with(shared, {
  abs(Var_MM) >= mm_cutoff & abs(MAD_MM) >= mm_cutoff &
    abs(Var_GS) >= gs_cutoff & abs(MAD_GS) >= gs_cutoff &
    Var_MM_FDR < fdr_cutoff & MAD_MM_FDR < fdr_cutoff &
    Var_GS_FDR < fdr_cutoff & MAD_GS_FDR < fdr_cutoff &
    sign(Var_GS) == sign(MAD_GS)
})

bar_order <- c("SPC25", "PRR11", "CDC6", "RRM2", "RACGAP1", "UBE2T")
if (!setequal(shared$Gene[shared$Strict_hub], bar_order)) {
  stop("The input does not reproduce the six strict hub candidates in Figure 7.",
       call. = FALSE)
}
hubs <- shared[match(bar_order, shared$Gene), ]
if (!all(is.finite(hubs$Paired_log2FC))) {
  stop("Paired log2 fold changes are missing for one or more strict hub candidates.",
       call. = FALSE)
}

if (guide_mode == "reference") {
  mm_guide <- as.numeric(quantile(shared$Mean_abs_MM, probs = 0.75, type = 7))
  gs_guide <- as.numeric(quantile(shared$Mean_abs_GS, probs = 0.75, type = 7))
} else {
  mm_guide <- mm_cutoff
  gs_guide <- gs_cutoff
}


# Geometry is shared between the journal PNG and the editable PowerPoint.
FIGURE_DPI <- 600
width <- 167.64
height <- 76.20
gap <- 4
panel_a_width <- 99
layout <- data.frame(tag = c("A", "B"), x = c(0, panel_a_width + gap),
  y = c(0, 0), w = c(panel_a_width, width - panel_a_width - gap), h = c(height, height))
blue <- "#2166A5"
orange <- "#D97913"
point_colours <- c("Other shared gene" = "#D2D6DB", "Candidate hub gene" = orange)
shared$Group <- factor(ifelse(shared$Strict_hub, "Candidate hub gene", "Other shared gene"),
                       levels = names(point_colours))
font_size <- function(pt) pt / ggplot2::.pt

figure_theme <- theme_classic(base_size = 7, base_family = BASE_FONT) +
  theme(
    axis.text = element_text(size = 6.5, colour = "black"),
    axis.title = element_text(size = 7, face = "bold", colour = "black"),
    axis.title.x = element_text(margin = margin(t = 1, unit = "mm")),
    axis.title.y = element_text(margin = margin(r = 1, unit = "mm")),
    axis.line = element_line(linewidth = 0.13, colour = "black"),
    axis.ticks = element_line(linewidth = 0.13, colour = "black"),
    axis.ticks.length = unit(1, "mm"),
    legend.position = "bottom",
    legend.text = element_text(size = 7),
    legend.key.size = unit(3.5, "mm"),
    legend.spacing.x = unit(2, "mm"),
    legend.margin = margin(),
    plot.margin = margin(0.5, 1.2, 0.8, 1, unit = "mm")
  )

# Panel A is a descriptive comparison of the two means. Place labels in
# decreasing GS order so their short leaders fan out without crossing.
labels_a <- hubs[order(hubs$Mean_abs_GS, decreasing = TRUE), ]
labels_a$label_y <- c(0.654, 0.607, 0.56, 0.514, 0.467, 0.42)
panel_a <- ggplot(shared, aes(Mean_abs_MM, Mean_abs_GS)) +
  geom_vline(xintercept = mm_guide, colour = "#707780", linetype = "dashed", linewidth = 0.17) +
  geom_hline(yintercept = gs_guide, colour = "#707780", linetype = "dashed", linewidth = 0.17) +
  geom_segment(data = labels_a, aes(xend = 0.899, yend = label_y),
               colour = "#59636E", linewidth = 0.15) +
  geom_point(data = shared[!shared$Strict_hub, ], aes(fill = Group),
             shape = 21, size = 1.4, stroke = 0.20, colour = "#626971") +
  geom_point(data = shared[shared$Strict_hub, ], aes(fill = Group),
             shape = 21, size = 2, stroke = 0.25, colour = "#74480B") +
  geom_text(data = labels_a, aes(x = 0.906, y = label_y, label = Gene), hjust = 0,
            fontface = "italic", family = BASE_FONT, size = font_size(7)) +
  scale_fill_manual(values = point_colours, name = NULL) +
  guides(fill = guide_legend(override.aes = list(size = 1.8))) +
  scale_x_continuous(breaks = seq(0.4, 1, 0.1), labels = function(x) sprintf("%.1f", x)) +
  scale_y_continuous(breaks = seq(0.1, 0.6, 0.1), labels = function(x) sprintf("%.1f", x)) +
  coord_cartesian(xlim = c(0.38, 1), ylim = c(0.09, 0.686), expand = FALSE) +
  labs(x = "Mean absolute module membership", y = "Mean absolute gene significance") +
  figure_theme

# Panel B uses paired DESeq2 fold changes rather than network correlations.
hubs$Gene <- factor(hubs$Gene, levels = rev(bar_order))
hubs$Fold_change_label <- sprintf("%.2f", hubs$Paired_log2FC)
hubs$Direction <- ifelse(hubs$Paired_log2FC < 0, "Lower", "Higher")
fold_limits <- range(c(0, hubs$Paired_log2FC))
offset <- max(diff(fold_limits) * 0.035, 0.045)
hubs$Label_x <- hubs$Paired_log2FC + ifelse(hubs$Paired_log2FC < 0, -offset, offset)
panel_b <- ggplot(hubs, aes(Paired_log2FC, Gene)) +
  geom_vline(xintercept = 0, colour = "black", linewidth = 0.13) +
  geom_col(aes(fill = Direction), width = 0.61, orientation = "y") +
  geom_text(aes(label = Fold_change_label, x = Label_x, hjust = ifelse(Paired_log2FC < 0, 1, 0)),
            family = BASE_FONT, size = font_size(7)) +
  scale_fill_manual(values = c(Lower = blue, Higher = orange), guide = "none") +
  scale_x_continuous(breaks = pretty(fold_limits, n = 4)) +
  coord_cartesian(xlim = c(fold_limits[1] - if (fold_limits[1] < 0) 0.5 else 0,
                          fold_limits[2] + 0.48), ylim = c(0.4, 6.6), expand = FALSE) +
  labs(x = expression(bold("Paired")~bold(log)[2]~bold("fold change")), y = NULL) +
  figure_theme +
  theme(axis.text.y = element_text(size = 7, face = "italic"),
        axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        legend.position = "none")

draw_panel <- function(tag) {
  is_a <- tag == "A"
  title <- if (is_a) "Cross-method hub candidates" else "Paired differential expression"
  grid.text(tag, x = unit(0.7, "mm"), y = unit(1, "npc") - unit(0.7, "mm"),
    just = c("left", "top"), gp = gpar(fontfamily = BASE_FONT, fontsize = 10, fontface = "bold"))
  grid.text(title, x = unit(6, "mm"), y = unit(1, "npc") - unit(2.85, "mm"),
    just = "left", gp = gpar(fontfamily = BASE_FONT, fontsize = 7, fontface = "bold"))
  # Reserve a matching bottom margin below B so the two x-axes align.
  panel_plot <- if (is_a) panel_a else panel_b
  plot_bottom <- if (is_a) 0 else 5.1
  print(panel_plot, newpage = FALSE,
    vp = viewport(x = 0, y = unit(1, "npc") - unit(6, "mm"),
      width = unit(1, "npc"), height = unit(height - 6 - plot_bottom, "mm"),
      just = c("left", "top")))
}

draw_figure <- function() {
  grid.newpage()
  for (i in seq_len(nrow(layout))) {
    pos <- layout[i, ]
    pushViewport(viewport(x = unit(pos$x, "mm"), y = unit(1, "npc") - unit(pos$y, "mm"),
      width = unit(pos$w, "mm"), height = unit(pos$h, "mm"), just = c("left", "top")))
    draw_panel(pos$tag)
    popViewport()
  }
}

legend <- paste(
  "Figure 7. Exploratory cross-method prioritization of tumor co-expression hub candidates.",
  "(A) Mean absolute module membership (MM) and gene significance (GS) for the 61 genes shared by the median absolute deviation (MAD)- and variance-based tumor modules.",
  "GS is the correlation between gene expression and log-transformed carcinoembryonic antigen.",
  if (guide_mode == "manuscript") {
    "Dashed lines mark reference values of 0.80 for mean absolute MM and 0.50 for mean absolute GS."
  } else {
    sprintf("Dashed lines mark the upper quartiles of the plotted means (MM = %.3f, GS = %.3f).", mm_guide, gs_guide)
  },
  "Orange points identify six candidates that met all criteria in each full-cohort network (|MM| \u2265 0.80, |GS| \u2265 0.50, and false discovery rate-adjusted P < 0.05 for both measures) and had concordant GS signs across networks.",
  "Gray points represent the other shared genes.",
  "(B) Paired DESeq2 log\u2082 fold changes for the six candidates in tumor tissue relative to matched adjacent non-tumor tissue."
)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
OUTPUT_DIR <- normalizePath(output_dir, winslash = "/", mustWork = TRUE)
stem <- if (guide_mode == "manuscript") "Figure7_WJGO" else "Figure7_WJGO_reference"
writeLines(enc2utf8(legend), file.path(OUTPUT_DIR, paste0(stem, "_legend.txt")), useBytes = TRUE)
write.csv(shared, file.path(OUTPUT_DIR, "Figure7A_shared_gene_source_data.csv"), row.names = FALSE)
write.csv(hubs, file.path(OUTPUT_DIR, "Figure7B_candidate_gene_source_data.csv"), row.names = FALSE)
write.csv(data.frame(Guide_mode = guide_mode, MM_guide = mm_guide, GS_guide = gs_guide,
                     Input = if (length(args)) basename(input_file) else bundled_input),
          file.path(OUTPUT_DIR, paste0(stem, "_settings.csv")), row.names = FALSE)

render <- function(device, draw) {
  device()
  on.exit(grDevices::dev.off())
  draw()
}
save_formats <- function(stem, w, h, draw) {
  path <- file.path(OUTPUT_DIR, stem)
  render(function() ragg::agg_png(paste0(path, "_600dpi.png"), w, h,
    units = "mm", res = FIGURE_DPI, background = "white"), draw)
  render(function() ragg::agg_tiff(paste0(path, "_600dpi.tiff"), w, h,
    units = "mm", res = FIGURE_DPI, compression = "lzw", background = "white"), draw)
  if (capabilities("cairo")) {
    render(function() grDevices::cairo_pdf(paste0(path, "_vector.pdf"), w / 25.4, h / 25.4,
      family = BASE_FONT, bg = "white"), draw)
  }
}
save_formats(stem, width, height, draw_figure)

export_pptx <- function() {
  doc <- officer::read_pptx()
  layouts <- officer::layout_summary(doc)
  blank <- layouts[layouts$layout == "Blank", ]
  doc <- officer::add_slide(doc, layout = blank$layout[1], master = blank$master[1])
  for (i in seq_len(nrow(layout))) {
    pos <- layout[i, ]
    loc <- officer::ph_location(left = pos$x / 25.4, top = pos$y / 25.4,
      width = pos$w / 25.4, height = pos$h / 25.4, newlabel = paste("Figure 7", pos$tag))
    doc <- officer::ph_with(doc, rvg::dml(code = draw_panel(pos$tag),
      editable = TRUE, bg = "white"), location = loc)
  }
  doc <- officer::set_notes(doc, value = legend, location = officer::notes_location_type(type = "body"))
  tmp <- tempfile()
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE))
  draft <- file.path(tmp, "draft.pptx")
  print(doc, target = draft)
  folder <- file.path(tmp, "pptx")
  utils::unzip(draft, exdir = folder)
  path <- file.path(folder, "ppt", "presentation.xml")
  xml <- xml2::read_xml(path)
  size <- xml2::xml_find_first(xml, "//*[local-name()='sldSz']")
  xml2::xml_set_attrs(size, c(cx = sprintf("%.0f", width * 36000),
    cy = sprintf("%.0f", height * 36000), type = "custom"))
  xml2::write_xml(xml, path)
  zip::zipr(file.path(OUTPUT_DIR, paste0(stem, "_editable.pptx")),
    list.files(folder, all.files = TRUE, no.. = TRUE), root = folder, include_directories = FALSE)
}
export_pptx()

capture.output(sessionInfo(), file = file.path(OUTPUT_DIR, "Figure7_sessionInfo.txt"))
write.csv(data.frame(Package = required_packages,
                     Version = vapply(required_packages, function(p) as.character(packageVersion(p)), character(1))),
          file.path(OUTPUT_DIR, "Figure7_package_versions.csv"), row.names = FALSE)
message("Figure 7 saved in ", OUTPUT_DIR, " (", guide_mode, " guides).")
message("Shared genes: ", nrow(shared), ". Candidate hubs: ", nrow(hubs), ".")
if (interactive()) draw_figure()
