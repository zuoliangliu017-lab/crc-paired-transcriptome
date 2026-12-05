#!/usr/bin/env Rscript
# Figure 8 | Exploratory cross-cohort overall-survival estimates
# Rscript Figure8_WJGO.R [output directory]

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
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Usage: Rscript Figure8_WJGO.R [output directory]")
output_dir <- if (length(args)) args[[1L]] else file.path(package_dir, "figure")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
OUTPUT_DIR <- normalizePath(output_dir, winslash = "/", mustWork = TRUE)

packages <- c("metafor", "ragg", "systemfonts", "officer", "rvg", "xml2", "zip")
available <- vapply(packages, requireNamespace, logical(1), quietly = TRUE)
if (!all(available)) {
  stop("Install missing R packages: ", paste(packages[!available], collapse = ", "), call. = FALSE)
}
library(grid)
BASE_FONT <- "Tahoma"
style <- systemfonts::system_fonts()
tahoma <- style$style[tolower(style$family) == "tahoma"]
if (!any(grepl("regular", tahoma, ignore.case = TRUE)) ||
    !any(grepl("bold", tahoma, ignore.case = TRUE))) stop("Install Tahoma regular and bold.")

# Cohort-specific, multivariable Cox outputs, per one SD of expression.
read_cox <- function(filename, cohort) {
  path <- file.path(package_dir, "input", filename)
  if (!file.exists(path)) stop("Missing cohort input: ", path)
  data <- read.csv(path, check.names = FALSE)
  cols <- c("gene", "n", "events", "HR", "lower95", "upper95", "p_value", "FDR")
  if (!all(cols %in% names(data))) stop("Incomplete Cox input: ", path)
  data <- data[cols]
  names(data) <- c("Gene", "N", "Events", "HR", "Lower", "Upper", "P", "BH_17")
  if (anyNA(data) || any(!nzchar(data$Gene)) || anyDuplicated(data$Gene) ||
      nrow(data) != 17L || any(!is.finite(as.matrix(data[-1]))) ||
      any(data$Lower <= 0 | data$Lower >= data$HR | data$Upper <= data$HR |
          data$N <= 0 | data$Events < 0 | data$Events > data$N |
          data$P < 0 | data$P > 1 | data$BH_17 < 0 | data$BH_17 > 1)) {
    stop("Expected 17 valid Cox rows with positive HRs and ordered CI limits: ", path)
  }
  data$Cohort <- cohort
  data
}
tcga <- read_cox("TCGA_COAD_multivariable_Cox_results.csv", "TCGA-COAD/READ")
gse <- read_cox("GSE39582_multivariable_Cox_OS_results.csv", "GSE39582")
if (!setequal(tcga$Gene, gse$Gene)) stop("The two Cox files must have the same 17 genes.")

genes <- c("UTP18", "CDC20", "UTP15", "WDR43")
if (!all(genes %in% tcga$Gene)) stop("Missing a gene required for Figure 8.")
cohort_data <- rbind(tcga, gse)
cohort_data$Log_HR <- log(cohort_data$HR)
# The archived meta-analysis recovered Wald SEs from the unrounded CI
# endpoints using 1.96. Use the same convention to reproduce its estimates.
cohort_data$SE <- (log(cohort_data$Upper) - log(cohort_data$Lower)) / (2 * 1.96)

pool_gene <- function(gene) {
  data <- cohort_data[cohort_data$Gene == gene, ]
  model <- metafor::rma(yi = data$Log_HR, sei = data$SE, method = "REML", test = "z")
  data.frame(Gene = gene, Cohort = "Pooled estimate", N = NA, Events = NA,
    HR = exp(as.numeric(model$b)), Lower = exp(model$ci.lb), Upper = exp(model$ci.ub),
    P = model$pval, BH_17 = NA_real_, Log_HR = as.numeric(model$b), SE = model$se,
    Q = model$QE, Q_P = model$QEp, I2_percent = model$I2, Tau2 = model$tau2)
}
pooled <- do.call(rbind, lapply(tcga$Gene, pool_gene))
pooled$BH_17 <- p.adjust(pooled$P, method = "BH")
pooled$BH_4 <- NA_real_
in_figure <- match(genes, pooled$Gene)
pooled$BH_4[in_figure] <- p.adjust(pooled$P[in_figure], method = "BH")
pool4 <- pooled[in_figure, ]

for (name in c("Q", "Q_P", "I2_percent", "Tau2", "BH_4")) cohort_data[[name]] <- NA_real_
results <- rbind(cohort_data, pooled)
cohorts <- c("TCGA-COAD/READ", "GSE39582", "Pooled estimate")
results <- results[order(match(results$Gene, tcga$Gene), match(results$Cohort, cohorts)), ]
forest <- results[results$Gene %in% genes, ]
forest <- forest[order(match(forest$Gene, genes), match(forest$Cohort, cohorts)), ]
forest$HR_CI <- sprintf("%.3f (%.3f\u2013%.3f)", forest$HR, forest$Lower, forest$Upper)
write.csv(forest, file.path(OUTPUT_DIR, "Figure8_plotting_data.csv"), row.names = FALSE, na = "")
write.csv(results, file.path(OUTPUT_DIR, "Figure8_survival_results_all_17_genes.csv"),
          row.names = FALSE, na = "")
write.csv(pooled, file.path(OUTPUT_DIR, "Figure8_REML_meta_analysis_all_17_genes.csv"),
          row.names = FALSE, na = "")

legend <- paste(
  "Figure 8. Exploratory overall-survival estimates for four protein-protein interaction (PPI) candidates.",
  "Adjusted hazard ratios (HRs) and 95% confidence intervals (CIs) were estimated per one-standard-deviation increase in gene expression in The Cancer Genome Atlas colon and rectal adenocarcinoma cohorts (TCGA-COAD/READ) and GSE39582.",
  "Orange circles and blue squares show cohort-specific estimates with horizontal 95% CIs. Black diamonds show gene-specific random-effects estimates from restricted maximum likelihood. Diamond tips represent the 95% CI limits. The dashed line marks an HR of 1.",
  "The four genes were selected post hoc from the preliminary survival results. In the final analyses, none of the pooled associations met the 0.05 false discovery rate (FDR) threshold after adjustment across the four displayed genes or all 17 screened genes."
)
writeLines(enc2utf8(legend), file.path(OUTPUT_DIR, "Figure8_legend.txt"), useBytes = TRUE)

# Figure grid in millimetres.
width <- 167.64
height <- 101.60
FIGURE_DPI <- 600
SUBMISSION_DPI <- 500
mm <- function(value) unit(value, "mm")
from_top <- function(y) unit(1, "npc") - mm(y)
txt <- function(label, x, y, size = 7, face = "plain", just = "left", colour = "black") {
  grid.text(label, mm(x), from_top(y), just = just,
    gp = gpar(fontfamily = BASE_FONT, fontsize = size, fontface = face, col = colour))
}
line <- function(x, y, end_x, end_y, colour = "black", lwd = 0.36, lty = 1) {
  grid.segments(mm(x), from_top(y), mm(end_x), from_top(end_y),
    gp = gpar(col = colour, lwd = lwd, lty = lty, lineend = "butt"))
}
limits <- c(0.70, 1.34)
if (min(forest$Lower) < limits[1] || max(forest$Upper) > limits[2]) {
  stop("An interval falls outside the Figure 8 x-axis limits.")
}
scale_x <- function(hr) 55 + 71 * (log(hr) - log(limits[1])) / diff(log(limits))
group_y <- c(14, 33.5, 53, 72.5)
forest$y <- rep(group_y, each = 3) + rep(c(0, 5.3, 10.6), times = 4)
styles <- c("TCGA-COAD/READ" = "#D97913", "GSE39582" = "#2166A5", "Pooled estimate" = "#20242A")

draw_figure <- function() {
  grid.newpage()
  txt("Gene", 2.5, 4.4, 7.5, "bold")
  txt("Cohort", 23, 4.4, 7.5, "bold")
  txt("Adjusted HR (95% CI)", 130.3, 4.4, 7.5, "bold")
  line(2.5, 8, 165, 8, "#5A646E", lwd = 0.47)
  for (y in group_y[-1L] - 4.25) line(2.5, y, 165, y, "#C7CED4")
  line(scale_x(1), 8.7, scale_x(1), 87.5, "#575F68", lwd = 0.48, lty = 2)
  txt(genes, 2.5, group_y + 5.3, 8, "bold.italic")
  for (i in seq_len(nrow(forest))) {
    row <- forest[i, ]
    is_pool <- row$Cohort == "Pooled estimate"
    face <- if (is_pool) "bold" else "plain"
    colour <- styles[[row$Cohort]]
    x <- scale_x(row$HR)
    lb <- scale_x(row$Lower)
    ub <- scale_x(row$Upper)
    y <- row$y
    txt(row$Cohort, 23, y, 7, face)
    txt(row$HR_CI, 130.3, y, 7, face)
    if (is_pool) {
      grid.polygon(mm(c(lb, x, ub, x)), from_top(c(y, y - 1.15, y, y + 1.15)),
                   gp = gpar(fill = colour, col = colour, lwd = 0.40))
    } else {
      line(lb, y, ub, y, colour, lwd = 0.80)
      if (row$Cohort == "TCGA-COAD/READ") {
        grid.circle(mm(x), from_top(y), mm(0.93), gp = gpar(fill = colour, col = NA))
      } else {
        grid.rect(mm(x), from_top(y), mm(1.75), mm(1.75), gp = gpar(fill = colour, col = NA))
      }
    }
  }
  ticks <- seq(0.7, 1.3, by = 0.1)
  line(scale_x(limits[1]), 87.5, scale_x(limits[2]), 87.5)
  line(scale_x(ticks), 87.5, scale_x(ticks), 88.5)
  txt(sprintf("%.1f", ticks), scale_x(ticks), 90.9, 7, just = "centre")
  txt("Adjusted hazard ratio per 1-SD increase in gene expression",
      mean(scale_x(limits)), 96.4, 7, "bold", "centre")
}

render <- function(device) {
  device()
  on.exit(grDevices::dev.off())
  draw_figure()
}
render(function() ragg::agg_png(file.path(OUTPUT_DIR, "Figure8_WJGO_600dpi.png"), width, height,
  units = "mm", res = FIGURE_DPI, background = "white"))
render(function() ragg::agg_png(file.path(OUTPUT_DIR, "Figure8_WJGO_500dpi.png"), width, height,
  units = "mm", res = SUBMISSION_DPI, background = "white"))
render(function() ragg::agg_tiff(file.path(OUTPUT_DIR, "Figure8_WJGO_600dpi.tiff"), width, height,
  units = "mm", res = FIGURE_DPI, compression = "lzw", background = "white"))
if (capabilities("cairo")) {
  render(function() grDevices::cairo_pdf(file.path(OUTPUT_DIR, "Figure8_WJGO_vector.pdf"),
    width / 25.4, height / 25.4, family = BASE_FONT, bg = "white"))
}

export_pptx <- function() {
  doc <- officer::read_pptx()
  layouts <- officer::layout_summary(doc)
  blank <- layouts[layouts$layout == "Blank", ]
  doc <- officer::add_slide(doc, layout = blank$layout[1], master = blank$master[1])
  loc <- officer::ph_location(left = 0, top = 0,
    width = width / 25.4, height = height / 25.4, newlabel = "Figure 8")
  doc <- officer::ph_with(doc, rvg::dml(code = draw_figure(), editable = TRUE, bg = "white"),
                           location = loc)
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
  zip::zipr(file.path(OUTPUT_DIR, "Figure8_WJGO_editable.pptx"),
    list.files(folder, all.files = TRUE, no.. = TRUE), root = folder, include_directories = FALSE)
}
export_pptx()

capture.output(sessionInfo(), file = file.path(OUTPUT_DIR, "Figure8_sessionInfo.txt"))
write.csv(data.frame(Package = packages,
  Version = vapply(packages, function(name) as.character(packageVersion(name)), character(1))),
  file.path(OUTPUT_DIR, "Figure8_package_versions.csv"), row.names = FALSE)
print(pool4[c("Gene", "HR", "Lower", "Upper", "P", "BH_4", "BH_17", "I2_percent", "Tau2")],
      row.names = FALSE)
message("Figure 8 saved in ", OUTPUT_DIR)
if (interactive()) draw_figure()
