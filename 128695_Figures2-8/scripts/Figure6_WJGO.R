# Figure 6 | WGCNA module-trait associations and module overlap
# WJGO output: 600 dpi RGB PNG, TIFF, vector PDF, editable PPTX and source tables.
# The three environment variables below can override the default local paths.
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
}
options(stringsAsFactors = FALSE)
ROOT_DIR <- Sys.getenv("FIGURE6_ROOT", "inputs/Figure6")
OUTPUT_DIR <- Sys.getenv("FIGURE6_OUTPUT_DIR", "results/Figure6")
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
OUTPUT_DIR <- normalizePath(OUTPUT_DIR, winslash = "/", mustWork = TRUE)

packages <- c("ragg", "systemfonts", "officer", "rvg", "xml2", "zip")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing R packages: ", paste(missing, collapse = ", "))
library(grid)
BASE_FONT <- "Tahoma"
font_table <- systemfonts::system_fonts()
style <- font_table$style[tolower(font_table$family) == "tahoma"]
if (!any(grepl("regular", style, ignore.case = TRUE)) ||
    !any(grepl("bold", style, ignore.case = TRUE))) stop("Install Tahoma regular and bold.")
FIGURE_DPI <- 600
blue <- "#2166A5"
orange <- "#D97913"

pick <- function(...) {
  files <- file.path(ROOT_DIR, c(...))
  existing <- files[file.exists(files)]
  if (!length(existing)) stop("Input file missing: ", paste(files, collapse = ", "))
  existing[[1L]]
}
tumor_file <- pick("Figure18A_tumour_selected_traits_key_modules_data.csv",
                   "Figure18A_tumour_module_trait_plotting_data.csv")
adjacent_file <- pick("Figure18B_adjacent_selected_traits_key_modules_data.csv",
                      "Figure18B_adjacent_module_trait_plotting_data.csv")
correlation_file <- pick("Figure19A_candidate_module_logCEA_correlation_data.csv")
overlap_file <- pick("Figure19B_candidate_module_overlap_summary.csv")
read_csv <- function(path) read.csv(path, check.names = FALSE, fileEncoding = "UTF-8-BOM")
column_key <- function(x) gsub("[^a-z0-9]", "", tolower(x))
column <- function(data, aliases, optional = FALSE) {
  matches <- match(column_key(aliases), column_key(names(data)), nomatch = 0L)
  matches <- matches[matches > 0L]
  if (length(matches)) return(data[[matches[[1L]]]])
  if (optional) return(rep(NA, nrow(data)))
  stop("Missing column. Expected one of: ", paste(aliases, collapse = ", "))
}
number <- function(x) suppressWarnings(as.numeric(as.character(x)))
trait_labels <- c(age = "Age", bmi = "BMI", ca199 = "CA19-9", cea = "CEA",
                  negativelymphnodes = "Neg.\nLNs", retrievedlymphnodes = "Retrieved\nLNs",
                  tnmstage = "TNM\nstage")

read_heatmap <- function(path, tissue) {
  source <- read_csv(path)
  module <- trimws(column(source, c("Module", "Module_name", "Module_colour", "Module_color")))
  raw_trait <- trimws(column(source, c("Trait", "Clinical_trait", "Variable")))
  # Preserve the clinical variable in the CSV. In particular, "Negative"
  # lymph nodes must not be relabelled as "Positive".
  key <- column_key(sub("\\s*\\([^)]*\\)\\s*$", "", raw_trait))
  r <- number(column(source, c("Pearson_r", "Correlation", "r")))
  p <- number(column(source, c("Nominal_P", "P_value", "Pvalue", "p")))
  fdr <- number(column(source, c("FDR", "padj", "qvalue"), optional = TRUE))
  data <- data.frame(Tissue = tissue, Module = module, Trait = raw_trait, Key = key,
    Pearson_r = r, Nominal_P = p, FDR = fdr)
  data <- data[data$Key %in% names(trait_labels) & !is.na(data$Module) & nzchar(data$Module), ]
  if (!all(names(trait_labels) %in% data$Key)) stop("Missing a required clinical trait in ", path)
  if (anyDuplicated(data[c("Module", "Key")])) stop("Duplicate module-trait rows in ", path)
  if (any(abs(data$Pearson_r) > 1, na.rm = TRUE) ||
      any(data$Nominal_P < 0 | data$Nominal_P > 1, na.rm = TRUE)) stop("Invalid r or P in ", path)
  data
}
tumor <- read_heatmap(tumor_file, "Tumor")
adjacent <- read_heatmap(adjacent_file, "Adjacent non-tumor")

module_count <- length(unique(adjacent$Module))
if (module_count < 1L) stop("No adjacent modules to display.")
rank_modules <- function(data) {
  p <- tapply(data$Nominal_P, data$Module, function(x) min(c(Inf, x), na.rm = TRUE))
  r <- tapply(abs(data$Pearson_r), data$Module, function(x) max(c(0, x), na.rm = TRUE))
  names(p)[order(p, -r, names(p))]
}
prepare_heatmap <- function(data) {
  modules <- head(rank_modules(data), module_count)
  data <- data[data$Module %in% modules, ]
  data <- data[order(match(data$Module, modules), match(data$Key, names(trait_labels))), ]
  # Each letter denotes the most stringent nominal threshold met.
  p <- data$Nominal_P
  data$Significance <- ifelse(is.na(p), "", ifelse(p < 0.001, "c",
    ifelse(p < 0.01, "b", ifelse(p < 0.05, "a", ""))))
  data
}
tumor_plot <- prepare_heatmap(tumor)
adjacent_plot <- prepare_heatmap(adjacent)

cor_source <- read_csv(correlation_file)
method <- column(cor_source, c("Method", "Network", "Analysis_method"))
method <- ifelse(grepl("variance", method, ignore.case = TRUE), "Variance",
  ifelse(grepl("mad", method, ignore.case = TRUE), "MAD", method))
correlations <- data.frame(Method = method,
  Module = column(cor_source, c("Candidate_module", "Module"), optional = TRUE),
  Pearson_r = number(column(cor_source, c("Pearson_r", "Correlation", "r"))),
  Nominal_P = number(column(cor_source, c("P_value", "Pvalue", "Nominal_P", "p"))),
  FDR = number(column(cor_source, c("FDR", "padj", "qvalue"), optional = TRUE)))
correlations <- correlations[correlations$Method %in% c("Variance", "MAD"), ]
if (nrow(correlations) != 2L || !setequal(correlations$Method, c("Variance", "MAD")) ||
    any(!is.finite(correlations$Pearson_r) | abs(correlations$Pearson_r) > 1) ||
    any(!is.finite(correlations$Nominal_P) | correlations$Nominal_P < 0 | correlations$Nominal_P > 1) ||
    any(correlations$FDR < 0 | correlations$FDR > 1, na.rm = TRUE)) {
  stop("Expected one valid tumor module correlation per WGCNA method.")
}
correlations <- correlations[match(c("Variance", "MAD"), correlations$Method), ]

overlap_source <- read_csv(overlap_file)
if (nrow(overlap_source) != 1L) stop("Expected one overlap summary row.")
variance <- number(column(overlap_source,
  c("Variance_module_size", "Variance_size", "Variance_genes", "Variance_module_genes")))
mad <- number(column(overlap_source, c("MAD_module_size", "MAD_size", "MAD_genes", "MAD_module_genes")))
shared <- number(column(overlap_source, c("Shared", "Overlap", "Shared_genes")))
counts <- c(variance, mad, shared)
if (any(!is.finite(counts) | counts < 0 | counts != floor(counts)) ||
    shared > min(variance, mad) || variance + mad - shared < 1L) stop("Invalid module overlap counts.")
overlap <- data.frame(Variance_module_size = variance, MAD_module_size = mad,
  Variance_only = variance - shared, Shared = shared, MAD_only = mad - shared,
  Jaccard_index = shared / (variance + mad - shared))

write.csv(tumor_plot, file.path(OUTPUT_DIR, "Figure6A_reduced_source_data.csv"), row.names = FALSE)
write.csv(adjacent_plot, file.path(OUTPUT_DIR, "Figure6B_reduced_source_data.csv"), row.names = FALSE)
write.csv(correlations, file.path(OUTPUT_DIR, "Figure6C_module_logCEA_source_data.csv"), row.names = FALSE)
write.csv(overlap, file.path(OUTPUT_DIR, "Figure6D_overlap_source_data.csv"), row.names = FALSE)
write.csv(data.frame(TUMOUR_FILE_USED = tumor_file, ADJACENT_FILE_USED = adjacent_file,
  TARGET_MODULE_COUNT = module_count, CORRELATION_FILE_USED = correlation_file,
  OVERLAP_FILE_USED = overlap_file),
  file.path(OUTPUT_DIR, "Figure6_AB_reduction_record.csv"), row.names = FALSE)


# Shared geometry for the publication raster and the editable vector slide.
width <- 167.64
height <- 144.78
gap <- 4
panel_width <- (width - gap) / 2
top_height <- 74
legend_height <- 12
bottom_y <- top_height + legend_height + gap
bottom_height <- height - bottom_y
layout <- data.frame(tag = c("A", "B", "C", "D", "Legend"),
  x = c(0, panel_width + gap, 0, panel_width + gap, 0),
  y = c(0, 0, bottom_y, bottom_y, top_height),
  w = c(rep(panel_width, 4), width),
  h = c(rep(top_height, 2), rep(bottom_height, 2), legend_height))

mm <- function(x) unit(x, "mm")
from_top <- function(y) unit(1, "npc") - mm(y)
text_at <- function(label, x, y, size = 7, face = "plain", just = "centre", col = "black") {
  grid.text(label, mm(x), from_top(y), just = just,
    gp = gpar(fontfamily = BASE_FONT, fontsize = size, fontface = face, col = col))
}
rect_at <- function(x, y, w, h, col, border = NA, lwd = 0.45) {
  grid.rect(mm(x), from_top(y), mm(w), mm(h), gp = gpar(fill = col, col = border, lwd = lwd))
}
line_at <- function(x, y, x1, y1, col = "black", lwd = 0.36) {
  grid.segments(mm(x), from_top(y), mm(x1), from_top(y1), gp = gpar(col = col, lwd = lwd))
}
heading <- function(tag, title) {
  text_at(tag, 0.7, 0.7, 10, "bold", c("left", "top"))
  text_at(title, 6, 2.85, 7, "bold", "left")
}
palette <- grDevices::colorRampPalette(c(blue, "#FFFFFF", orange), space = "Lab")(201)
fill_for <- function(r) {
  out <- palette[round((r + 1) * 100) + 1]
  out[is.na(r)] <- "#E2E7EC"
  out
}
foreground <- function(fill) {
  channels <- grDevices::col2rgb(fill) / 255
  linear <- ifelse(channels <= 0.04045, channels / 12.92, ((channels + 0.055) / 1.055)^2.4)
  luminance <- as.numeric(c(0.2126, 0.7152, 0.0722) %*% linear)
  ifelse(luminance < 0.179, "white", "black")
}
draw_heatmap <- function(tag, title, data) {
  heading(tag, title)
  modules <- unique(data$Module)
  traits <- names(trait_labels)
  tile_w <- (panel_width - 20.6) / length(traits)
  tile_h <- 54 / max(length(unique(tumor_plot$Module)), length(unique(adjacent_plot$Module)))
  x <- function(i) 19.6 + (i - 0.5) * tile_w
  y <- function(i) 17 + (i - 0.5) * tile_h
  for (i in seq_along(traits)) {
    label <- strsplit(trait_labels[[i]], "\n", fixed = TRUE)[[1L]]
    text_at(label, x(i), 11.5 + (seq_along(label) - mean(seq_along(label))) * (10 * 25.4 / 72),
      6.25, "bold")
  }
  text_at(modules, 18.6, y(seq_along(modules)), 6.5, just = "right")
  coords <- expand.grid(Key = traits, Module = modules)
  match_row <- match(paste(coords$Module, coords$Key), paste(data$Module, data$Key))
  r <- data$Pearson_r[match_row]
  mark <- data$Significance[match_row]
  fill <- fill_for(r)
  xc <- x(match(coords$Key, traits))
  yc <- y(match(coords$Module, modules))
  rect_at(xc, yc, tile_w, tile_h, fill, "white", 0.50)
  labels <- lapply(seq_along(r), function(i) {
    if (is.na(r[i])) return("NA")
    value <- sprintf("%.2f", if (abs(r[i]) < 0.005) 0 else r[i])
    if (!nzchar(mark[i])) return(value)
    # Use an italic lowercase letter as a superscript for nominal P.
    bquote(.(value)^italic(.(mark[i])))
  })
  text_at(as.expression(labels), xc, yc, 6.25, col = foreground(fill))
}

draw_colorbar <- function() {
  center <- width / 2
  x <- seq(center - 28, center + 28, length.out = 101)
  rect_at(x, 3.6, 56 / 100 + 0.035, 2.7, palette[seq(1, 201, by = 2)])
  rect_at(center, 3.6, 56 + 56/100, 2.7, NA, "#647280")
  ticks <- seq(center - 28, center + 28, length.out = 5)
  line_at(ticks, 5, ticks, 6.1, "#47535D")
  text_at(c("-1", "-0.5", "0", "0.5", "1"), ticks, 8.15, 6.5)
  text_at(expression("Pearson"~italic(r)), center - 32, 3.6, 7, "bold", "right")
}

draw_correlations <- function() {
  heading("C", "Selected tumor module correlations with log(CEA)")
  x <- c(34, 64)
  r <- correlations$Pearson_r
  limits <- c(min(-0.7, floor(min(r) * 10) / 10), max(0, ceiling(max(r) * 10) / 10))
  axis_y <- function(value) 9 + 26 * (limits[2] - value) / diff(limits)
  ticks <- pretty(limits, n = 4)
  ticks <- ticks[ticks >= limits[1] & ticks <= limits[2]]
  line_at(14, axis_y(0), 78, axis_y(0))
  line_at(14, axis_y(limits[2]), 14, axis_y(limits[1]))
  line_at(13, axis_y(ticks), 14, axis_y(ticks))
  text_at(sprintf("%.1f", ticks), 12.1, axis_y(ticks), 6.2, just = "right")
  grid.text(expression("Pearson"~italic(r)), mm(3.3), from_top(22), rot = 90,
    gp = gpar(fontfamily = BASE_FONT, fontsize = 7, fontface = "bold"))
  bar_end <- axis_y(r)
  rect_at(x, (axis_y(0) + bar_end) / 2, 15, abs(axis_y(0) - bar_end),
          c(blue, orange))
  r_label <- as.expression(lapply(r, function(v) bquote(italic(r) == .(sprintf("%.3f", v)))))
  text_at(r_label, x, 37.7, 7)
  method_name <- paste0(c("Variance-based", "MAD-based"),
    ifelse(!is.na(correlations$Module) & nzchar(correlations$Module),
           paste0(" (", correlations$Module, ")"), ""))
  text_at(method_name, x, 42, 6.35, "bold")
  format_prob <- function(v) {
    ifelse(is.na(v), "NA", ifelse(v < 0.001, formatC(v, digits = 2, format = "e"),
      ifelse(v < 0.01, sprintf("%.5f", v), ifelse(v < 0.1, sprintf("%.4f", v), sprintf("%.3f", v)))))
  }
  text_at(as.expression(lapply(format_prob(correlations$Nominal_P),
    function(v) bquote(italic(P) == .(v)))), x, 45.55, 6.5)
  text_at(paste("FDR =", format_prob(correlations$FDR)), x, 49.1, 6.5)
}

draw_overlap <- function() {
  heading("D", "Gene overlap between selected tumor modules")
  text_at(c("Variance-based", "MAD-based"), c(26, 55), 9, 7, "bold")
  text_at(paste(c(variance, mad), "genes"), c(26, 55), 12.55, 6.5)
  grid.circle(mm(c(29, 53)), from_top(31), mm(16.5),
    gp = gpar(fill = grDevices::adjustcolor(c(blue, orange), alpha.f = 0.22),
      col = c(blue, orange), lwd = 0.65))
  text_at(c("Only", "Shared", "Only"), c(25, 41, 57), 26.8, 6.5)
  text_at(c(overlap$Variance_only, shared, overlap$MAD_only), c(25, 41, 57), 30.35, 8, "bold")
  text_at(sprintf("Jaccard index = %.3f", overlap$Jaccard_index), panel_width / 2, 51.1, 7)
}

draw_panel <- function(tag) {
  switch(tag,
    A = draw_heatmap("A", "Tumor module-trait correlations", tumor_plot),
    B = draw_heatmap("B", "Adjacent non-tumor module-trait correlations", adjacent_plot),
    C = draw_correlations(), D = draw_overlap(), Legend = draw_colorbar())
}
draw_figure <- function() {
  grid.newpage()
  for (i in seq_len(nrow(layout))) {
    pos <- layout[i, ]
    pushViewport(viewport(x = mm(pos$x), y = from_top(pos$y),
      width = mm(pos$w), height = mm(pos$h), just = c("left", "top")))
    draw_panel(pos$tag)
    popViewport()
  }
}

legend <- paste(
  "Figure 6. Exploratory co-expression module associations and gene overlap.",
  "(A, B) Pearson correlations of selected module eigengenes with clinical traits in tumor and matched adjacent non-tumor tissue, respectively.",
  "Blue indicates negative correlations and orange indicates positive correlations.",
  "Superscript a denotes nominal P < 0.05, b denotes P < 0.01 and c denotes P < 0.001.",
  "(C) Correlations of the selected variance-based and MAD-based tumor modules with log-transformed CEA, with nominal P and FDR-adjusted P values.",
  "(D) Gene overlap between the two selected tumor modules. The circles are schematic.",
  "BMI, body mass index. CA19-9, carbohydrate antigen 19-9. CEA, carcinoembryonic antigen. LNs, lymph nodes. Neg. LNs, negative lymph nodes.",
  "TNM, tumor-node-metastasis. MAD, median absolute deviation. FDR, false discovery rate."
)
writeLines(legend, file.path(OUTPUT_DIR, "Figure6_legend.txt"))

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
save_formats("Figure6_WJGO", width, height, draw_figure)

export_pptx <- function() {
  doc <- officer::read_pptx()
  layouts <- officer::layout_summary(doc)
  blank <- layouts[layouts$layout == "Blank", ]
  doc <- officer::add_slide(doc, layout = blank$layout[1], master = blank$master[1])
  for (i in seq_len(nrow(layout))) {
    pos <- layout[i, ]
    loc <- officer::ph_location(left = pos$x / 25.4, top = pos$y / 25.4,
      width = pos$w / 25.4, height = pos$h / 25.4, newlabel = paste("Figure 6", pos$tag))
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
  zip::zipr(file.path(OUTPUT_DIR, "Figure6_WJGO_editable.pptx"),
    list.files(folder, all.files = TRUE, no.. = TRUE), root = folder, include_directories = FALSE)
}
export_pptx()

capture.output(sessionInfo(), file = file.path(OUTPUT_DIR, "Figure6_sessionInfo.txt"))
message("Figure 6 saved in ", OUTPUT_DIR)
if (interactive()) draw_figure()
