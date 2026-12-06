# ============================================================
# Supplementary Figure SXX. Additional representative GSEA curves
#
# Panels:
#   A: Ribosome biogenesis in eukaryotes
#   B: Positive regulation of nervous system development
# ============================================================

# ------------------------------------------------------------
# 1. User settings
# ------------------------------------------------------------
GSEA_ROOT <- "D:/GSEA/Figure15_from_uploaded_count_matrix"

OUTPUT_DIR <- file.path(
  GSEA_ROOT,
  "Supplementary_Figure_SXX_GSEA_output"
)

dir.create(
  OUTPUT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

FIGURE_DPI <- 600
BASE_FONT <- "sans"
PDF_FONT  <- "Helvetica"

TUMOUR_COLOUR <- "#D95F59"
ADJACENT_COLOUR <- "#4C78A8"

# ------------------------------------------------------------
# 2. Check and load packages
# ------------------------------------------------------------
required_packages <- c(
  "dplyr",
  "stringr",
  "ggplot2",
  "patchwork",
  "ragg"
)

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_packages) > 0) {
  install.packages(
    missing_packages,
    dependencies = TRUE
  )
}

suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(ggplot2)
  library(patchwork)
  library(ragg)
})

# ------------------------------------------------------------
# 3. Locate and read GSEA RDS files
# ------------------------------------------------------------
gsea_go_rds_candidates <- c(
  file.path(GSEA_ROOT, "GSEA_GO_results.rds"),
  file.path(GSEA_ROOT, "Figure15_from_uploaded_count_matrix", "GSEA_GO_results.rds")
)

gsea_kegg_rds_candidates <- c(
  file.path(GSEA_ROOT, "GSEA_KEGG_results.rds"),
  file.path(GSEA_ROOT, "Figure15_from_uploaded_count_matrix", "GSEA_KEGG_results.rds")
)

pick_existing_file <- function(candidates, file_label) {
  existing <- candidates[file.exists(candidates)]

  if (length(existing) == 0) {
    stop(
      file_label,
      " was not found in any of the following locations:\n",
      paste(candidates, collapse = "\n")
    )
  }

  normalizePath(existing[1], winslash = "/", mustWork = TRUE)
}

gsea_go_file <- pick_existing_file(gsea_go_rds_candidates, "GSEA GO RDS file")
gsea_kegg_file <- pick_existing_file(gsea_kegg_rds_candidates, "GSEA KEGG RDS file")

gsea_go <- readRDS(gsea_go_file)
gsea_kegg <- readRDS(gsea_kegg_file)

# ------------------------------------------------------------
# 4. Helper functions
# ------------------------------------------------------------
find_gene_set_id <- function(
    gsea_obj,
    preferred_id = NULL,
    keywords = NULL) {

  result_df <- as.data.frame(gsea_obj)

  if (!is.null(preferred_id) && preferred_id %in% result_df$ID) {
    return(preferred_id)
  }

  if (!is.null(keywords)) {
    for (keyword in keywords) {
      matched <- result_df[
        grepl(keyword, result_df$Description, ignore.case = TRUE),
        ,
        drop = FALSE
      ]

      if (nrow(matched) > 0) {
        q_col <- intersect(c("qvalue", "p.adjust", "padj", "FDR"), colnames(matched))[1]
        if (is.na(q_col)) q_col <- "pvalue"

        matched <- matched[
          order(matched[[q_col]], -abs(matched$NES), na.last = TRUE),
          ,
          drop = FALSE
        ]

        return(matched$ID[1])
      }
    }
  }

  stop(
    "The requested gene set could not be found. Preferred ID: ",
    preferred_id
  )
}

format_probability <- function(x) {
  x <- as.numeric(x)
  if (is.na(x)) return("NA")
  if (x < 0.001) return("< 0.001")
  paste0("= ", sprintf("%.3f", x))
}

extract_gsea_data <- function(
    gsea_obj,
    gene_set_id,
    exponent = 1) {

  result_df <- as.data.frame(gsea_obj)
  gene_list <- sort(gsea_obj@geneList, decreasing = TRUE)
  gene_set <- gsea_obj@geneSets[[gene_set_id]]

  if (is.null(gene_set)) {
    stop("The gene set was not found in @geneSets: ", gene_set_id)
  }

  hit_index <- names(gene_list) %in% gene_set
  total_genes <- length(gene_list)
  hit_number <- sum(hit_index)

  if (hit_number == 0) {
    stop("No overlapping genes were found for: ", gene_set_id)
  }

  normalisation <- sum(abs(gene_list[hit_index])^exponent)

  running_score <- cumsum(
    ifelse(
      hit_index,
      abs(gene_list)^exponent / normalisation,
      -1 / (total_genes - hit_number)
    )
  )

  curve_df <- data.frame(
    Rank = seq_along(gene_list),
    Gene = names(gene_list),
    Ranked_metric = as.numeric(gene_list),
    Running_ES = as.numeric(running_score),
    Hit = hit_index,
    stringsAsFactors = FALSE
  )

  hit_df <- curve_df[curve_df$Hit, , drop = FALSE]
  result_row <- result_df[result_df$ID == gene_set_id, , drop = FALSE][1, , drop = FALSE]

  list(
    curve_df = curve_df,
    hit_df = hit_df,
    result_row = result_row
  )
}

make_gsea_panel <- function(
    gsea_obj,
    gene_set_id,
    display_title,
    panel_letter,
    tumour_enriched) {

  extracted <- extract_gsea_data(gsea_obj, gene_set_id)

  curve_df <- extracted$curve_df
  hit_df <- extracted$hit_df
  result_row <- extracted$result_row

  q_column <- intersect(
    c("qvalue", "p.adjust", "padj", "FDR"),
    colnames(result_row)
  )[1]

  if (is.na(q_column)) {
    q_column <- "pvalue"
  }

  nes <- as.numeric(result_row$NES)
  nominal_p <- as.numeric(result_row$pvalue)
  fdr_q <- as.numeric(result_row[[q_column]])

  curve_colour <- if (tumour_enriched) {
    TUMOUR_COLOUR
  } else {
    ADJACENT_COLOUR
  }

  subtitle_text <- paste0(
    "NES = ", sprintf("%.4f", nes),
    "; Nominal P ", format_probability(nominal_p),
    "; FDR q ", format_probability(fdr_q)
  )

  x_max <- max(curve_df$Rank)

  top_plot <- ggplot(
    curve_df,
    aes(x = Rank, y = Running_ES)
  ) +
    geom_hline(
      yintercept = 0,
      linetype = "dashed",
      linewidth = 0.45,
      colour = "grey45"
    ) +
    geom_line(
      linewidth = 1.05,
      colour = curve_colour
    ) +
    scale_x_continuous(
      limits = c(1, x_max),
      expand = expansion(mult = c(0, 0))
    ) +
    labs(
      title = paste0(panel_letter, "  ", display_title),
      subtitle = subtitle_text,
      x = NULL,
      y = "Enrichment score"
    ) +
    theme_bw(base_size = 13, base_family = BASE_FONT) +
    theme(
      plot.title = element_text(
        size = 16,
        face = "bold",
        colour = "black",
        hjust = 0,
        margin = margin(b = 2)
      ),
      plot.subtitle = element_text(
        size = 12.5,
        face = "bold",
        colour = "black",
        hjust = 0,
        margin = margin(b = 6)
      ),
      axis.title.y = element_text(size = 12.5, colour = "black"),
      axis.text.y = element_text(size = 10.5, colour = "black"),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(linewidth = 0.28, colour = "grey90"),
      plot.margin = margin(t = 8, r = 10, b = 0, l = 8)
    )

  hit_plot <- ggplot(hit_df, aes(x = Rank)) +
    geom_linerange(
      aes(ymin = 0, ymax = 1),
      linewidth = 0.30,
      colour = "black"
    ) +
    scale_x_continuous(
      limits = c(1, x_max),
      expand = expansion(mult = c(0, 0))
    ) +
    scale_y_continuous(
      limits = c(0, 1),
      expand = expansion(mult = c(0, 0))
    ) +
    theme_void(base_family = BASE_FONT) +
    theme(plot.margin = margin(t = 0, r = 10, b = 0, l = 8))

  metric_y_max <- max(abs(curve_df$Ranked_metric), na.rm = TRUE)
  label_y <- metric_y_max * 0.82

  metric_plot <- ggplot(
    curve_df,
    aes(x = Rank, y = Ranked_metric)
  ) +
    geom_hline(
      yintercept = 0,
      linewidth = 0.35,
      colour = "grey55"
    ) +
    geom_area(fill = "grey75", colour = NA) +
    annotate(
      "text",
      x = x_max * 0.03,
      y = label_y,
      label = "Tumour",
      hjust = 0,
      vjust = 1,
      colour = TUMOUR_COLOUR,
      size = 3.8,
      family = BASE_FONT
    ) +
    annotate(
      "text",
      x = x_max * 0.97,
      y = -label_y,
      label = "Adjacent",
      hjust = 1,
      vjust = 0,
      colour = ADJACENT_COLOUR,
      size = 3.8,
      family = BASE_FONT
    ) +
    scale_x_continuous(
      limits = c(1, x_max),
      expand = expansion(mult = c(0, 0))
    ) +
    labs(
      x = "Rank in ordered gene list",
      y = "Ranked metric"
    ) +
    theme_bw(base_size = 13, base_family = BASE_FONT) +
    theme(
      axis.title.x = element_text(size = 12.5, colour = "black", margin = margin(t = 6)),
      axis.title.y = element_text(size = 11.5, colour = "black"),
      axis.text.x = element_text(size = 10.5, colour = "black"),
      axis.text.y = element_text(size = 9.8, colour = "black"),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(linewidth = 0.25, colour = "grey91"),
      plot.margin = margin(t = 0, r = 10, b = 8, l = 8)
    )

  # Lock the three internal components into one indivisible
  # supplementary panel before combining panels A and B.
  panel_stack <- patchwork::wrap_plots(
    list(
      top_plot,
      hit_plot,
      metric_plot
    ),
    ncol = 1,
    nrow = 3,
    heights = c(3.15, 0.55, 1.45)
  )

  panel_plot <- patchwork::wrap_elements(
    full = panel_stack
  )

  list(
    plot = panel_plot,
    statistics = data.frame(
      Panel = panel_letter,
      ID = gene_set_id,
      Description = as.character(result_row$Description),
      NES = nes,
      Nominal_P = nominal_p,
      FDR_q = fdr_q,
      Direction = if (tumour_enriched) "Tumour-enriched" else "Adjacent-enriched",
      stringsAsFactors = FALSE
    )
  )
}

save_plot_formats <- function(
    plot_object,
    file_stem,
    width,
    height) {

  png_file <- file.path(OUTPUT_DIR, paste0(file_stem, "_600dpi.png"))
  tiff_file <- file.path(OUTPUT_DIR, paste0(file_stem, "_600dpi.tiff"))
  pdf_file <- file.path(OUTPUT_DIR, paste0(file_stem, "_vector.pdf"))

  ragg::agg_png(
    filename = png_file,
    width = width,
    height = height,
    units = "in",
    res = FIGURE_DPI,
    background = "white"
  )
  print(plot_object)
  grDevices::dev.off()

  ragg::agg_tiff(
    filename = tiff_file,
    width = width,
    height = height,
    units = "in",
    res = FIGURE_DPI,
    compression = "lzw",
    background = "white"
  )
  print(plot_object)
  grDevices::dev.off()

  tryCatch(
    {
      grDevices::pdf(
        file = pdf_file,
        width = width,
        height = height,
        family = PDF_FONT,
        encoding = "WinAnsi.enc",
        onefile = TRUE,
        useDingbats = FALSE,
        version = "1.4"
      )
      print(plot_object)
      grDevices::dev.off()
    },
    error = function(e) {
      if (grDevices::dev.cur() > 1L) {
        try(grDevices::dev.off(), silent = TRUE)
      }
      warning(
        "PDF export failed, but TIFF and PNG were retained: ",
        conditionMessage(e)
      )
    }
  )
}

# ------------------------------------------------------------
# 5. Select the two supplementary gene sets
# ------------------------------------------------------------
id_ribosome_biogenesis <- find_gene_set_id(
  gsea_obj = gsea_kegg,
  preferred_id = "hsa03008",
  keywords = c(
    "Ribosome biogenesis in eukaryotes",
    "Ribosome biogenesis"
  )
)

id_positive_nervous_system <- find_gene_set_id(
  gsea_obj = gsea_go,
  preferred_id = "GO:0051962",
  keywords = c(
    "positive regulation of nervous system development",
    "nervous system development"
  )
)

selected_ids <- data.frame(
  Panel = c("A", "B"),
  Gene_set = c(
    "Ribosome biogenesis in eukaryotes",
    "Positive regulation of nervous system development"
  ),
  ID = c(
    id_ribosome_biogenesis,
    id_positive_nervous_system
  ),
  stringsAsFactors = FALSE
)

write.csv(
  selected_ids,
  file.path(
    OUTPUT_DIR,
    "Supplementary_Figure_SXX_selected_gene_sets.csv"
  ),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

# ------------------------------------------------------------
# 6. Generate supplementary panels
# ------------------------------------------------------------
supp_A <- make_gsea_panel(
  gsea_obj = gsea_kegg,
  gene_set_id = id_ribosome_biogenesis,
  display_title = "Ribosome biogenesis in eukaryotes",
  panel_letter = "A",
  tumour_enriched = TRUE
)

supp_B <- make_gsea_panel(
  gsea_obj = gsea_go,
  gene_set_id = id_positive_nervous_system,
  display_title = "Positive regulation of nervous system development",
  panel_letter = "B",
  tumour_enriched = FALSE
)

supplementary_figure <- patchwork::wrap_plots(
  list(
    supp_A$plot,
    supp_B$plot
  ),
  ncol = 2,
  nrow = 1,
  widths = c(1, 1)
)

# ------------------------------------------------------------
# 7. Save outputs
# ------------------------------------------------------------
save_plot_formats(
  plot_object = supplementary_figure,
  file_stem = "Supplementary_Figure_SXX_GSEA_AB",
  width = 14,
  height = 7
)

save_plot_formats(
  plot_object = supp_A$plot,
  file_stem = "Supplementary_Figure_SXX_panel_A_ribosome_biogenesis",
  width = 7,
  height = 7
)

save_plot_formats(
  plot_object = supp_B$plot,
  file_stem = "Supplementary_Figure_SXX_panel_B_nervous_system_development",
  width = 7,
  height = 7
)

panel_statistics <- bind_rows(
  supp_A$statistics,
  supp_B$statistics
)

write.csv(
  panel_statistics,
  file.path(
    OUTPUT_DIR,
    "Supplementary_Figure_SXX_panel_statistics.csv"
  ),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

cat(
  "\nSupplementary GSEA figure was generated successfully.\n",
  "Output directory:\n",
  normalizePath(OUTPUT_DIR, winslash = "/", mustWork = FALSE),
  "\n",
  sep = ""
)

print(panel_statistics)
