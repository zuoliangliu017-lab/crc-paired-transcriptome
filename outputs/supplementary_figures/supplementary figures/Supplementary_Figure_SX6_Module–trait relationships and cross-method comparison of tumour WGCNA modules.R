rm(list = ls())
gc()
graphics.off()

############################################################
# Supplementary Figure S6
# Complete module–trait relationships in tumour and
# adjacent non-tumour tissues
#
# Required input files:
# 1. Figure18A_tumour_module_trait_plotting_data.csv
# 2. Figure18B_adjacent_module_trait_plotting_data.csv
#
# Usage:
# Place this script and both CSV files in the same folder,
# set that folder as the working directory, and run the script.
#
# Outputs:
# - 600-dpi TIFF
# - 600-dpi PNG
# - vector PDF
# - cleaned plotting data
# - session information
############################################################

options(stringsAsFactors = FALSE)

## =========================================================
## 1. Locate input files and set output folder
## =========================================================

# The script first searches the current working directory,
# the directory containing this R script, and the known WGCNA folder.
# If a file is still not found, a file-selection window will open.

get_script_dir <- function() {
  if (
    requireNamespace("rstudioapi", quietly = TRUE) &&
    rstudioapi::isAvailable()
  ) {
    current_path <- tryCatch(
      rstudioapi::getActiveDocumentContext()$path,
      error = function(e) ""
    )

    if (nzchar(current_path)) {
      return(dirname(normalizePath(
        current_path,
        winslash = "/",
        mustWork = FALSE
      )))
    }
  }

  return(NA_character_)
}

candidate_dirs <- unique(
  na.omit(
    c(
      getwd(),
      get_script_dir(),
      "D:/WGCNA_results/WGCNA-figure6"
    )
  )
)

find_input_file <- function(filename, search_dirs) {
  # 1. Search directly in candidate folders
  direct_hits <- file.path(search_dirs, filename)
  direct_hits <- direct_hits[file.exists(direct_hits)]

  if (length(direct_hits) > 0) {
    return(normalizePath(
      direct_hits[1],
      winslash = "/",
      mustWork = TRUE
    ))
  }

  # 2. Search recursively under candidate folders
  recursive_hits <- character(0)

  for (folder in search_dirs) {
    if (dir.exists(folder)) {
      hits <- list.files(
        folder,
        pattern = paste0(
          "^",
          gsub("([.()\\[\\]{}+*?^$|\\\\])", "\\\\\\1", filename),
          "$"
        ),
        recursive = TRUE,
        full.names = TRUE,
        ignore.case = TRUE
      )

      recursive_hits <- c(recursive_hits, hits)
    }
  }

  recursive_hits <- unique(recursive_hits)

  if (length(recursive_hits) > 0) {
    return(normalizePath(
      recursive_hits[1],
      winslash = "/",
      mustWork = TRUE
    ))
  }

  # 3. Manual selection as final fallback
  message(
    "\nThe file was not found automatically:\n",
    filename,
    "\nPlease select this file in the window that opens."
  )

  selected_file <- file.choose()

  if (
    !file.exists(selected_file) ||
    tolower(basename(selected_file)) != tolower(filename)
  ) {
    warning(
      "The selected file name is not exactly ",
      filename,
      ". The script will still attempt to read it."
    )
  }

  normalizePath(
    selected_file,
    winslash = "/",
    mustWork = TRUE
  )
}

TUMOUR_FILE <- find_input_file(
  "Figure18A_tumour_module_trait_plotting_data.csv",
  candidate_dirs
)

ADJACENT_FILE <- find_input_file(
  "Figure18B_adjacent_module_trait_plotting_data.csv",
  candidate_dirs
)

# Save outputs in the same parent folder as the tumour input file.
ROOT_DIR <- dirname(TUMOUR_FILE)

OUT_DIR <- file.path(
  ROOT_DIR,
  "Supplementary_Figure_S6_outputs"
)

dir.create(
  OUT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

DPI <- 600
FIG_WIDTH_IN <- 18.5
BASE_FAMILY <- "sans"

cat(
  "\nInput files located successfully:\n",
  "\nTumour file:\n", TUMOUR_FILE,
  "\n\nAdjacent file:\n", ADJACENT_FILE,
  "\n\nOutput folder:\n", OUT_DIR,
  "\n"
)

## =========================================================
## 2. Packages
## =========================================================

required_packages <- c(
  "dplyr",
  "readr",
  "tibble",
  "ggplot2",
  "patchwork"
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
  stop(
    "Please install the following package(s) before running:\n",
    paste(missing_packages, collapse = ", ")
  )
}

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tibble)
  library(ggplot2)
  library(patchwork)
})

## =========================================================
## 3. Helper functions
## =========================================================

num <- function(x) {
  suppressWarnings(
    as.numeric(
      as.character(x)
    )
  )
}

normalise_name <- function(x) {
  tolower(
    gsub(
      "[^a-z0-9]",
      "",
      x
    )
  )
}

find_col <- function(dat, aliases, required = TRUE) {
  current_names <- names(dat)
  current_norm <- normalise_name(current_names)
  alias_norm <- normalise_name(aliases)

  for (alias in alias_norm) {
    hit <- which(current_norm == alias)

    if (length(hit) > 0) {
      return(current_names[hit[1]])
    }
  }

  if (required) {
    stop(
      "Required column not found.\n",
      "Accepted aliases: ",
      paste(aliases, collapse = ", "),
      "\nDetected columns: ",
      paste(current_names, collapse = ", ")
    )
  }

  NA_character_
}

format_p <- function(p) {
  ifelse(
    is.na(p),
    "NA",
    ifelse(
      p < 0.001,
      "<0.001",
      sprintf("%.3f", p)
    )
  )
}

read_heatmap_data <- function(file, tissue_label) {
  raw <- read_csv(
    file,
    show_col_types = FALSE
  )

  module_col <- find_col(
    raw,
    c(
      "Module",
      "Module_name",
      "Module_colour",
      "Module_color"
    )
  )

  trait_col <- find_col(
    raw,
    c(
      "Trait",
      "Clinical_trait",
      "Variable"
    )
  )

  correlation_col <- find_col(
    raw,
    c(
      "Pearson_r",
      "Correlation",
      "Cor",
      "r"
    )
  )

  p_col <- find_col(
    raw,
    c(
      "Nominal_P",
      "P_value",
      "Pvalue",
      "P",
      "p"
    )
  )

  fdr_col <- find_col(
    raw,
    c(
      "FDR",
      "Adjusted_P",
      "padj",
      "qvalue"
    ),
    required = FALSE
  )

  cleaned <- raw %>%
    transmute(
      Tissue = tissue_label,
      Module = trimws(as.character(.data[[module_col]])),
      Trait = trimws(as.character(.data[[trait_col]])),
      Pearson_r = num(.data[[correlation_col]]),
      Nominal_P = num(.data[[p_col]]),
      FDR = if (!is.na(fdr_col)) {
        num(.data[[fdr_col]])
      } else {
        NA_real_
      }
    ) %>%
    filter(
      !is.na(Module),
      Module != "",
      !is.na(Trait),
      Trait != "",
      !is.na(Pearson_r)
    )

  duplicated_cells <- cleaned %>%
    count(Module, Trait) %>%
    filter(n > 1)

  if (nrow(duplicated_cells) > 0) {
    stop(
      "Duplicate module–trait combinations were detected in:\n",
      file,
      "\nPlease retain one row per module–trait combination."
    )
  }

  cleaned
}

prepare_heatmap_data <- function(dat) {
  # Preserve the module and trait order in the source file.
  module_order <- unique(dat$Module)
  trait_order <- unique(dat$Trait)

  dat %>%
    mutate(
      Module = factor(
        Module,
        levels = rev(module_order)
      ),
      Trait = factor(
        Trait,
        levels = trait_order
      ),
      Cell_label = paste0(
        sprintf("%.2f", Pearson_r),
        "\n(",
        format_p(Nominal_P),
        ")"
      ),
      # White text is used over stronger red/blue backgrounds.
      Text_colour = ifelse(
        abs(Pearson_r) >= 0.28,
        "white",
        "black"
      ),
      Text_face = ifelse(
        Nominal_P < 0.05,
        "bold",
        "plain"
      )
    )
}

## =========================================================
## 4. Read complete module–trait data
## =========================================================

tumour_raw <- read_heatmap_data(
  TUMOUR_FILE,
  "Tumour tissues"
)

adjacent_raw <- read_heatmap_data(
  ADJACENT_FILE,
  "Adjacent non-tumour tissues"
)

tumour_data <- prepare_heatmap_data(tumour_raw)
adjacent_data <- prepare_heatmap_data(adjacent_raw)

n_tumour_modules <- dplyr::n_distinct(tumour_raw$Module)
n_adjacent_modules <- dplyr::n_distinct(adjacent_raw$Module)
max_modules <- max(
  n_tumour_modules,
  n_adjacent_modules
)

# Increase output height automatically when more modules are present.
FIG_HEIGHT_IN <- max(
  12.5,
  5.8 + 0.50 * max_modules
)

# Adaptive text sizes retain readability in complete heatmaps.
if (max_modules <= 15) {
  CELL_TEXT_SIZE <- 4.00
  Y_AXIS_TEXT_SIZE <- 11.5
} else if (max_modules <= 25) {
  CELL_TEXT_SIZE <- 3.45
  Y_AXIS_TEXT_SIZE <- 10.0
} else {
  CELL_TEXT_SIZE <- 2.95
  Y_AXIS_TEXT_SIZE <- 8.8
}

## =========================================================
## 5. Heatmap function
## =========================================================

make_complete_heatmap <- function(data, panel_title) {
  ggplot(
    data,
    aes(
      x = Trait,
      y = Module,
      fill = Pearson_r
    )
  ) +
    geom_tile(
      colour = "white",
      linewidth = 0.62
    ) +
    geom_text(
      aes(
        label = Cell_label,
        colour = Text_colour,
        fontface = Text_face
      ),
      size = CELL_TEXT_SIZE,
      lineheight = 0.91,
      family = BASE_FAMILY,
      show.legend = FALSE
    ) +
    scale_colour_identity() +
    scale_fill_gradient2(
      low = "#2166AC",
      mid = "white",
      high = "#B2182B",
      midpoint = 0,
      limits = c(-1, 1),
      breaks = c(-1, -0.5, 0, 0.5, 1),
      name = "Pearson r"
    ) +
    labs(
      x = NULL,
      y = NULL,
      title = panel_title
    ) +
    theme_classic(
      base_size = 15,
      base_family = BASE_FAMILY
    ) +
    theme(
      plot.title = element_text(
        size = 17,
        face = "bold",
        hjust = 0.5,
        margin = margin(b = 8)
      ),
      axis.text.x = element_text(
        size = 11.8,
        angle = 48,
        hjust = 1,
        vjust = 1,
        colour = "black",
        face = "bold"
      ),
      axis.text.y = element_text(
        size = Y_AXIS_TEXT_SIZE,
        colour = "black"
      ),
      axis.ticks = element_blank(),
      panel.border = element_rect(
        colour = "grey40",
        fill = NA,
        linewidth = 0.70
      ),
      legend.position = "right",
      legend.title = element_text(
        size = 11.5,
        face = "bold"
      ),
      legend.text = element_text(
        size = 10.5
      ),
      legend.key.height = grid::unit(2.3, "cm"),
      plot.margin = margin(8, 10, 12, 10)
    ) +
    guides(
      fill = guide_colourbar(
        title.position = "top",
        title.hjust = 0.5,
        frame.colour = "grey50",
        ticks.colour = "grey50"
      )
    )
}

pA <- make_complete_heatmap(
  tumour_data,
  "Tumour tissues"
)

pB <- make_complete_heatmap(
  adjacent_data,
  "Adjacent non-tumour tissues"
)

## =========================================================
## 6. Combine panels
## =========================================================

supplementary_figure_s6 <- (
  pA + pB +
    plot_layout(
      ncol = 2,
      widths = c(1, 1),
      guides = "collect"
    )
) +
  plot_annotation(
    tag_levels = "A",
    theme = theme(
      plot.tag = element_text(
        size = 21,
        face = "bold",
        family = BASE_FAMILY
      ),
      plot.tag.position = c(0.005, 0.995)
    )
  ) &
  theme(
    legend.position = "right"
  )

## =========================================================
## 7. Export
## =========================================================

FIGURE_STEM <- paste0(
  "Supplementary_Figure_S6_complete_module_trait_relationships"
)

ggsave(
  filename = file.path(
    OUT_DIR,
    paste0(FIGURE_STEM, "_600dpi.tiff")
  ),
  plot = supplementary_figure_s6,
  width = FIG_WIDTH_IN,
  height = FIG_HEIGHT_IN,
  units = "in",
  dpi = DPI,
  compression = "lzw",
  bg = "white",
  limitsize = FALSE
)

ggsave(
  filename = file.path(
    OUT_DIR,
    paste0(FIGURE_STEM, "_600dpi.png")
  ),
  plot = supplementary_figure_s6,
  width = FIG_WIDTH_IN,
  height = FIG_HEIGHT_IN,
  units = "in",
  dpi = DPI,
  bg = "white",
  limitsize = FALSE
)

ggsave(
  filename = file.path(
    OUT_DIR,
    paste0(FIGURE_STEM, "_vector.pdf")
  ),
  plot = supplementary_figure_s6,
  width = FIG_WIDTH_IN,
  height = FIG_HEIGHT_IN,
  units = "in",
  device = "pdf",
  bg = "white",
  limitsize = FALSE
)

write_csv(
  tumour_raw,
  file.path(
    OUT_DIR,
    "Supplementary_Figure_S6A_tumour_source_data.csv"
  )
)

write_csv(
  adjacent_raw,
  file.path(
    OUT_DIR,
    "Supplementary_Figure_S6B_adjacent_source_data.csv"
  )
)

write_csv(
  tibble(
    Panel = c("A", "B"),
    Tissue = c(
      "Tumour tissues",
      "Adjacent non-tumour tissues"
    ),
    Number_of_modules = c(
      n_tumour_modules,
      n_adjacent_modules
    ),
    Number_of_traits = c(
      dplyr::n_distinct(tumour_raw$Trait),
      dplyr::n_distinct(adjacent_raw$Trait)
    )
  ),
  file.path(
    OUT_DIR,
    "Supplementary_Figure_S6_plot_summary.csv"
  )
)

capture.output(
  sessionInfo(),
  file = file.path(
    OUT_DIR,
    "Supplementary_Figure_S6_sessionInfo.txt"
  )
)

cat(
  "\nSupplementary Figure S6 code completed.\n",
  "\nTumour modules: ", n_tumour_modules,
  "\nAdjacent non-tumour modules: ", n_adjacent_modules,
  "\nFigure width: ", FIG_WIDTH_IN, " inches",
  "\nFigure height: ", round(FIG_HEIGHT_IN, 2), " inches",
  "\n\nOutput folder:\n",
  normalizePath(
    OUT_DIR,
    winslash = "/",
    mustWork = FALSE
  ),
  "\n"
)
