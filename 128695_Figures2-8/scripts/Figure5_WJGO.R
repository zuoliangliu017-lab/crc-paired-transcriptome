# ============================================================
# Figure 5. Simplified PPI functional subnetworks and representative
# transcription-factor regulatory analyses
#
# WJGO layout, editable PowerPoint, and PNG export.
#
# Main figure:
#   A: Simplified PPI functional subnetworks
#      - DNA replication-mitosis
#      - RNA processing-ribosome biogenesis
#   B: Out-degree and expression direction of six representative TFs
#   C: Representative TF-target network
#
# Supplementary Figure S5:
#   Largest connected component of the source PPI network.
# ============================================================

# ------------------------------------------------------------
# 1. User settings
# ------------------------------------------------------------
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
}
PPI_ROOT <- Sys.getenv("FIGURE5_PPI_ROOT", "inputs/Figure5/ppi")
TF_ROOT <- Sys.getenv("FIGURE5_TF_ROOT", "inputs/Figure5/tf")
OUTPUT_DIR <- Sys.getenv("FIGURE5_OUTPUT_DIR", "results/Figure5")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
OUTPUT_DIR <- normalizePath(OUTPUT_DIR, winslash = "/", mustWork = TRUE)
FIGURE_DPI <- 600
BASE_FONT <- "Tahoma"

GENERATE_SUPPLEMENTARY_FULL_PPI <- TRUE

SELECTED_TFS <- c(
  "MYC",
  "E2F1",
  "FOSL1",
  "AR",
  "ESR1",
  "NR3C1"
)

TARGETS_PER_TF <- 3
MAX_PPI_NODES_PER_MODULE <- 18
MIN_PPI_NODES_PER_MODULE <- 4

UP_COLOUR <- "#D97913"
DOWN_COLOUR <- "#2166A5"
UNKNOWN_COLOUR <- "#BDBDBD"

# Candidate genes are intersected with the submitted PPI network.
# Only connected genes present in the source files are displayed.
DNA_MITOSIS_CANDIDATES <- c(
  "CDK1", "CCNA2", "CCNB1", "CCNB2", "CDC20", "CDC6", "CDC45",
  "CHEK1", "AURKA", "AURKB", "PLK1", "BUB1", "BUB1B", "TOP2A",
  "CENPA", "NUF2", "SPC25", "KIF11", "KIF2C", "RACGAP1",
  "UBE2T", "RRM2", "GINS2", "MCM2", "MCM3", "MCM4", "MCM6",
  "MCM7", "ORC6", "PRIM1", "RFC4", "SKA1", "ZWINT", "PRR11"
)

RNA_RIBOSOME_CANDIDATES <- c(
  "NOP56", "NOP58", "NOP2", "DKC1", "FBL", "WDR3", "WDR43",
  "WDR75", "UTP15", "UTP18", "UTP20", "UTP14A", "RRP9",
  "RRP12", "RCL1", "HEATR1", "NLE1", "NOLC1", "BOP1", "RRS1",
  "GNL3", "NPM3", "TAF1D", "POLR1A", "POLR1B", "POLR1C",
  "DDX21", "DDX27", "DDX56", "RRP1", "RRP1B", "EXOSC2",
  "EXOSC3", "EXOSC4", "EXOSC5", "EXOSC8"
)

# These targets receive priority when present in the selected TF networks.
PRIORITY_TARGETS <- c(
  "BRCA1", "CCND1", "CCNA2", "CDC25A", "CDC6", "CHEK1",
  "TOP2A", "TERT", "BCL2", "VEGFA", "MYC", "E2F1",
  "CDKN2A", "IL6", "FGFR1", "CYP1B1", "SERPINB5", "SHH"
)

# ------------------------------------------------------------
# 2. Check and load packages
# ------------------------------------------------------------
required_packages <- c(
  "dplyr",
  "tidyr",
  "stringr",
  "igraph",
  "tidygraph",
  "ggraph",
  "ggplot2",
  "ggrepel",
  "systemfonts",
  "officer",
  "rvg",
  "xml2",
  "zip",
  "scales",
  "ragg",
  "openxlsx",
  "grid"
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
  stop("Missing R packages: ", paste(missing_packages, collapse = ", "),
       ". See the environment instructions in README.md.", call. = FALSE)
}

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(igraph)
  library(tidygraph)
  library(ggraph)
  library(ggplot2)
  library(ggrepel)
  library(scales)
  library(ragg)
  library(openxlsx)
  library(grid)
})

fonts <- systemfonts::system_fonts()
tahoma <- fonts$style[tolower(fonts$family) == "tahoma"]
if (!any(grepl("regular", tahoma, ignore.case = TRUE)) ||
    !any(grepl("bold", tahoma, ignore.case = TRUE))) {
  stop("Install Tahoma regular and bold before rendering Figure 5.")
}

set.seed(123)

# ------------------------------------------------------------
# 3. File-finding and reading helpers
# ------------------------------------------------------------
find_exact_file <- function(
    root_directory,
    exact_file_name,
    required = TRUE) {

  matched <- list.files(
    root_directory,
    recursive = TRUE,
    full.names = TRUE,
    ignore.case = TRUE
  )

  matched <- matched[
    tolower(basename(matched)) ==
      tolower(exact_file_name)
  ]

  if (length(matched) == 0) {
    if (required) {
      stop(
        "Required file was not found:\n",
        exact_file_name,
        "\nSearch root:\n",
        root_directory
      )
    }

    return(NA_character_)
  }

  if (length(matched) > 1) {
    non_output <- matched[
      !grepl(
        "output|old|backup|archive",
        matched,
        ignore.case = TRUE
      )
    ]

    if (length(non_output) > 0) {
      matched <- non_output
    }
  }

  normalizePath(
    matched[1],
    winslash = "/",
    mustWork = TRUE
  )
}

read_tf_workbook_fallback <- function(root_directory) {

  workbook_files <- list.files(
    root_directory,
    pattern = "\\.xlsx$",
    recursive = TRUE,
    full.names = TRUE,
    ignore.case = TRUE
  )

  if (length(workbook_files) == 0) {
    return(NULL)
  }

  for (this_file in workbook_files) {

    sheet_names <- tryCatch(
      openxlsx::getSheetNames(this_file),
      error = function(e) character(0)
    )

    required_sheets <- c(
      "TF_target_edges",
      "Central_TF_nodes"
    )

    if (all(required_sheets %in% sheet_names)) {
      return(
        list(
          workbook = normalizePath(
            this_file,
            winslash = "/",
            mustWork = TRUE
          ),
          TF_target_edges = openxlsx::read.xlsx(
            this_file,
            sheet = "TF_target_edges",
            check.names = FALSE
          ),
          Central_TF_nodes = openxlsx::read.xlsx(
            this_file,
            sheet = "Central_TF_nodes",
            check.names = FALSE
          )
        )
      )
    }
  }

  NULL
}

normalise_regulation <- function(
    regulation,
    log2_fold_change = NULL) {

  regulation <- as.character(regulation)

  out <- dplyr::case_when(
    regulation %in% c(
      "Up", "up", "UP", "Upregulated",
      "Tumour-upregulated"
    ) ~ "Up",

    regulation %in% c(
      "Down", "down", "DOWN", "Downregulated",
      "Tumour-downregulated"
    ) ~ "Down",

    TRUE ~ "Unknown"
  )

  if (!is.null(log2_fold_change)) {
    lfc <- suppressWarnings(
      as.numeric(log2_fold_change)
    )

    out <- dplyr::case_when(
      out != "Unknown" ~ out,
      lfc > 0 ~ "Up",
      lfc < 0 ~ "Down",
      TRUE ~ "Unknown"
    )
  }

  out
}

safe_numeric <- function(x) {
  suppressWarnings(
    as.numeric(
      gsub(",", "", as.character(x))
    )
  )
}

# ------------------------------------------------------------
# 4. Locate source files
# ------------------------------------------------------------
ppi_node_file <- find_exact_file(
  PPI_ROOT,
  "PPI_node_table_with_degree_final_submission.csv"
)

ppi_edge_file <- find_exact_file(
  PPI_ROOT,
  "PPI_edge_table_final_submission.csv"
)

tf_edge_file <- find_exact_file(
  TF_ROOT,
  "3_TF_target_edges_R_based.xls",
  required = FALSE
)

central_tf_file <- find_exact_file(
  TF_ROOT,
  "Supplementary_Table_central_TF_nodes_R_based.csv",
  required = FALSE
)

tf_workbook_data <- NULL

if (
  is.na(tf_edge_file) ||
    is.na(central_tf_file)
) {
  tf_workbook_data <- read_tf_workbook_fallback(
    TF_ROOT
  )
}

if (
  is.na(tf_edge_file) &&
    is.null(tf_workbook_data)
) {
  stop(
    "Neither 3_TF_target_edges_R_based.xls nor a workbook ",
    "containing the TF_target_edges sheet was found."
  )
}

if (
  is.na(central_tf_file) &&
    is.null(tf_workbook_data)
) {
  stop(
    "Neither Supplementary_Table_central_TF_nodes_R_based.csv ",
    "nor a workbook containing the Central_TF_nodes sheet was found."
  )
}

cat(
  "\nPPI node file:\n",
  ppi_node_file,
  "\n\nPPI edge file:\n",
  ppi_edge_file,
  "\n",
  sep = ""
)

if (!is.na(tf_edge_file)) {
  cat(
    "\nTF edge file:\n",
    tf_edge_file,
    "\n",
    sep = ""
  )
}

if (!is.na(central_tf_file)) {
  cat(
    "\nCentral TF file:\n",
    central_tf_file,
    "\n",
    sep = ""
  )
}

if (!is.null(tf_workbook_data)) {
  cat(
    "\nCombined TF workbook:\n",
    tf_workbook_data$workbook,
    "\n",
    sep = ""
  )
}

# ------------------------------------------------------------
# 5. Read and standardise PPI data
# ------------------------------------------------------------
ppi_nodes <- read.csv(
  ppi_node_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

ppi_edges <- read.csv(
  ppi_edge_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

if (!"Gene" %in% names(ppi_nodes)) {
  if ("name" %in% names(ppi_nodes)) {
    ppi_nodes <- ppi_nodes %>%
      rename(Gene = name)
  } else {
    stop(
      "No Gene/name column was found in the PPI node table."
    )
  }
}

if (!all(c("from", "to") %in% names(ppi_edges))) {
  if (all(c("Gene1", "Gene2") %in% names(ppi_edges))) {
    ppi_edges <- ppi_edges %>%
      rename(
        from = Gene1,
        to = Gene2
      )
  } else {
    stop(
      "No from/to or Gene1/Gene2 columns were found ",
      "in the PPI edge table."
    )
  }
}

if (!"log2FoldChange" %in% names(ppi_nodes)) {
  stop(
    "The PPI node table does not contain log2FoldChange."
  )
}

if (!"STRING_score" %in% names(ppi_edges)) {
  score_column <- intersect(
    c(
      "combined_score",
      "score",
      "weight"
    ),
    names(ppi_edges)
  )[1]

  if (is.na(score_column)) {
    ppi_edges$STRING_score <- 1
  } else {
    ppi_edges$STRING_score <- safe_numeric(
      ppi_edges[[score_column]]
    )
  }
}

ppi_nodes <- ppi_nodes %>%
  transmute(
    Gene = as.character(Gene),
    log2FoldChange = safe_numeric(log2FoldChange),
    q_value = if ("q_value" %in% names(ppi_nodes)) {
      safe_numeric(q_value)
    } else if ("padj" %in% names(ppi_nodes)) {
      safe_numeric(padj)
    } else {
      NA_real_
    },
    Regulation = normalise_regulation(
      if ("Regulation" %in% names(ppi_nodes)) {
        Regulation
      } else {
        NA_character_
      },
      log2FoldChange
    )
  ) %>%
  filter(
    !is.na(Gene),
    Gene != ""
  ) %>%
  distinct(
    Gene,
    .keep_all = TRUE
  )

ppi_edges <- ppi_edges %>%
  transmute(
    from = as.character(from),
    to = as.character(to),
    STRING_score = safe_numeric(STRING_score)
  ) %>%
  filter(
    !is.na(from),
    !is.na(to),
    from != "",
    to != "",
    from != to,
    from %in% ppi_nodes$Gene,
    to %in% ppi_nodes$Gene
  ) %>%
  mutate(
    edge_key = if_else(
      from < to,
      paste(from, to, sep = "__"),
      paste(to, from, sep = "__")
    )
  ) %>%
  arrange(
    desc(STRING_score)
  ) %>%
  distinct(
    edge_key,
    .keep_all = TRUE
  ) %>%
  select(
    from,
    to,
    STRING_score
  )

g_ppi_all <- graph_from_data_frame(
  d = ppi_edges,
  directed = FALSE,
  vertices = ppi_nodes %>%
    rename(name = Gene)
)

g_ppi_all <- simplify(
  g_ppi_all,
  remove.multiple = TRUE,
  remove.loops = TRUE,
  edge.attr.comb = list(
    STRING_score = "max",
    "ignore"
  )
)

V(g_ppi_all)$Degree_global <- degree(
  g_ppi_all
)

# ------------------------------------------------------------
# 6. Build the two simplified PPI functional subnetworks
# ------------------------------------------------------------
build_module_graph <- function(
    candidate_genes,
    module_name,
    max_nodes = 18,
    min_nodes = 4) {

  present_genes <- intersect(
    candidate_genes,
    V(g_ppi_all)$name
  )

  if (length(present_genes) == 0) {
    warning(
      "No candidate genes were found for module: ",
      module_name
    )

    return(
      make_empty_graph()
    )
  }

  module_graph <- induced_subgraph(
    g_ppi_all,
    vids = V(g_ppi_all)[
      name %in% present_genes
    ]
  )

  if (vcount(module_graph) > 0) {
    V(module_graph)$Degree_module <- degree(
      module_graph
    )

    connected_names <- V(module_graph)$name[
      V(module_graph)$Degree_module > 0
    ]

    module_graph <- induced_subgraph(
      module_graph,
      vids = V(module_graph)[
        name %in% connected_names
      ]
    )
  }

  if (vcount(module_graph) > max_nodes) {
    module_degree <- degree(
      module_graph
    )

    selected_names <- names(
      sort(
        module_degree,
        decreasing = TRUE
      )
    )[seq_len(max_nodes)]

    module_graph <- induced_subgraph(
      module_graph,
      vids = V(module_graph)[
        name %in% selected_names
      ]
    )

    if (vcount(module_graph) > 0) {
      connected_names <- V(module_graph)$name[
        degree(module_graph) > 0
      ]

      module_graph <- induced_subgraph(
        module_graph,
        vids = V(module_graph)[
          name %in% connected_names
        ]
      )
    }
  }

  if (vcount(module_graph) < min_nodes) {
    warning(
      "Only ",
      vcount(module_graph),
      " connected genes were available for ",
      module_name,
      ". Review the module candidate list if needed."
    )
  }

  if (vcount(module_graph) > 0) {
    V(module_graph)$Degree_module <- degree(
      module_graph
    )
    V(module_graph)$Module <- module_name
    V(module_graph)$Label <- V(module_graph)$name
  }

  module_graph
}

g_dna_mitosis <- build_module_graph(
  candidate_genes = DNA_MITOSIS_CANDIDATES,
  module_name = "DNA replication-mitosis",
  max_nodes = MAX_PPI_NODES_PER_MODULE,
  min_nodes = MIN_PPI_NODES_PER_MODULE
)

g_rna_ribosome <- build_module_graph(
  candidate_genes = RNA_RIBOSOME_CANDIDATES,
  module_name = "RNA processing-ribosome biogenesis",
  max_nodes = MAX_PPI_NODES_PER_MODULE,
  min_nodes = MIN_PPI_NODES_PER_MODULE
)

# ------------------------------------------------------------
# 7. Read and standardise TF data
# ------------------------------------------------------------
if (!is.na(tf_edge_file)) {
  tf_edges <- read.delim(
    tf_edge_file,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    fileEncoding = "UTF-8"
  )
} else {
  tf_edges <- tf_workbook_data$TF_target_edges
}

if (!is.na(central_tf_file)) {
  central_tf_nodes <- read.csv(
    central_tf_file,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    fileEncoding = "UTF-8"
  )
} else {
  central_tf_nodes <- tf_workbook_data$Central_TF_nodes
}

required_tf_edge_columns <- c(
  "TF_id",
  "TF_up_down",
  "Target",
  "Target_up_down"
)

missing_tf_edge_columns <- setdiff(
  required_tf_edge_columns,
  names(tf_edges)
)

if (length(missing_tf_edge_columns) > 0) {
  stop(
    "Missing columns in the TF edge table: ",
    paste(
      missing_tf_edge_columns,
      collapse = ", "
    )
  )
}

tf_edges <- tf_edges %>%
  transmute(
    TF_id = as.character(TF_id),
    TF_direction = normalise_regulation(
      TF_up_down,
      if ("TF_log2FoldChange" %in% names(tf_edges)) {
        TF_log2FoldChange
      } else {
        NA_real_
      }
    ),
    TF_log2FoldChange = if ("TF_log2FoldChange" %in% names(tf_edges)) {
      safe_numeric(TF_log2FoldChange)
    } else {
      NA_real_
    },
    Target = as.character(Target),
    Target_direction = normalise_regulation(
      Target_up_down,
      if ("Target_log2FoldChange" %in% names(tf_edges)) {
        Target_log2FoldChange
      } else {
        NA_real_
      }
    ),
    Target_log2FoldChange = if ("Target_log2FoldChange" %in% names(tf_edges)) {
      safe_numeric(Target_log2FoldChange)
    } else {
      NA_real_
    },
    Target_padj = if ("Target_padj" %in% names(tf_edges)) {
      safe_numeric(Target_padj)
    } else {
      NA_real_
    },
    Function = if ("Function" %in% names(tf_edges)) {
      as.character(Function)
    } else {
      NA_character_
    }
  ) %>%
  filter(
    !is.na(TF_id),
    TF_id != "",
    !is.na(Target),
    Target != ""
  ) %>%
  distinct(
    TF_id,
    Target,
    .keep_all = TRUE
  )

computed_tf_degree <- tf_edges %>%
  count(
    TF_id,
    name = "Computed_degree"
  )

tf_metadata_from_edges <- tf_edges %>%
  group_by(TF_id) %>%
  summarise(
    TF_direction_edges = first(
      TF_direction
    ),
    TF_log2FoldChange_edges = first(
      TF_log2FoldChange
    ),
    .groups = "drop"
  )

if (!"TF_id" %in% names(central_tf_nodes)) {
  stop(
    "The central TF table does not contain TF_id."
  )
}

central_tf_nodes <- central_tf_nodes %>%
  transmute(
    TF_id = as.character(TF_id),
    Degree = if ("Degree" %in% names(central_tf_nodes)) {
      safe_numeric(Degree)
    } else {
      NA_real_
    },
    TF_direction = normalise_regulation(
      if ("TF_up_down" %in% names(central_tf_nodes)) {
        TF_up_down
      } else {
        NA_character_
      },
      if ("TF_log2FoldChange" %in% names(central_tf_nodes)) {
        TF_log2FoldChange
      } else {
        NA_real_
      }
    ),
    TF_log2FoldChange = if ("TF_log2FoldChange" %in% names(central_tf_nodes)) {
      safe_numeric(TF_log2FoldChange)
    } else {
      NA_real_
    }
  ) %>%
  full_join(
    computed_tf_degree,
    by = "TF_id"
  ) %>%
  full_join(
    tf_metadata_from_edges,
    by = "TF_id"
  ) %>%
  mutate(
    Degree = coalesce(
      Degree,
      safe_numeric(Computed_degree)
    ),
    TF_direction = case_when(
      !is.na(TF_direction) & TF_direction != "Unknown" ~ TF_direction,
      TRUE ~ TF_direction_edges
    ),
    TF_log2FoldChange = coalesce(
      TF_log2FoldChange,
      TF_log2FoldChange_edges
    )
  ) %>%
  select(
    TF_id,
    Degree,
    TF_direction,
    TF_log2FoldChange
  ) %>%
  distinct(
    TF_id,
    .keep_all = TRUE
  )

selected_tf_nodes <- central_tf_nodes %>%
  filter(
    TF_id %in% SELECTED_TFS
  )

missing_selected_tfs <- setdiff(
  SELECTED_TFS,
  selected_tf_nodes$TF_id
)

if (length(missing_selected_tfs) > 0) {
  stop(
    "The following requested TFs were not found: ",
    paste(
      missing_selected_tfs,
      collapse = ", "
    )
  )
}

# ------------------------------------------------------------
# 9. Select representative TF-target edges for Panel C
# ------------------------------------------------------------
selected_edge_pool <- tf_edges %>%
  filter(
    TF_id %in% SELECTED_TFS
  ) %>%
  group_by(Target) %>%
  mutate(
    Target_shared_degree = n_distinct(
      TF_id
    )
  ) %>%
  ungroup() %>%
  mutate(
    Priority_target = Target %in% PRIORITY_TARGETS,
    Abs_target_log2FC = abs(
      Target_log2FoldChange
    )
  )

selected_tf_target_edges <- selected_edge_pool %>%
  group_by(TF_id) %>%
  arrange(
    desc(Priority_target),
    desc(Target_shared_degree),
    desc(Abs_target_log2FC),
    Target_padj,
    Target,
    .by_group = TRUE
  ) %>%
  slice_head(
    n = TARGETS_PER_TF
  ) %>%
  ungroup() %>%
  distinct(
    TF_id,
    Target,
    .keep_all = TRUE
  )

if (nrow(selected_tf_target_edges) == 0) {
  stop(
    "No representative TF-target edges were selected."
  )
}

write.csv(
  selected_tf_target_edges,
  file.path(
    OUTPUT_DIR,
    "Figure5_panel_C_selected_TF_target_edges.csv"
  ),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

even_positions <- function(n) {
  if (n <= 0) {
    return(numeric(0))
  }

  if (n == 1) {
    return(0.5)
  }

  seq(
    1,
    0,
    length.out = n
  )
}

tf_nodes_C <- selected_tf_nodes %>%
  mutate(
    TF_order = match(
      TF_id,
      SELECTED_TFS
    )
  ) %>%
  arrange(TF_order) %>%
  mutate(
    name = paste0(
      "TF::",
      TF_id
    ),
    Label = TF_id,
    Node_type = "TF",
    Direction = TF_direction,
    Out_degree = Degree,
    Shared_degree = NA_real_,
    x = 0,
    y = even_positions(n()),
    Node_size = scales::rescale(
      log10(
        Degree + 1
      ),
      to = c(
        7.5,
        11
      )
    )
  )

target_nodes_C <- selected_tf_target_edges %>%
  group_by(Target) %>%
  summarise(
    Direction = first(
      Target_direction
    ),
    Shared_degree = n_distinct(
      TF_id
    ),
    Abs_log2FC = max(
      Abs_target_log2FC,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  arrange(
    desc(Shared_degree),
    desc(Abs_log2FC),
    Target
  ) %>%
  mutate(
    name = paste0(
      "TG::",
      Target
    ),
    Label = Target,
    Node_type = "Target",
    Out_degree = NA_real_,
    x = 1,
    y = even_positions(n()),
    Node_size = pmin(
      7.0,
      4.2 + Shared_degree * 0.9
    )
  )

nodes_C <- bind_rows(
  tf_nodes_C %>%
    select(
      name,
      Label,
      Node_type,
      Direction,
      Out_degree,
      Shared_degree,
      x,
      y,
      Node_size
    ),
  target_nodes_C %>%
    select(
      name,
      Label,
      Node_type,
      Direction,
      Out_degree,
      Shared_degree,
      x,
      y,
      Node_size
    )
)

# ------------------------------------------------------------
# 11. Export data supporting the main figure
# ------------------------------------------------------------
extract_module_nodes <- function(
    graph_object,
    module_name) {

  if (vcount(graph_object) == 0) {
    return(
      data.frame()
    )
  }

  as_data_frame(
    graph_object,
    what = "vertices"
  ) %>%
    as.data.frame() %>%
    rename(
      Gene = name
    ) %>%
    mutate(
      Module = module_name
    )
}

extract_module_edges <- function(
    graph_object,
    module_name) {

  if (ecount(graph_object) == 0) {
    return(
      data.frame()
    )
  }

  as_data_frame(
    graph_object,
    what = "edges"
  ) %>%
    as.data.frame() %>%
    mutate(
      Module = module_name
    )
}

module_nodes_export <- bind_rows(
  extract_module_nodes(
    g_dna_mitosis,
    "DNA replication-mitosis"
  ),
  extract_module_nodes(
    g_rna_ribosome,
    "RNA processing-ribosome biogenesis"
  )
)

module_edges_export <- bind_rows(
  extract_module_edges(
    g_dna_mitosis,
    "DNA replication-mitosis"
  ),
  extract_module_edges(
    g_rna_ribosome,
    "RNA processing-ribosome biogenesis"
  )
)

write.csv(
  module_nodes_export,
  file.path(
    OUTPUT_DIR,
    "Figure5_panel_A_module_nodes.csv"
  ),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

write.csv(
  module_edges_export,
  file.path(
    OUTPUT_DIR,
    "Figure5_panel_A_module_edges.csv"
  ),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

write.csv(
  selected_tf_nodes,
  file.path(
    OUTPUT_DIR,
    "Figure5_panel_B_selected_TFs.csv"
  ),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)


# Figure geometry in millimetres. Use the same drawing functions for raster,
# PDF, and editable PowerPoint exports.
width <- 167.64
height <- 139.70
layout <- data.frame(tag = c("A", "B", "C", "Legend"),
  x = c(0, 0, 69, 0), y = c(0, 71, 71, 131),
  w = c(width, 65, width - 69, width), h = c(67, 60, 60, height - 131))
mm <- function(x) unit(x, "mm")
pt_to_mm <- function(x) x * 25.4 / 72
direction_colors <- c(Up = UP_COLOUR, Down = DOWN_COLOUR, Unknown = UNKNOWN_COLOUR)
direction_labels <- c(Up = "Upregulated in tumor", Down = "Downregulated in tumor",
                      Unknown = "Direction unavailable")
directions_present <- unique(c(module_nodes_export$Regulation, nodes_C$Direction))
ink <- "#17222D"
text_at <- function(label, x, y, size = 7, face = "plain", just = "centre", col = "black") {
  grid.text(label, mm(x), unit(1, "npc") - mm(y), just = just,
            gp = gpar(fontfamily = BASE_FONT, fontsize = size, fontface = face, col = col))
}
lines_at <- function(x, y, end_x, end_y, col, lwd) {
  grid.segments(mm(x), unit(1, "npc") - mm(y), mm(end_x), unit(1, "npc") - mm(end_y),
                gp = gpar(col = col, lwd = lwd))
}
panel_heading <- function(tag, title) {
  text_at(tag, 0.7, 0.7, 10, "bold", c("left", "top"))
  text_at(title, 6, 2.85, 7, "bold", "left")
}

draw_subnetwork <- function(graph, center, heading) {
  text_at(heading, center, 9, 7, "bold")
  n <- vcount(graph)
  if (!n) {
    text_at("No connected candidates", center, 37)
    return(invisible(NULL))
  }
  # Place the nodes on a ring and labels outside it for a legible view of
  # the dense induced subgraph. Keep the original node and edge selection.
  layout_matrix <- layout_with_fr(graph, niter = 1000)
  centered <- sweep(layout_matrix, 2, colMeans(layout_matrix))
  vertex_order <- order(atan2(centered[, 2], centered[, 1]), V(graph)$name)
  angle <- numeric(n)
  angle[vertex_order] <- 2 * pi * (seq_len(n) - 0.24) / n
  x <- center + 22 * cos(angle)
  y <- 38 + 22 * sin(angle)
  ends <- as_edgelist(graph, names = FALSE)
  opacity <- scales::rescale(E(graph)$STRING_score, to = c(0.18, 0.47))
  opacity[!is.finite(opacity)] <- 0.30
  lines_at(x[ends[, 1]], y[ends[, 1]], x[ends[, 2]], y[ends[, 2]],
           scales::alpha("#8794A1", opacity), 0.44)
  radius <- scales::rescale(degree(graph), to = c(1.05, 1.68))
  grid.circle(mm(x), unit(1, "npc") - mm(y), mm(radius),
              gp = gpar(fill = direction_colors[V(graph)$Regulation], col = ink, lwd = 0.45))

  # Stack short horizontal labels along each side, with an explicit
  # minimum gap. Leaders attach each label to its own node.
  for (side in c(-1, 1)) {
    i <- which(cos(angle) * side > 0)
    if (!length(i)) next
    i <- i[order(y[i])]
    preferred_y <- 38 + 24 * sin(angle[i])
    label_y <- preferred_y
    for (j in seq_along(i)[-1L]) label_y[j] <- max(label_y[j], label_y[j-1L] + pt_to_mm(10))
    label_y <- label_y - mean(label_y - preferred_y)
    label_x <- x[i] + side * (radius[i] + 2.2)
    lines_at(x[i] + side * radius[i], y[i], label_x - side * 0.6, label_y, "#647383", 0.46)
    text_at(V(graph)$name[i], label_x, label_y, 7, "italic",
            if (side < 0) "right" else "left")
  }
}

panel_B_data <- selected_tf_nodes %>%
  mutate(TF_id = factor(TF_id, levels = rev(SELECTED_TFS)),
         Direction = coalesce(TF_direction, "Unknown"))
if (any(!is.finite(panel_B_data$Degree) | panel_B_data$Degree < 0)) {
  stop("Panel B requires a finite, nonnegative out-degree for each selected TF.")
}
plot_B <- ggplot(panel_B_data, aes(x = Degree, y = TF_id, fill = Direction)) +
  geom_col(width = 0.60) +
  geom_text(aes(label = scales::comma(Degree)), hjust = -0.15,
            size = 7 / ggplot2::.pt, family = BASE_FONT) +
  scale_fill_manual(values = direction_colors, guide = "none") +
  scale_x_continuous(limits = c(0, max(1, panel_B_data$Degree) * 1.25),
    breaks = scales::breaks_extended(n = 4), labels = scales::label_comma(),
    expand = expansion(mult = 0)) +
  labs(x = "Out-degree (number of predicted targets)", y = NULL) +
  theme_classic(base_family = BASE_FONT, base_size = 7) +
  theme(axis.title.x = element_text(size = 7, face = "bold", margin = margin(t = 1, unit = "mm")),
    axis.text.x = element_text(size = 6, colour = "black"),
    axis.text.y = element_text(size = 7, face = "italic", colour = "black"),
    axis.ticks.y = element_blank(), axis.line.y = element_blank(),
    axis.line = element_line(linewidth = 0.13, colour = "black"),
    axis.ticks = element_line(linewidth = 0.13, colour = "black"),
    axis.ticks.length = mm(1),
    plot.margin = margin(0, 1.5, 1, 1, unit = "mm"))

draw_tf_network <- function() {
  text_at("Selected TFs", 15, 9, 7, "bold")
  text_at("Representative targets", 78, 9, 7, "bold")
  tf <- nodes_C[nodes_C$Node_type == "TF", ]
  tg <- nodes_C[nodes_C$Node_type == "Target", ]
  ty <- 54 - 39 * tf$y
  gy <- 51 - 33 * tg$y
  start <- match(selected_tf_target_edges$TF_id, tf$Label)
  end <- match(selected_tf_target_edges$Target, tg$Label)
  target_x <- 75
  # Neutral links encode a database association. Source and target columns
  # communicate direction without implying activation or repression.
  lines_at(rep(16, length(start)), ty[start], rep(target_x, length(end)),
           gy[end], "#80909FC6", 0.62)
  grid.circle(mm(16), unit(1, "npc") - mm(ty), mm(tf$Node_size / 6.1),
              gp = gpar(fill = direction_colors[tf$Direction], col = ink, lwd = 0.50))
  grid.rect(mm(target_x), unit(1, "npc") - mm(gy), mm(tg$Node_size / 2.7), mm(tg$Node_size / 2.7),
            gp = gpar(fill = direction_colors[tg$Direction], col = ink, lwd = 0.50))
  text_at(tf$Label, 12.8, ty, 7, "italic", "right")
  text_at(tg$Label, target_x + 3.2, gy, 7, "italic", "left")
}

draw_panel <- function(tag) {
  if (tag == "A") {
    panel_heading("A", "Representative PPI subnetworks")
    draw_subnetwork(g_dna_mitosis, width / 4, "DNA replication and mitosis")
    draw_subnetwork(g_rna_ribosome, width * 3 / 4, "RNA processing and ribosome biogenesis")
  } else if (tag == "B") {
    panel_heading("B", "Out-degree of selected TFs")
    print(plot_B, newpage = FALSE,
      vp = viewport(x = 0, y = unit(1, "npc") - mm(6), width = unit(1, "npc"),
                    height = mm(54), just = c("left", "top")))
  } else if (tag == "C") {
    panel_heading("C", "Representative TF-target associations")
    draw_tf_network()
  } else {
    keys <- names(direction_colors)[names(direction_colors) %in% directions_present]
    x <- width / 2 - length(keys) * 38 / 2 + (seq_along(keys) - 1) * 38
    grid.rect(mm(x), unit(0.55, "npc"), mm(2.8), mm(2.8),
              gp = gpar(fill = direction_colors[keys], col = ink, lwd = 0.45))
    grid.text(direction_labels[keys], mm(x + 2.5), unit(0.55, "npc"), just = "left",
              gp = gpar(fontfamily = BASE_FONT, fontsize = 7))
  }
}

draw_figure <- function() {
  grid.newpage()
  for (i in seq_len(nrow(layout))) {
    pos <- layout[i, ]
    pushViewport(viewport(x = mm(pos$x), y = unit(1, "npc") - mm(pos$y),
                          width = mm(pos$w), height = mm(pos$h), just = c("left", "top")))
    draw_panel(pos$tag)
    popViewport()
  }
}

legend <- paste(
  "Figure 5. Representative protein-protein interaction (PPI) and transcription factor (TF) networks.",
  "(A) STRING subnetworks for DNA replication and mitosis, and for RNA processing and ribosome biogenesis.",
  "Node size reflects degree within each subnetwork, and darker edges indicate higher STRING confidence scores.",
  "(B) Out-degree is the number of distinct predicted target genes linked to each selected TF in the source network.",
  "(C) Selected database-derived TF-target associations. Circles represent TFs and squares represent targets.",
  "Circle size reflects TF out-degree, and square size reflects the number of TFs linked to each target in the displayed network.",
  "Orange and blue indicate higher and lower expression in tumors relative to matched adjacent non-tumor tissue, respectively.",
  if ("Unknown" %in% directions_present) "Gray nodes indicate unavailable expression direction." else NULL,
  "Out-degree describes network connectivity. The links represent candidate associations."
)
writeLines(legend, file.path(OUTPUT_DIR, "Figure5_legend.txt"))

network_summary <- data.frame(
  Network = c("PPI source", "DNA replication and mitosis", "RNA processing and ribosome biogenesis",
              "TF source", "Displayed TF-target associations"),
  Nodes = c(vcount(g_ppi_all), vcount(g_dna_mitosis), vcount(g_rna_ribosome),
            n_distinct(c(tf_edges$TF_id, tf_edges$Target)), nrow(nodes_C)),
  Edges = c(ecount(g_ppi_all), ecount(g_dna_mitosis), ecount(g_rna_ribosome),
            nrow(tf_edges), nrow(selected_tf_target_edges)),
  TFs = c(NA, NA, NA, n_distinct(tf_edges$TF_id), n_distinct(selected_tf_target_edges$TF_id)),
  Targets = c(NA, NA, NA, n_distinct(tf_edges$Target), n_distinct(selected_tf_target_edges$Target))
)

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
save_formats("Figure5_WJGO", width, height, draw_figure)

export_pptx <- function() {
  doc <- officer::read_pptx()
  layouts <- officer::layout_summary(doc)
  blank <- layouts[layouts$layout == "Blank", ]
  doc <- officer::add_slide(doc, layout = blank$layout[1], master = blank$master[1])
  for (i in seq_len(nrow(layout))) {
    pos <- layout[i, ]
    loc <- officer::ph_location(left = pos$x / 25.4, top = pos$y / 25.4,
      width = pos$w / 25.4, height = pos$h / 25.4, newlabel = paste("Figure 5", pos$tag))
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
  zip::zipr(file.path(OUTPUT_DIR, "Figure5_WJGO_editable.pptx"),
    list.files(folder, all.files = TRUE, no.. = TRUE), root = folder, include_directories = FALSE)
}
export_pptx()

# Preserve the supplementary network output. The original script drew the
# largest connected component, which is now named explicitly.
if (isTRUE(GENERATE_SUPPLEMENTARY_FULL_PPI)) {
  cc <- components(g_ppi_all)
  g_largest <- induced_subgraph(g_ppi_all, which(cc$membership == which.max(cc$csize)))
  V(g_largest)$Degree <- degree(g_largest)
  V(g_largest)$Label <- ifelse(rank(-degree(g_largest), ties.method = "first") <= 20,
                              V(g_largest)$name, "")
  set.seed(123)
  xy <- tryCatch(layout_with_lgl(g_largest, maxiter = 150),
                 error = function(e) layout_nicely(g_largest))
  supplement_layout <- create_layout(as_tbl_graph(g_largest),
    layout = "manual", x = xy[, 1], y = xy[, 2])
  supplement_layout$Size <- scales::rescale(log1p(supplement_layout$Degree), to = c(0.20, 1.30))
  supplementary_plot <- ggraph(supplement_layout) +
    geom_edge_link0(edge_colour = "#7F8C96", edge_alpha = 0.12, edge_width = 0.10) +
    geom_node_point(aes(colour = log2FoldChange, size = Size), alpha = 0.80) +
    geom_node_text(aes(label = Label), repel = TRUE, seed = 123, size = 6.5 / ggplot2::.pt,
      family = BASE_FONT, fontface = "italic", max.overlaps = Inf, max.iter = 30000,
      segment.size = 0.13, box.padding = mm(1.4), point.padding = mm(0.5),
      force = 5, force_pull = 0.22, max.time = 3, bg.color = "white", bg.r = 0.12) +
    scale_colour_gradient2(low = DOWN_COLOUR, mid = "grey94", high = UP_COLOUR,
      midpoint = 0, name = expression(log[2]~"fold change")) +
    scale_size_identity() +
    coord_equal(clip = "off", expand = TRUE) +
    labs(title = "Largest connected component of the PPI network",
      subtitle = sprintf("%s proteins, %s associations", scales::comma(vcount(g_largest)),
        scales::comma(ecount(g_largest)))) +
    theme_void(base_family = BASE_FONT, base_size = 7) +
    theme(plot.title = element_text(size = 10, face = "bold", margin = margin(b = 3)),
          legend.position = "right", plot.margin = margin(6, 7, 5, 7, unit = "mm"))
  save_formats("Supplementary_Figure_S5_PPI", width, 127, function() print(supplementary_plot))
  s5_legend <- paste(
    "Supplementary Figure S5. Largest connected component of the STRING protein-protein interaction network.",
    sprintf("The component includes %s proteins and %s database associations.",
      scales::comma(vcount(g_largest)), scales::comma(ecount(g_largest))),
    "Node size reflects degree. Node color shows the tumor versus matched adjacent non-tumor log2 fold change.",
    "The 20 highest-degree proteins are labeled."
  )
  writeLines(s5_legend, file.path(OUTPUT_DIR, "Supplementary_Figure_S5_legend.txt"))
  network_summary <- bind_rows(network_summary,
    data.frame(Network = "PPI largest connected component", Nodes = vcount(g_largest), Edges = ecount(g_largest),
      TFs = NA_integer_, Targets = NA_integer_))
}
write.csv(network_summary, file.path(OUTPUT_DIR, "Figure5_network_summary.csv"), row.names = FALSE, na = "")
capture.output(sessionInfo(), file = file.path(OUTPUT_DIR, "Figure5_sessionInfo.txt"))
print(network_summary)
message("Figure 5 saved in ", OUTPUT_DIR)
if (interactive()) draw_figure()
