# ============================================================
# Figure 4. Representative direction-specific enrichment and GSEA
#
# Panels:
#   A: Gene Ontology
#   B: KEGG
#   C: Reactome
#   D: WikiPathways
#   E: DNA replication GSEA
#   F: Calcium signalling pathway GSEA
# ============================================================

# ------------------------------------------------------------
# 1. User settings
# ------------------------------------------------------------
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
}
# RStudio: click Source. Or set the FIGURE4_* environment variables below.
DEG_ROOT <- Sys.getenv("FIGURE4_DEG_ROOT", "inputs/Figure4")
GSEA_ROOT <- Sys.getenv("FIGURE4_GSEA_ROOT", "inputs/Figure4")

OUTPUT_DIR <- Sys.getenv("FIGURE4_OUTPUT_DIR", "results/Figure4")

dir.create(
  OUTPUT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

FIGURE_DPI <- 600
BASE_FONT <- "Tahoma"

UP_COLOUR   <- "#D97913"
DOWN_COLOUR <- "#2166A5"

# ------------------------------------------------------------
# 2. Check and load packages
# ------------------------------------------------------------
required_packages <- c(
  "DOSE",
  "data.table",
  "dplyr",
  "stringr",
  "ggplot2",
  "patchwork",
  "scales",
  "tibble",
  "ragg",
  "systemfonts",
  "officer",
  "rvg",
  "xml2",
  "zip",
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
  library(data.table)
  library(dplyr)
  library(stringr)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(tibble)
  library(ragg)
  library(systemfonts)
  library(grid)
})

font_table <- systemfonts::system_fonts()
tahoma <- font_table[tolower(font_table$family) == "tahoma", ]
if (!any(grepl("regular", tahoma$style, ignore.case = TRUE)) ||
    !any(grepl("bold", tahoma$style, ignore.case = TRUE))) {
  stop("Install Tahoma regular and bold before rendering Figure 4.")
}

# ------------------------------------------------------------
# 3. Helper functions for recursive file finding
# ------------------------------------------------------------
all_csv_files <- list.files(
  DEG_ROOT,
  pattern = "\\.csv$",
  recursive = TRUE,
  full.names = TRUE,
  ignore.case = TRUE
)

find_one_file <- function(
    exact_file_name,
    preferred_folder_pattern = NULL) {

  matched <- all_csv_files[
    tolower(basename(all_csv_files)) ==
      tolower(exact_file_name)
  ]

  if (length(matched) == 0) {
    stop(
      "Required file was not found:\n",
      exact_file_name,
      "\n\nSearch root:\n",
      DEG_ROOT
    )
  }

  if (
    length(matched) > 1 &&
      !is.null(preferred_folder_pattern)
  ) {
    preferred_matches <- matched[
      grepl(
        preferred_folder_pattern,
        normalizePath(
          matched,
          winslash = "/",
          mustWork = FALSE
        ),
        ignore.case = TRUE
      )
    ]

    if (length(preferred_matches) >= 1) {
      matched <- preferred_matches
    }
  }

  if (length(matched) > 1) {
    not_top5 <- matched[
      !grepl(
        "Top5",
        matched,
        ignore.case = TRUE
      )
    ]
    if (length(not_top5) >= 1) {
      matched <- not_top5
    }
  }

  if (length(matched) > 1) {
    result_folder_matches <- matched[
      grepl(
        "results",
        matched,
        ignore.case = TRUE
      )
    ]
    if (length(result_folder_matches) >= 1) {
      matched <- result_folder_matches
    }
  }

  if (length(matched) > 1) {
    file_sizes <- file.info(matched)$size
    matched <- matched[which.max(file_sizes)]
  }

  normalizePath(
    matched,
    winslash = "/",
    mustWork = TRUE
  )
}

# ------------------------------------------------------------
# 4. Locate enrichment files
# ------------------------------------------------------------
file_paths <- list(
  GO_Up = find_one_file(
    "GO_enrichment_upregulated_genes_complete.csv",
    preferred_folder_pattern = "GO_results_complete"
  ),
  GO_Down = find_one_file(
    "GO_enrichment_downregulated_genes_complete.csv",
    preferred_folder_pattern = "GO_results_complete"
  ),
  KEGG_Up = find_one_file(
    "KEGG_enrichment_upregulated_genes_complete.csv",
    preferred_folder_pattern = "KEGG_results_complete"
  ),
  KEGG_Down = find_one_file(
    "KEGG_enrichment_downregulated_genes_complete.csv",
    preferred_folder_pattern = "KEGG_results_complete"
  ),
  Reactome_Up = find_one_file(
    "Reactome_Up_enrichment_results.csv",
    preferred_folder_pattern = "Figure14_Reactome_WikiPathways_results"
  ),
  Reactome_Down = find_one_file(
    "Reactome_Down_enrichment_results.csv",
    preferred_folder_pattern = "Figure14_Reactome_WikiPathways_results"
  ),
  WikiPathways_Up = find_one_file(
    "WikiPathways_Up_enrichment_results.csv",
    preferred_folder_pattern = "Figure14_Reactome_WikiPathways_results"
  ),
  WikiPathways_Down = find_one_file(
    "WikiPathways_Down_enrichment_results.csv",
    preferred_folder_pattern = "Figure14_Reactome_WikiPathways_results"
  )
)

cat("\nEnrichment files used:\n")
for (nm in names(file_paths)) {
  cat(nm, ":\n", file_paths[[nm]], "\n\n", sep = "")
}

# ------------------------------------------------------------
# 5. Helpers for enrichment selection
# ------------------------------------------------------------
safe_numeric <- function(x) {
  suppressWarnings(as.numeric(x))
}

clean_text <- function(x) {
  x <- as.character(x)
  x <- str_replace_all(x, "[\r\n\t]+", " ")
  x <- str_replace_all(x, "\\s+", " ")
  str_trim(x)
}

normalise_ontology <- function(x) {
  x <- toupper(clean_text(x))
  case_when(
    x %in% c("BP", "BIOLOGICAL PROCESS", "BIOLOGICAL_PROCESS") ~ "BP",
    x %in% c("CC", "CELLULAR COMPONENT", "CELLULAR_COMPONENT") ~ "CC",
    x %in% c("MF", "MOLECULAR FUNCTION", "MOLECULAR_FUNCTION") ~ "MF",
    TRUE ~ x
  )
}

check_required_columns <- function(dat, required_columns, file_path) {
  missing_columns <- setdiff(required_columns, names(dat))
  if (length(missing_columns) > 0) {
    stop(
      "Missing required columns in:\n",
      file_path,
      "\nMissing columns:\n",
      paste(missing_columns, collapse = ", ")
    )
  }
}

match_any_pattern <- function(text, patterns) {
  if (length(patterns) == 0) {
    return(rep(FALSE, length(text)))
  }

  Reduce(
    `|`,
    lapply(
      patterns,
      function(p) grepl(p, text, ignore.case = TRUE)
    )
  )
}

score_term_priority <- function(term_vector, preferred_patterns) {
  term_lower <- tolower(term_vector)
  score <- rep(999L, length(term_lower))

  for (i in seq_along(preferred_patterns)) {
    hit <- grepl(preferred_patterns[i], term_lower, ignore.case = TRUE)
    score[hit & score == 999L] <- i
  }

  score
}

select_representative_subset <- function(
    dat,
    n_keep,
    preferred_patterns = character(0),
    exclude_patterns = character(0)) {

  dat <- dat %>%
    filter(
      !match_any_pattern(Term, exclude_patterns)
    ) %>%
    mutate(
      Preferred_rank = score_term_priority(
        Term,
        preferred_patterns
      ),
      Preferred_hit = Preferred_rank < 999L
    ) %>%
    arrange(
      desc(Preferred_hit),
      Preferred_rank,
      qvalue,
      desc(Count),
      Term
    ) %>%
    distinct(
      Term,
      .keep_all = TRUE
    )

  if (nrow(dat) == 0) {
    return(dat)
  }

  dat %>%
    slice_head(n = min(n_keep, nrow(dat)))
}

select_terms_by_theme_slots <- function(
    dat,
    theme_slots,
    n_keep,
    exclude_patterns = character(0),
    fill_remaining = TRUE) {

  candidates <- dat %>%
    filter(
      !match_any_pattern(Term, exclude_patterns)
    ) %>%
    arrange(
      qvalue,
      desc(Count),
      Term
    ) %>%
    distinct(
      Term,
      .keep_all = TRUE
    )

  if (nrow(candidates) == 0) {
    return(candidates)
  }

  selected_rows <- list()
  used_terms <- character(0)

  for (slot_index in seq_along(theme_slots)) {
    slot_candidates <- candidates %>%
      filter(
        !Term %in% used_terms,
        match_any_pattern(Term, theme_slots[[slot_index]])
      ) %>%
      arrange(
        qvalue,
        desc(Count),
        Term
      )

    if (nrow(slot_candidates) > 0) {
      chosen <- slot_candidates %>%
        slice_head(n = 1) %>%
        mutate(
          Selection_theme_slot = slot_index
        )

      selected_rows[[length(selected_rows) + 1L]] <- chosen
      used_terms <- c(used_terms, chosen$Term)
    }

    if (length(selected_rows) >= n_keep) {
      break
    }
  }

  selected <- if (length(selected_rows) > 0) {
    bind_rows(selected_rows)
  } else {
    candidates[0, , drop = FALSE]
  }

  number_needed <- n_keep - nrow(selected)

  if (isTRUE(fill_remaining) && number_needed > 0) {
    filler <- candidates %>%
      filter(
        !Term %in% selected$Term
      ) %>%
      slice_head(n = number_needed) %>%
      mutate(
        Selection_theme_slot = NA_integer_
      )

    selected <- bind_rows(selected, filler)
  }

  selected %>%
    slice_head(n = min(n_keep, nrow(.)))
}

# ------------------------------------------------------------
# 6. Pattern definitions for representative enrichment results
# ------------------------------------------------------------
GO_PREF <- list(
  BP = list(
    Upregulated = c(
      "cell cycle",
      "chromosome segregation",
      "dna replication",
      "nuclear division",
      "mitotic"
    ),
    Downregulated = c(
      "^regulation of membrane potential$",
      "ion transport",
      "calcium ion transport",
      "chemical synaptic transmission",
      "synaptic transmission",
      "calcium"
    )
  ),
  CC = list(
    Upregulated = c(
      "chromosomal region",
      "condensed chromosome",
      "replication fork",
      "spindle",
      "preribosome",
      "ribosome"
    ),
    Downregulated = c(
      "synaptic membrane",
      "postsynaptic membrane",
      "plasma membrane",
      "membrane"
    )
  ),
  MF = list(
    Upregulated = c(
      "cytokine activity",
      "receptor ligand activity",
      "growth factor",
      "chemokine"
    ),
    Downregulated = c(
      "ion channel",
      "gated channel",
      "monoatomic ion channel",
      "cation channel",
      "transporter activity"
    )
  )
)

GO_EXCLUDE <- list(
  BP = list(
    Upregulated = c(
      "^positive regulation of cell cycle$"
    ),
    Downregulated = c(
      "postsynaptic membrane potential"
    )
  ),
  CC = list(
    Upregulated = character(0),
    Downregulated = character(0)
  ),
  MF = list(
    Upregulated = character(0),
    Downregulated = character(0)
  )
)

GO_BP_UP_THEME_SLOTS <- list(
  c(
    "^positive regulation of cell cycle process$",
    "^regulation of cell cycle process$",
    "^cell cycle process$",
    "^cell cycle$"
  ),
  c(
    "chromosome segregation",
    "nuclear division",
    "dna replication",
    "mitotic nuclear division"
  )
)

KEGG_PREF <- list(
  Upregulated = c(
    "^cell cycle$",
    "dna replication",
    "ribosome biogenesis",
    "spliceosome",
    "rna transport",
    "mismatch repair"
  ),
  Downregulated = c(
    "calcium signaling",
    "neuroactive ligand",
    "hormone signaling",
    "cAMP",
    "cGMP",
    "gap junction",
    "circadian entrainment"
  )
)

REACTOME_PREF <- list(
  Upregulated = c(
    "^cell cycle$",
    "dna replication",
    "rRNA processing",
    "ribosome biogenesis",
    "translation",
    "rna processing"
  ),
  Downregulated = c(
    "neuronal system",
    "transmission across chemical synapses",
    "potassium channels",
    "muscle contraction",
    "cardiac conduction",
    "signal transduction",
    "g protein",
    "GPCR"
  )
)

REACTOME_UP_THEME_SLOTS <- list(
  c("^cell cycle$"),
  c("dna replication", "replication"),
  c("rrna processing", "ribosome biogenesis", "ribosome"),
  c("^rna processing", "^mrna processing", "translation", "rna metabolism")
)

REACTOME_UP_EXCLUDE <- c(
  "TP53",
  "MITF",
  "G1 Cell Cycle Arrest",
  "G2 Cell Cycle Arrest",
  "transcription of genes involved in",
  "^Mitotic$",
  "Mitotic Spindle Checkpoint",
  "Cell Cycle Checkpoints",
  "Regulation of mitotic cell cycle",
  "APC/C-mediated degradation",
  "^rRNA processing$"
)

REACTOME_DOWN_EXCLUDE <- c(
  "TP53",
  "MITF",
  "G1 Cell Cycle Arrest",
  "G2 Cell Cycle Arrest",
  "transcription of genes involved in"
)

WIKI_PREF <- list(
  Upregulated = c(
    "^cell cycle$",
    "dna replication",
    "ribosome",
    "rna"
  ),
  Downregulated = c(
    "calcium",
    "gpcr",
    "g protein",
    "ion",
    "membrane potential",
    "potassium"
  )
)

WIKI_EXCLUDE <- c(
  "adhd",
  "autism",
  "sudden infant death",
  "sids",
  "nrxn1",
  "deletion syndrome",
  "susceptibility",
  "syndrome",
  "depression",
  "cnv",
  "copy number variation",
  "copy-number variation",
  "copy number variant",
  "copy-number variant"
)

WIKI_DOWN_NON_GPCR_THEME_SLOTS <- list(
  c("calcium"),
  c("ion transport", "membrane potential", "potassium", "ion channel", "channel"),
  c("phosphodiesterase", "cyclic nucleotide", "second messenger", "signal transduction")
)

WIKI_GPCR_PATTERNS <- c("gpcr", "g protein")
WIKI_GPCR_PRIMARY_PREF <- c("^gpcrs$", "^g protein-coupled receptor", "gpcr signaling", "g protein")

# ------------------------------------------------------------
# 7. Read and standardise enrichment files
# ------------------------------------------------------------
read_go_file <- function(file_path, direction) {
  dat <- fread(
    file_path,
    data.table = FALSE,
    check.names = FALSE,
    encoding = "UTF-8"
  )

  check_required_columns(
    dat,
    c("ONTOLOGY", "ID", "Description", "Count", "qvalue"),
    file_path
  )

  tibble(
    Database = "GO",
    Direction = direction,
    Ontology = normalise_ontology(dat$ONTOLOGY),
    Term_ID = clean_text(dat$ID),
    Term = clean_text(dat$Description),
    Count = safe_numeric(dat$Count),
    qvalue = safe_numeric(dat$qvalue),
    Source_file = file_path
  )
}

read_kegg_file <- function(file_path, direction) {
  dat <- fread(
    file_path,
    data.table = FALSE,
    check.names = FALSE,
    encoding = "UTF-8"
  )

  check_required_columns(
    dat,
    c("ID", "Description", "Count", "qvalue"),
    file_path
  )

  tibble(
    Database = "KEGG",
    Direction = direction,
    Ontology = NA_character_,
    Term_ID = clean_text(dat$ID),
    Term = clean_text(dat$Description),
    Count = safe_numeric(dat$Count),
    qvalue = safe_numeric(dat$qvalue),
    Source_file = file_path
  )
}

read_pathway_file <- function(file_path, database, direction) {
  dat <- fread(
    file_path,
    data.table = FALSE,
    check.names = FALSE,
    encoding = "UTF-8"
  )

  check_required_columns(
    dat,
    c("pathway_term", "gene_count", "qvalue"),
    file_path
  )

  term_id <- if ("pathway_id" %in% names(dat)) {
    clean_text(dat$pathway_id)
  } else {
    clean_text(dat$pathway_term)
  }

  tibble(
    Database = database,
    Direction = direction,
    Ontology = NA_character_,
    Term_ID = term_id,
    Term = clean_text(dat$pathway_term),
    Count = safe_numeric(dat$gene_count),
    qvalue = safe_numeric(dat$qvalue),
    Source_file = file_path
  )
}

all_results <- bind_rows(
  read_go_file(file_paths$GO_Up, "Upregulated"),
  read_go_file(file_paths$GO_Down, "Downregulated"),
  read_kegg_file(file_paths$KEGG_Up, "Upregulated"),
  read_kegg_file(file_paths$KEGG_Down, "Downregulated"),
  read_pathway_file(file_paths$Reactome_Up, "Reactome", "Upregulated"),
  read_pathway_file(file_paths$Reactome_Down, "Reactome", "Downregulated"),
  read_pathway_file(file_paths$WikiPathways_Up, "WikiPathways", "Upregulated"),
  read_pathway_file(file_paths$WikiPathways_Down, "WikiPathways", "Downregulated")
) %>%
  filter(
    !is.na(Term),
    Term != "",
    !is.na(Count),
    !is.na(qvalue)
  ) %>%
  distinct(
    Database, Direction, Ontology, Term_ID, Term,
    .keep_all = TRUE
  )

significant_results <- all_results %>%
  filter(
    qvalue < 0.05,
    qvalue >= 0
  ) %>%
  mutate(
    minus_log10_q = -log10(pmax(qvalue, .Machine$double.xmin)),
    Direction = factor(
      Direction,
      levels = c("Upregulated", "Downregulated")
    ),
    Signed_score = if_else(
      Direction == "Upregulated",
      minus_log10_q,
      -minus_log10_q
    )
  )

# ------------------------------------------------------------
# 8. Select representative enrichment terms
# ------------------------------------------------------------
select_go_ontology <- function(ontology_name) {
  dat <- significant_results %>%
    filter(Database == "GO", Ontology == ontology_name)

  if (ontology_name == "BP") {
    up_sel <- dat %>%
      filter(Direction == "Upregulated") %>%
      select_terms_by_theme_slots(
        theme_slots = GO_BP_UP_THEME_SLOTS,
        n_keep = 2,
        exclude_patterns = GO_EXCLUDE[[ontology_name]]$Upregulated
      )
  } else {
    up_sel <- dat %>%
      filter(Direction == "Upregulated") %>%
      select_representative_subset(
        n_keep = 2,
        preferred_patterns = GO_PREF[[ontology_name]]$Upregulated,
        exclude_patterns = GO_EXCLUDE[[ontology_name]]$Upregulated
      )
  }

  down_sel <- dat %>%
    filter(Direction == "Downregulated") %>%
    select_representative_subset(
      n_keep = 2,
      preferred_patterns = GO_PREF[[ontology_name]]$Downregulated,
      exclude_patterns = GO_EXCLUDE[[ontology_name]]$Downregulated
    )

  bind_rows(up_sel, down_sel) %>%
    distinct(Term, .keep_all = TRUE)
}

go_selected <- bind_rows(
  select_go_ontology("BP"),
  select_go_ontology("CC"),
  select_go_ontology("MF")
)

kegg_selected <- bind_rows(
  significant_results %>%
    filter(Database == "KEGG", Direction == "Upregulated") %>%
    select_representative_subset(
      n_keep = 4,
      preferred_patterns = KEGG_PREF$Upregulated
    ),
  significant_results %>%
    filter(Database == "KEGG", Direction == "Downregulated") %>%
    select_representative_subset(
      n_keep = 4,
      preferred_patterns = KEGG_PREF$Downregulated
    )
) %>%
  distinct(Term, .keep_all = TRUE)

reactome_up_selected <- significant_results %>%
  filter(Database == "Reactome", Direction == "Upregulated") %>%
  select_terms_by_theme_slots(
    theme_slots = REACTOME_UP_THEME_SLOTS,
    n_keep = 4,
    exclude_patterns = REACTOME_UP_EXCLUDE
  )

reactome_down_selected <- significant_results %>%
  filter(Database == "Reactome", Direction == "Downregulated") %>%
  select_representative_subset(
    n_keep = 4,
    preferred_patterns = REACTOME_PREF$Downregulated,
    exclude_patterns = REACTOME_DOWN_EXCLUDE
  )

reactome_selected <- bind_rows(
  reactome_up_selected,
  reactome_down_selected
) %>%
  distinct(Term, .keep_all = TRUE)

wiki_up_selected <- significant_results %>%
  filter(Database == "WikiPathways", Direction == "Upregulated") %>%
  filter(!match_any_pattern(Term, WIKI_EXCLUDE)) %>%
  select_representative_subset(
    n_keep = 2,
    preferred_patterns = WIKI_PREF$Upregulated
  )

wiki_down_candidates <- significant_results %>%
  filter(Database == "WikiPathways", Direction == "Downregulated") %>%
  filter(!match_any_pattern(Term, WIKI_EXCLUDE)) %>%
  arrange(qvalue, desc(Count), Term) %>%
  distinct(Term, .keep_all = TRUE)

wiki_down_non_gpcr <- wiki_down_candidates %>%
  filter(!match_any_pattern(Term, WIKI_GPCR_PATTERNS)) %>%
  select_terms_by_theme_slots(
    theme_slots = WIKI_DOWN_NON_GPCR_THEME_SLOTS,
    n_keep = 3,
    fill_remaining = FALSE
  )

wiki_down_gpcr_primary <- wiki_down_candidates %>%
  filter(match_any_pattern(Term, WIKI_GPCR_PATTERNS)) %>%
  select_representative_subset(
    n_keep = 1,
    preferred_patterns = WIKI_GPCR_PRIMARY_PREF
  )

wiki_down_selected <- bind_rows(
  wiki_down_non_gpcr,
  wiki_down_gpcr_primary
) %>%
  distinct(Term, .keep_all = TRUE) %>%
  slice_head(n = min(4L, nrow(.)))

wiki_selected <- bind_rows(
  wiki_up_selected,
  wiki_down_selected
) %>%
  distinct(Term, .keep_all = TRUE)

selected_enrichment_terms <- bind_rows(
  go_selected,
  kegg_selected,
  reactome_selected,
  wiki_selected
)

write.csv(
  selected_enrichment_terms,
  file.path(
    OUTPUT_DIR,
    "Figure4_selected_enrichment_terms.csv"
  ),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

# ------------------------------------------------------------
# Final dimensions in millimetres. Use the same viewports for PNG and PPTX.
width <- 167.64
height <- 243.84
gap <- 4
panel_width <- (width - gap) / 2
row_height <- c(94, 69, 65.84)
panel_layout <- data.frame(
  tag = LETTERS[1:6], x = rep(c(0, panel_width + gap), 3),
  y = rep(c(0, row_height[1] + gap, sum(row_height[1:2]) + 2 * gap), each = 2),
  h = rep(row_height, each = 2)
)
legend_y <- sum(row_height) + 2 * gap
mm <- function(value) grid::unit(value, "mm")
font_size <- function(pt) pt / ggplot2::.pt

base_theme <- theme_classic(base_size = 7, base_family = BASE_FONT) +
  theme(
    text = element_text(color = "black"),
    axis.title = element_text(size = 7, face = "bold"),
    axis.text = element_text(size = 6, color = "black"),
    axis.line = element_line(linewidth = 0.13, color = "black"),
    axis.ticks = element_line(linewidth = 0.13, color = "black"),
    axis.ticks.length = mm(0.85),
    axis.title.x = element_text(margin = margin(t = 1, unit = "mm")),
    axis.title.y = element_text(margin = margin(r = 1, unit = "mm")),
    plot.margin = margin(0.5, 1, 0.5, 1, unit = "mm")
  )

plot_enrichment <- function(data, go = FALSE) {
  if (!nrow(data)) stop("An enrichment panel has no selected terms.")
  data <- data %>%
    mutate(Ontology = factor(Ontology, levels = c("BP", "CC", "MF"))) %>%
    arrange(Ontology, Direction, qvalue, desc(Count), Term) %>%
    mutate(
      key = factor(row_number(), levels = rev(row_number())),
      label = str_wrap(if_else(Database == "GO", str_to_sentence(Term), Term),
                       width = if (go) 26 else 32),
      count_label = paste0("italic(n) == ", as.integer(Count)),
      count_hjust = if_else(Direction == "Upregulated", 0, 1)
    )
  limit <- max(abs(data$Signed_score), 1)
  labels <- setNames(data$label, as.character(data$key))

  plot <- ggplot(data, aes(x = Signed_score, y = key, fill = Direction)) +
    geom_col(width = 0.56) +
    geom_vline(xintercept = 0, linewidth = 0.16, color = "black") +
    geom_text(
      aes(x = Signed_score + sign(Signed_score) * limit * 0.035,
          label = count_label, hjust = count_hjust),
      parse = TRUE, family = BASE_FONT, size = font_size(5.5)
    ) +
    scale_fill_manual(values = c(Upregulated = UP_COLOUR, Downregulated = DOWN_COLOUR),
                      guide = "none") +
    scale_y_discrete(labels = labels, expand = expansion(add = 0.65)) +
    scale_x_continuous(
      # Reserve space for count labels between blue bars and term names.
      limits = c(-1.66, 1.24) * limit, expand = expansion(mult = 0),
      breaks = scales::breaks_extended(n = 5),
      labels = function(x) format(abs(x), trim = TRUE)
    ) +
    coord_cartesian(clip = "off") +
    labs(x = expression(-log[10]*"(q value)"), y = NULL) +
    base_theme +
    theme(
      axis.text.y = element_text(size = 6, lineheight = 1, margin = margin(r = 1, unit = "mm")),
      axis.ticks.y = element_blank(),
      plot.margin = margin(0.5, 6.5, 0.5, 1, unit = "mm")
    )
  if (go) {
    plot <- plot +
      facet_grid(Ontology ~ ., scales = "free_y", space = "free_y", switch = "y") +
      theme(
        strip.placement = "outside",
        strip.background = element_blank(),
        strip.text.y.left = element_text(angle = 0, face = "bold", size = 7,
                                        margin = margin(r = 1, unit = "mm")),
        panel.spacing.y = mm(1.5)
      )
  }
  plot
}

enrichment_panels <- list(
  A = plot_enrichment(go_selected, go = TRUE),
  B = plot_enrichment(kegg_selected),
  C = plot_enrichment(reactome_selected),
  D = plot_enrichment(wiki_selected)
)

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


extract_gsea <- function(object, id, title) {
  result <- as.data.frame(object)
  result <- result[result$ID == id, , drop = FALSE]
  if (nrow(result) != 1L || !all(c("qvalue", "NES", "enrichmentScore", "pvalue") %in% names(result))) {
    stop("Missing or ambiguous GSEA results for ", id)
  }
  ranking <- object@geneList
  exponent <- object@params$exponent
  if (is.null(exponent)) exponent <- 1
  if (is.unsorted(-ranking) || any(!is.finite(ranking)) ||
      is.null(names(ranking)) || anyDuplicated(names(ranking))) {
    stop("Expected a descending finite ranking with unique gene IDs for ", id)
  }
  # Use the saved gene order, including ties. The running score uses the
  # original enrichment exponent and pathway membership.
  hit <- names(ranking) %in% object@geneSets[[id]]
  weights <- abs(ranking)^exponent
  if (!any(hit) || all(hit) || sum(weights[hit]) <= 0) stop("Invalid gene set: ", id)
  es <- cumsum(ifelse(hit, weights / sum(weights[hit]), -1 / sum(!hit)))
  peak <- if (result$NES > 0) max(es) else min(es)
  if (!is.finite(peak) || abs(peak - result$enrichmentScore) > 1e-6) {
    stop("Reconstructed enrichment score differs from the stored score for ", id)
  }
  curve <- data.frame(Rank = seq_along(ranking), Wald = as.numeric(ranking),
                      ES = as.numeric(es), Hit = hit)
  list(curve = curve, result = result, title = title)
}

gsea_panels <- list(
  E = extract_gsea(gsea_go, "GO:0006260", "DNA replication"),
  F = extract_gsea(gsea_kegg, "hsa04020", "Calcium signaling pathway")
)
gsea_summary <- bind_rows(lapply(names(gsea_panels), function(tag) {
  entry <- gsea_panels[[tag]]
  data.frame(Panel = tag, Gene_set = entry$title, ID = entry$result$ID,
    NES = entry$result$NES, Nominal_P = entry$result$pvalue,
    BH_adjusted_P = entry$result$p.adjust, qvalue = entry$result$qvalue,
    Genes_in_ranked_list = nrow(entry$curve), Hits = sum(entry$curve$Hit))
}))
write.csv(gsea_summary, file.path(OUTPUT_DIR, "Figure4_selected_GSEA_gene_sets.csv"),
          row.names = FALSE)
for (tag in names(gsea_panels)) {
  write.csv(gsea_panels[[tag]]$curve, file.path(OUTPUT_DIR, paste0("Figure4_", tag, "_curve.csv")),
            row.names = FALSE)
}

probability <- function(value, variable) {
  if (is.na(value)) return(paste0("italic(", variable, ")~\"unavailable\""))
  operator <- if (value < 0.001) "<" else "=="
  paste0("italic(", variable, ")", operator, sprintf("%.3f", max(value, 0.001)))
}

plot_gsea <- function(entry) {
  curve <- entry$curve
  result <- entry$result
  colour <- if (result$NES > 0) UP_COLOUR else DOWN_COLOUR
  x <- scale_x_continuous(limits = c(1, nrow(curve)), expand = expansion(mult = 0),
                          breaks = scales::breaks_extended(n = 4),
                          labels = scales::label_comma())
  top <- ggplot(curve, aes(Rank, ES)) +
    geom_hline(yintercept = 0, linetype = 2, linewidth = 0.15, color = "#666666") +
    geom_line(linewidth = 0.38, color = colour) +
    x + labs(x = NULL, y = "Running ES") + base_theme +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          plot.margin = margin(0.5, 2, 0, 1, unit = "mm"))
  hits <- ggplot(curve[curve$Hit, ], aes(Rank)) +
    geom_linerange(aes(ymin = 0, ymax = 1), linewidth = 0.11, color = "#263342") +
    x + scale_y_continuous(expand = expansion(mult = 0)) +
    theme_void(base_family = BASE_FONT) +
    theme(plot.margin = margin(0.6, 2, 0.6, 1, unit = "mm"))
  amplitude <- max(abs(curve$Wald))
  rank <- ggplot(curve, aes(Rank, Wald)) +
    geom_area(fill = "#C7CBD0", stat = "identity") +
    geom_hline(yintercept = 0, linewidth = 0.12, color = "#666666") +
    annotate("text", x = nrow(curve) * 0.11, y = amplitude * 0.80, label = "Tumor",
             hjust = 0, family = BASE_FONT, size = font_size(6), color = UP_COLOUR) +
    annotate("text", x = nrow(curve) * 0.90, y = -amplitude * 0.70, label = "Adjacent",
             hjust = 1, family = BASE_FONT, size = font_size(6), color = DOWN_COLOUR) +
    x + labs(x = "Rank in ordered gene list", y = "Wald statistic") + base_theme +
    theme(plot.margin = margin(0, 2, 0.5, 1, unit = "mm"))
  patchwork::wrap_plots(top, hits, rank, ncol = 1, heights = c(2.2, 0.28, 1.6))
}
gsea_plots <- lapply(gsea_panels, plot_gsea)

panel_titles <- c(A = "Gene Ontology", B = "KEGG", C = "Reactome", D = "WikiPathways",
                  E = gsea_panels$E$title, F = gsea_panels$F$title)
draw_panel <- function(tag, h) {
  grid.text(tag, mm(0.8), unit(1, "npc") - mm(0.8),
            just = c("left", "top"), gp = gpar(fontfamily = BASE_FONT, fontsize = 10, fontface = "bold"))
  grid.text(panel_titles[[tag]], mm(5), unit(1, "npc") - mm(2.8),
            just = "left", gp = gpar(fontfamily = BASE_FONT, fontsize = 7, fontface = "bold"))
  top <- 6
  plot <- enrichment_panels[[tag]]
  if (tag %in% c("E", "F")) {
    result <- gsea_panels[[tag]]$result
    subtitle <- parse(text = paste0(
      "list(NES == ", sprintf("%.3f", result$NES), ", 'Nominal'~(",
      probability(result$pvalue, "P"), "), FDR~(", probability(result$qvalue, "q"), "))"
    ))
    grid.text(subtitle, mm(5), unit(1, "npc") - mm(7.3),
              just = "left", gp = gpar(fontfamily = BASE_FONT, fontsize = 7))
    plot <- gsea_plots[[tag]]
    top <- 11
  }
  print(plot, newpage = FALSE, vp = viewport(x = mm(0), y = unit(1, "npc") - mm(top),
        width = mm(panel_width), height = mm(h - top), just = c("left", "top")))
}

draw_legend <- function() {
  colors <- c(UP_COLOUR, DOWN_COLOUR)
  labels <- c("Upregulated in tumor", "Downregulated in tumor")
  for (i in seq_along(labels)) {
    x <- width / 2 - 33 + (i - 1) * 35
    grid.rect(mm(x), unit(0.5, "npc"), mm(3), mm(2.5), gp = gpar(fill = colors[i], col = NA))
    grid.text(labels[i], mm(x + 2.6), unit(0.5, "npc"), just = "left",
              gp = gpar(fontfamily = BASE_FONT, fontsize = 7))
  }
}

draw_figure <- function() {
  grid.newpage()
  for (i in seq_len(nrow(panel_layout))) {
    pos <- panel_layout[i, ]
    pushViewport(viewport(x = mm(pos$x), y = unit(1, "npc") - mm(pos$y),
                 width = mm(panel_width), height = mm(pos$h), just = c("left", "top")))
    draw_panel(pos$tag, pos$h)
    popViewport()
  }
  pushViewport(viewport(x = 0, y = unit(1, "npc") - mm(legend_y),
                       width = mm(width), height = mm(height - legend_y), just = c("left", "top")))
  draw_legend()
  popViewport()
}

legend <- paste(
  "Figure 4. Representative pathway enrichment in paired colorectal tumor and adjacent non-tumor tissues.",
  "(A\u2013D) Enrichment of upregulated and downregulated genes in Gene Ontology (GO), Kyoto Encyclopedia of Genes and Genomes (KEGG), Reactome and WikiPathways, respectively.",
  "Bar lengths show \u2212log\u2081\u2080(q value). Orange and blue denote enrichment among tumor-upregulated and tumor-downregulated genes, respectively. The n labels give the number of genes from the corresponding list in each term.",
  "GO categories are biological process (BP), cellular component (CC) and molecular function (MF).",
  "(E, F) Gene set enrichment analysis (GSEA) of DNA replication and calcium signaling, respectively.",
  "Genes were ranked by the DESeq2 Wald statistic. Vertical ticks mark gene-set members.",
  "ES, enrichment score. NES, normalized enrichment score. FDR, false discovery rate."
)
writeLines(enc2utf8(legend), file.path(OUTPUT_DIR, "Figure4_legend.txt"), useBytes = TRUE)

render <- function(open_device, draw) {
  open_device()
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
save_formats("Figure4_WJGO", width, height, draw_figure)
save_formats("Figure4_panels_EF_GSEA_only", width, row_height[3], function() {
  grid.newpage()
  for (i in 5:6) {
    pos <- panel_layout[i, ]
    pushViewport(viewport(x = mm(pos$x), y = unit(1, "npc"),
      width = mm(panel_width), height = mm(pos$h), just = c("left", "top")))
    draw_panel(pos$tag, pos$h)
    popViewport()
  }
})
for (tag in c("E", "F")) {
  save_formats(paste0("Figure4_panel_", tag), panel_width, row_height[3], function() {
    grid.newpage()
    draw_panel(tag, row_height[3])
  })
}

export_pptx <- function() {
  doc <- officer::read_pptx()
  layouts <- officer::layout_summary(doc)
  blank <- layouts[layouts$layout == "Blank", ]
  doc <- officer::add_slide(doc, layout = blank$layout[1], master = blank$master[1])
  for (i in seq_len(nrow(panel_layout))) {
    pos <- panel_layout[i, ]
    loc <- officer::ph_location(left = pos$x / 25.4, top = pos$y / 25.4,
      width = panel_width / 25.4, height = pos$h / 25.4, newlabel = paste("Panel", pos$tag))
    doc <- officer::ph_with(doc, rvg::dml(code = draw_panel(pos$tag, pos$h),
      editable = TRUE, bg = "white"), location = loc)
  }
  loc <- officer::ph_location(left = 0, top = legend_y / 25.4, width = width / 25.4,
    height = (height - legend_y) / 25.4, newlabel = "Shared enrichment legend")
  doc <- officer::ph_with(doc, rvg::dml(code = draw_legend(), editable = TRUE, bg = "white"),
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
  zip::zipr(file.path(normalizePath(OUTPUT_DIR, winslash = "/"), "Figure4_WJGO_editable.pptx"),
    list.files(folder, all.files = TRUE, no.. = TRUE), root = folder, include_directories = FALSE)
}
export_pptx()
capture.output(sessionInfo(), file = file.path(OUTPUT_DIR, "Figure4_sessionInfo.txt"))
print(gsea_summary)
message("Figure 4 saved in ", normalizePath(OUTPUT_DIR, winslash = "/"))
if (interactive()) draw_figure()
