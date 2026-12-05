#!/usr/bin/env Rscript
file_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
root <- dirname(normalizePath(sub("^--file=", "", file_argument[[1L]]),
                              winslash = "/", mustWork = TRUE))
args <- commandArgs(TRUE)
figures <- paste0("Figure", 2:8)
if (!length(args) || any(!args %in% c(figures, "all"))) {
  stop("Usage: Rscript run_figure.R Figure3 [Figure4 ...] or Rscript run_figure.R all",
       call. = FALSE)
}
requested <- if ("all" %in% args) figures else unique(args)
input <- function(...) file.path(root, "inputs", ...)
script <- function(...) file.path(root, "scripts", ...)
result_root <- Sys.getenv("CRC_RESULTS_DIR", unset = file.path(root, "results"))
count_file <- Sys.getenv("CRC_FIGURE2_COUNTS", unset = input("Figure2", "raw_counts.xls"))
if ("Figure2" %in% requested && !file.exists(count_file)) {
  stop("Figure 2 needs the original paired count matrix. Set CRC_FIGURE2_COUNTS or see README.md.",
       call. = FALSE)
}

rscript_name <- if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript"
rscript <- file.path(R.home("bin"), rscript_name)
# Supply existing project libraries explicitly. Child processes skip local startup profiles.
Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
for (figure in requested) {
  out <- file.path(result_root, figure)
  specification <- switch(
    figure,
    Figure2 = list(args = c(script("Figure2_WJGO_v2.R"), count_file, "-", out)),
    Figure3 = list(args = c(script("Figure3_WJGO_v2.R"),
                            input(figure, "Sichuan_GSE50760_all_overlapping_genes.csv"),
                            out, input(figure, "Sichuan_DEGs_overlap_all_measurable_GSE44076_genes.csv"))),
    Figure4 = list(args = script("Figure4_WJGO.R"),
                   env = list(FIGURE4_DEG_ROOT = input(figure), FIGURE4_GSEA_ROOT = input(figure),
                              FIGURE4_OUTPUT_DIR = out)),
    Figure5 = list(args = script("Figure5_WJGO.R"),
                   env = list(FIGURE5_PPI_ROOT = input(figure, "ppi"), FIGURE5_TF_ROOT = input(figure, "tf"),
                              FIGURE5_OUTPUT_DIR = out)),
    Figure6 = list(args = script("Figure6_WJGO.R"),
                   env = list(FIGURE6_ROOT = input(figure), FIGURE6_OUTPUT_DIR = out)),
    Figure7 = list(args = c(script("Figure7_WJGO.R"),
                            input(figure, "Supplementary_Table_S11_WGCNA_results_checked.xlsx"),
                            out, "manuscript")),
    Figure8 = list(args = c(script("Figure8", "Figure8_WJGO.R"), out))
  )
  if (length(specification$env)) do.call(Sys.setenv, specification$env)
  message("Running ", figure)
  status <- system2(rscript, c("--vanilla", shQuote(specification$args)))
  if (status != 0L) stop(figure, " failed with exit code ", status, call. = FALSE)
}
