#!/usr/bin/env Rscript
# ============================================================================
#  Visualization wrapper : mosquito pySCENIC results
# ============================================================================
#  Reuses the fly driver in Scenic_plot_fly.R (ana_scenic / rss_plot /
#  heatmap_plot from Scenic_plotV.R) with the mosquito metadata column.
#
#  Usage:
#    Rscript code/R/plotting/Scenic_plot_mosquito.R \
#      --qs output_mosquito/scenic_mosquito.qs \
#      --out output_mosquito \
#      --group-by mosquito_major_annotation
# ============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(qs)
  library(tictoc)
  library(ggplot2)
  library(dplyr)
  library(grid)
})

script_file <- sub("^--file=", "",
                   grep("^--file=", commandArgs(FALSE), value = TRUE))
script_dir <- if (length(script_file) > 0L) {
  dirname(normalizePath(script_file[1]))
} else {
  getwd()
}

source(local({
  cand <- c(file.path(script_dir, "Scenic_plot_fly.R"),
            file.path(Sys.getenv("REGULON_NEW_ROOT",
                                 "/data/home/shimw/SIBE_2/regulon_new"),
                      "code/R/plotting/Scenic_plot_fly.R"))
  hit <- cand[file.exists(cand)]
  if (!length(hit)) stop("cannot locate Scenic_plot_fly.R; set REGULON_NEW_ROOT")
  hit[1]
}))

if (sys.nframe() == 0L) {
  get_arg <- function(flag, default = NULL) {
    args <- commandArgs(trailingOnly = TRUE)
    hit <- which(args == flag)
    if (length(hit) == 0L) return(default)
    if (hit[1] == length(args)) stop("Missing value after ", flag)
    args[hit[1] + 1L]
  }

  qs_path  <- get_arg("--qs", "output_mosquito/scenic_mosquito.qs")
  out_dir  <- get_arg("--out", dirname(qs_path))
  group_by <- get_arg("--group-by", "mosquito_major_annotation")
  topN     <- as.integer(get_arg("--topN", 10))
  top_s    <- as.integer(get_arg("--top-s", 3))

  run_fly_scenic_plots(
    qs_path  = qs_path,
    out_dir  = out_dir,
    group_by = group_by,
    topN     = topN,
    top_s    = top_s
  )
}
