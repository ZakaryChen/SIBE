#!/usr/bin/env Rscript
# ============================================================================
# Figure5 RSS rank plots
# Adapted from results/TF/data/code/R/plotting/Scenic_plot_fly.R and the
# original rss_plot() in Scenic_plotV.R.
#
# Usage:
#   Rscript Figure5_RSS_rank.R
#
# Inputs:
#   ../data/fly_regulon_RSS_by_celltype.csv
#   ../data/mosquito_regulon_RSS_by_celltype.csv
#
# Outputs:
#   ../figures/fly/rss_rank_<celltype>.pdf
#   ../figures/mosquito/rss_rank_<celltype>.pdf
# ============================================================================
setwd("/data/home/caojt/SIBE_2/final_verified/Figure5-TF/")

user_lib <- path.expand("~/R/x86_64-pc-linux-gnu-library/4.4")
if (dir.exists(user_lib)) .libPaths(unique(c(user_lib, .libPaths())))

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
  library(dplyr)
})

script_dir <- local({
  args <- commandArgs(FALSE)
  hit <- grep("^--file=", args, value = TRUE)
  if (length(hit) > 0L) dirname(normalizePath(sub("^--file=", "", hit[1]))) else getwd()
})
base_dir <- "/data/home/caojt/SIBE_2/final_verified/Figure5-TF/RSS_rank"
data_dir <- file.path(base_dir, "data")
fig_dir  <- file.path(base_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

plot_rss_rank <- function(rss, group, topN = 10L) {
  d <- data.frame(
    regulon = rownames(rss),
    rss = as.numeric(rss[[group]]),
    stringsAsFactors = FALSE
  )
  d <- d[!is.na(d$rss), , drop = FALSE]
  d <- d[order(d$rss, decreasing = TRUE), , drop = FALSE]
  d$rank <- seq_len(nrow(d))
  d$top <- d$rank <= topN

  ggplot(d, aes(x = rank, y = rss)) +
    geom_point(aes(colour = top), size = 2.4) +
    geom_text_repel(
      data = d[d$top, , drop = FALSE],
      aes(label = regulon),
      size = 3,
      colour = "black",
      max.overlaps = Inf,
      box.padding = 0.35,
      point.padding = 0.2,
      segment.colour = "grey55",
      segment.size = 0.25
    ) +
    scale_colour_manual(values = c(`TRUE` = "#E41A1C", `FALSE` = "#9ECAE1"), guide = "none") +
    scale_x_continuous(expand = expansion(mult = c(0.01, 0.02))) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.05))) +
    labs(
      title = paste0("Top Regulons in ", group),
      x = "Regulons Rank",
      y = "Regulon Specificity Score (RSS)"
    ) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid.major = element_line(colour = "grey90", linewidth = 0.4),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.6),
      axis.text = element_text(colour = "black"),
      plot.title = element_text(face = "plain", size = 13),
      plot.margin = margin(8, 8, 8, 8)
    )
}

plot_one_species <- function(csv_file, species) {
  rss <- read.csv(csv_file, row.names = 1, check.names = FALSE)
  groups <- colnames(rss)
  out_sub <- file.path(fig_dir, species)
  dir.create(out_sub, recursive = TRUE, showWarnings = FALSE)
  for (g in groups) {
    p <- plot_rss_rank(rss, g, topN = 10L)
    f <- file.path(out_sub, paste0("rss_rank_", gsub("[^A-Za-z0-9]+", "_", g), ".pdf"))
    ggsave(f, p, width = 4, height = 6, device = cairo_pdf)
    message("saved: ", f)
  }
  invisible(groups)
}

plot_one_species(file.path(data_dir, "fly_regulon_RSS_by_celltype.csv"), "fly")
plot_one_species(file.path(data_dir, "mosquito_regulon_RSS_by_celltype.csv"), "mosquito")
message("RSS rank plots complete: ", fig_dir)
