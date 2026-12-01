#!/usr/bin/env Rscript
# ============================================================================
#  Runner : mosquito (Aedes aegypti) pySCENIC in the dm6 orthologue namespace
# ============================================================================
#  Usage:
#    # phase 1 : filter + loom + tf list          (no GRN)
#    Rscript code/R/runners/run_scenic_mosquito.R --prep-only
#    # phase 2 : fork-pool GRNBoost2
#    bash code/shell/run_grn_pool_mosquito.sh output_mosquito
#    # phase 3 : cisTarget -> AUCell -> scenic assay
#    Rscript code/R/runners/run_scenic_mosquito.R
#
#  Products (all in --out, default <root>/output_mosquito):
#    expression_mtx.loom, tf_list_canonical.txt,
#    expression_mtx.adjacencies.tsv, regulons.gmt, auc_mtx.csv,
#    tfs_target.tsv, scenic_mosquito.qs, sessionInfo.txt
# ============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(qs)
})

script_file <- sub("^--file=", "",
                   grep("^--file=", commandArgs(FALSE), value = TRUE))
script_dir <- if (length(script_file) > 0L) {
  dirname(normalizePath(script_file[1]))
} else {
  getwd()
}

source(local({
  cand <- c(file.path(script_dir, "..", "scenic_functions", "Scenic_anaV_mosquito.R"),
            file.path(Sys.getenv("REGULON_NEW_ROOT",
                                 "/data/home/shimw/SIBE_2/regulon_new"),
                      "code/R/scenic_functions/Scenic_anaV_mosquito.R"))
  hit <- cand[file.exists(cand)]
  if (!length(hit)) stop("cannot locate Scenic_anaV_mosquito.R; set REGULON_NEW_ROOT")
  hit[1]
}))

get_arg <- function(flag, default = NULL) {
  args <- commandArgs(trailingOnly = TRUE)
  hit <- which(args == flag)
  if (length(hit) == 0L) return(default)
  if (hit[1] == length(args)) stop("Missing value after ", flag)
  args[hit[1] + 1L]
}
has_flag <- function(flag) flag %in% commandArgs(trailingOnly = TRUE)

defaults <- mosquito_scenic_defaults()
input_rds <- get_arg("--input", defaults$input_rds)
out_dir   <- get_arg("--out", defaults$out_dir)
group_by  <- get_arg("--group-by", defaults$group_by)
ncores    <- as.integer(get_arg("--ncores", 96))
seed      <- as.integer(get_arg("--seed", 717))
force     <- has_flag("--force")
prep_only <- has_flag("--prep-only")

message("=== Mosquito pySCENIC (whole dataset) ===")
message("input  : ", input_rds)
message("output : ", out_dir)
message("group  : ", group_by)
message("cores  : ", ncores, " | seed: ", seed, " | force: ", force,
        " | prep-only: ", prep_only)

if (!file.exists(input_rds)) stop("Input object not found: ", input_rds)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

sce <- load_mosquito_object(input_rds,
                            major_field = defaults$major_field,
                            drop_unannotated = TRUE)

if (!group_by %in% colnames(sce@meta.data)) {
  stop("Grouping column not found: ", group_by)
}
print(table(sce@meta.data[[group_by]]))

if (prep_only) {
  t0 <- Sys.time()
  prep <- prep_scenic_mosquito(sce, out_dir)
  message("Prep done in ",
          format(round(difftime(Sys.time(), t0, units = "mins"), 1)), " min")
  message("Next: bash code/shell/run_grn_pool_mosquito.sh ", out_dir)
  quit(save = "no", status = 0)
}

t0 <- Sys.time()
message("Running cisTarget -> AUCell -> scenic assay (loom/GRN are cached)")
sce <- run_scenic_mosquito(sce, out_dir, group_by = group_by,
                           ncores = ncores, seed = seed, force = force)
message("Total run time: ",
        format(round(difftime(Sys.time(), t0, units = "mins"), 1)), " min")

sce <- DietSeurat(sce, assays = c("RNA", "scenic"))
sce@misc$scenic_group_by <- group_by
sce@misc$scenic_input <- input_rds
qs_path <- file.path(out_dir, "scenic_mosquito.qs")
message("Saving Seurat object -> ", qs_path)
qsave(sce, qs_path, nthreads = 8)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))

message("Done.")
message("scenic assay: ", nrow(sce[["scenic"]]), " regulons x ",
        ncol(sce[["scenic"]]), " cells")
