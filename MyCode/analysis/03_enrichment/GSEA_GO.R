
suppressPackageStartupMessages({
  library(BiocParallel)
  library(clusterProfiler)
  library(org.Dm.eg.db)
  library(AnnotationDbi)
  library(readr)
  library(dplyr)
  library(stringr)
  library(tidyr)
  library(tibble)
})

# 串行运行，避免集群/端口依赖
BiocParallel::register(BiocParallel::SerialParam(), default = TRUE)
options(mc.cores = 1)

setwd("~/SIBE_2/code-final/Enrich")

# ---------- 1. 参数设置 ----------
deg_root <- "/data/home/caojt/SIBE_2/data-final/process/DEG/"
deg_file <- file.path(deg_root, "All_celltypes_DESeq2_pseudobulk.txt")
universe_file <- file.path(deg_root, "ALL_universe.txt")

out_root <- ("/data/home/caojt/SIBE_2/data-final/process/GSEA")
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)

padj_method <- "BH"
key_type <- "SYMBOL"
p_cut <- 0.05
min_set_size <- 10
max_set_size <- 500
gsea_seed <- 1234
rank_metric <- "stat"

collections <- c("GO_BP")

# ---------- 2. 基因符号标准化 ----------
valid_symbols <- AnnotationDbi::keys(org.Dm.eg.db, keytype = key_type)

symbol_map <- data.frame(
  upper = toupper(valid_symbols),
  SYMBOL = valid_symbols,
  stringsAsFactors = FALSE
) |>
  dplyr::group_by(upper) |>
  dplyr::filter(dplyr::n() == 1) |>
  dplyr::ungroup()

map_symbols <- function(x) {
  x <- str_trim(as.character(x))
  symbol_map$SYMBOL[match(toupper(x), symbol_map$upper)]
}

map_symbols_unique <- function(x) {
  mapped <- map_symbols(x)
  unique(mapped[!is.na(mapped) & mapped != ""])
}

# ---------- 3. 背景基因 ----------
universe_genes <- read_lines(universe_file) |>
  str_trim()
universe_genes <- unique(universe_genes[!is.na(universe_genes) & universe_genes != ""])
universe_mapped <- map_symbols_unique(universe_genes)

message(
  "背景基因数：", length(universe_genes),
  " | 映射后：", length(universe_mapped)
)

# ---------- 4. 读取 DESeq2 结果 ----------
deg <- read.delim(
  deg_file,
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
) |>
  dplyr::mutate(
    stat = as.numeric(stat),
    padj = as.numeric(padj),
    log2FoldChange = as.numeric(log2FoldChange)
  )

cell_types <- unique(deg$Cell_type)
message("细胞类型：", paste(cell_types, collapse = ", "))

# ---------- 5. GSEA ----------
set.seed(gsea_seed)

all_results <- list()
summary_records <- list()

record_summary <- function(res_df, ct, coll, n_rank) {
  if (is.null(res_df) || nrow(res_df) == 0) return(invisible(NULL))
  data.frame(
    CellType = ct,
    Collection = coll,
    RankedGeneN = n_rank,
    TestedSets = nrow(res_df),
    SigSets_p05 = sum(res_df$pvalue < p_cut, na.rm = TRUE),
    SigSets_padj05 = sum(res_df$p.adjust < p_cut, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}

for (ct in cell_types) {
  message("\n==================== GSEA | ", ct, " ====================")

  ct_df <- deg |>
    dplyr::filter(Cell_type == ct, !is.na(stat)) |>
    dplyr::mutate(SYMBOL = map_symbols(Gene)) |>
    dplyr::filter(!is.na(SYMBOL), SYMBOL %in% universe_mapped) |>
    dplyr::arrange(desc(abs(stat))) |>
    dplyr::distinct(SYMBOL, .keep_all = TRUE)

  rank_vec <- ct_df |>
    dplyr::arrange(desc(stat)) |>
    {\(d) setNames(d[[rank_metric]], d$SYMBOL)}()

  message("排序基因数：", length(rank_vec))

  for (coll in collections) {
    ont <- sub("GO_", "", coll)
    message("  -- ", coll)

    out_dir <- file.path(out_root, coll, make.names(ct))
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

    res <- tryCatch(
      gseGO(
        geneList = rank_vec,
        OrgDb = org.Dm.eg.db,
        keyType = key_type,
        ont = ont,
        minGSSize = min_set_size,
        maxGSSize = max_set_size,
        pvalueCutoff = 1,
        pAdjustMethod = padj_method,
        eps = 0,
        seed = TRUE,
        verbose = FALSE,
        BPPARAM = BiocParallel::SerialParam()
      ),
      error = function(e) {
        message("     跳过（", conditionMessage(e), "）")
        NULL
      }
    )

    if (is.null(res)) next

    res <- tryCatch(
      setReadable(res, OrgDb = org.Dm.eg.db, keyType = "ENTREZID"),
      error = function(e) res
    )

    res_df <- as.data.frame(res)
    if (nrow(res_df) == 0) next

    res_df <- res_df |>
      dplyr::arrange(pvalue) |>
      dplyr::mutate(
        CellType = ct,
        Collection = coll
      )

    saveRDS(res, file.path(out_dir, paste0("GSEA_", coll, "_", make.names(ct), ".rds")))
    write.csv(
      res_df,
      file.path(out_dir, paste0("GSEA_", coll, "_", make.names(ct), ".csv")),
      row.names = FALSE
    )

    if (any(res_df$pvalue < p_cut, na.rm = TRUE)) {
      all_results[[paste(coll, ct, sep = "__")]] <-
        res_df |> dplyr::filter(pvalue < p_cut)
    }

    summary_records[[length(summary_records) + 1]] <-
      record_summary(res_df, ct, coll, length(rank_vec))
  }
}

# ---------- 6. 汇总 ----------
if (length(all_results) > 0) {
  sig_all <- bind_rows(all_results)
  write.csv(
    sig_all,
    file.path(out_root, "ALL_GSEA_significant_summary.csv"),
    row.names = FALSE
  )

  for (coll in collections) {
    sub <- sig_all |> dplyr::filter(Collection == coll)
    if (nrow(sub) == 0) next

    nes_mat <- sub |>
      dplyr::mutate(
        Term = ifelse(is.na(Description) | Description == "", ID, Description)
      ) |>
      dplyr::select(Term, CellType, NES) |>
      tidyr::pivot_wider(
        names_from = CellType,
        values_from = NES,
        values_fn = function(x) mean(x, na.rm = TRUE)
      ) |>
      tibble::column_to_rownames("Term")

    write.csv(
      nes_mat,
      file.path(out_root, paste0("NES_matrix_", coll, ".csv")),
      row.names = TRUE
    )
  }
}

if (length(summary_records) > 0) {
  write.csv(
    bind_rows(summary_records),
    file.path(out_root, "ALL_GSEA_diagnostics.csv"),
    row.names = FALSE
  )
}

message("\nGSEA 分析完成！结果保存于：", out_root)
