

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

BiocParallel::register(BiocParallel::SerialParam(), default = TRUE)
options(mc.cores = 1)

setwd("~/SIBE_2/code-final/Enrich")

# ---------- 1. 参数设置 ----------
deg_root <- "/data/home/caojt/SIBE_2/data-final/process/DEG/"
deg_file <- file.path(deg_root, "All_celltypes_DESeq2_pseudobulk.txt")
universe_file <- file.path(deg_root, "ALL_universe.txt")

out_root <- ("/data/home/caojt/SIBE_2/data-final/process/GO_ORA")
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)

ontologies <- c("BP")
directions <- c("up", "down")

padj_method <- "BH"
key_type <- "SYMBOL"
padj_cut <- 0.05
lfc_cut <- 1
min_genes <- 5
p_cut <- 0.05
max_set_size <- 500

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
    log2FoldChange = as.numeric(log2FoldChange),
    Direction = dplyr::case_when(
      !is.na(padj) & padj < padj_cut & log2FoldChange > lfc_cut ~ "up",
      !is.na(padj) & padj < padj_cut & log2FoldChange < -lfc_cut ~ "down",
      TRUE ~ NA_character_
    )
  )

cell_types <- unique(deg$Cell_type)
message("细胞类型：", paste(cell_types, collapse = ", "))

# ---------- 5. GO ORA ----------
all_results <- list()
all_diagnostics <- list()

for (ont_use in ontologies) {
  message("\n========== GO ORA: ", ont_use, " ==========")

  ont_out <- file.path(out_root, ont_use)
  ont_summary <- list()
  dir.create(ont_out, recursive = TRUE, showWarnings = FALSE)

  for (ct in cell_types) {
    for (direction in directions) {
      genes_mapped <- deg |>
        dplyr::filter(Cell_type == ct, Direction == direction) |>
        dplyr::pull(Gene) |>
        map_symbols_unique() |>
        intersect(universe_mapped)

      n_input <- length(genes_mapped)

      if (n_input < min_genes) {
        message(ct, " | ", direction, " | 输入基因数 ", n_input, " 过少，跳过")
        next
      }

      message(ct, " | ", direction, " | 输入基因数：", n_input)

      ego <- tryCatch(
        enrichGO(
          gene = genes_mapped,
          universe = universe_mapped,
          OrgDb = org.Dm.eg.db,
          keyType = key_type,
          ont = ont_use,
          pAdjustMethod = padj_method,
          pvalueCutoff = 1,
          qvalueCutoff = 1,
          readable = TRUE,
          minGSSize = min_genes,
          maxGSSize = max_set_size
        ),
        error = function(e) {
          message("  跳过（", conditionMessage(e), "）")
          NULL
        }
      )

      if (is.null(ego) || nrow(as.data.frame(ego)) == 0) next

      ego_full <- as.data.frame(ego) |> dplyr::arrange(pvalue)
      ego_df <- ego_full |> dplyr::filter(pvalue < p_cut)

      out_dir <- file.path(ont_out, make.names(ct), direction)
      dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

      saveRDS(
        ego,
        file.path(out_dir, paste0("GO_", ont_use, "_", direction, ".rds"))
      )
      write.csv(
        ego_full,
        file.path(out_dir, paste0("GO_", ont_use, "_", direction, ".csv")),
        row.names = FALSE
      )

      if (nrow(ego_df) > 0) {
        ego_df <- ego_df |>
          dplyr::mutate(
            CellType = ct,
            Direction = direction,
            Ontology = ont_use,
            InputGeneN = n_input
          )
        all_results[[paste(ont_use, ct, direction, sep = "__")]] <- ego_df
      }

      this_summary <- data.frame(
        CellType = ct,
        Direction = direction,
        Ontology = ont_use,
        InputGeneN = n_input,
        TestedTerms = nrow(ego_full),
        SignificantTerms = nrow(ego_df),
        stringsAsFactors = FALSE
      )
      ont_summary[[length(ont_summary) + 1]] <- this_summary
      all_diagnostics[[length(all_diagnostics) + 1]] <- this_summary
    }
  }

  if (length(ont_summary) > 0) {
    write.csv(
      bind_rows(ont_summary),
      file.path(ont_out, paste0("ALL_GO_ORA_", ont_use, "_diagnostics.csv")),
      row.names = FALSE
    )
  }
}

# ---------- 6. 汇总 ----------
if (length(all_results) > 0) {
  go_all <- bind_rows(all_results)
  write.csv(
    go_all,
    file.path(out_root, "ALL_GO_ORA_summary.csv"),
    row.names = FALSE
  )
}

if (length(all_diagnostics) > 0) {
  write.csv(
    bind_rows(all_diagnostics),
    file.path(out_root, "ALL_GO_ORA_diagnostics.csv"),
    row.names = FALSE
  )
}

message("\nGO ORA 完成！结果保存于：", out_root)

