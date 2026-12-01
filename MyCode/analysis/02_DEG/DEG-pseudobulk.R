library(Seurat)
library(dplyr)
library(tibble)
library(Matrix)
library(DESeq2)

setwd("~/SIBE_2/data-final/process/DEG/")


# 1. 参数设置
seurat_obj <- readRDS(
  "~/SIBE_2/data-final/process/分群/all_combined_common_genes.rds")

data <- readRDS(
  "/data/home/caojt/SIBE_2/data-final/rawdata/mos/Aedes_aegypti_mosquito.rds")


# 1.1 将蚊子细胞的 orig.ident 替换为真实 sample 编号
mosquito_cells <- colnames(seurat_obj)[
  seurat_obj@meta.data$Species == "Mosquito"
]

# 按细胞名称匹配，避免样本标签错位
data_cell_index <- match(mosquito_cells, rownames(data@meta.data))

if (anyNA(data_cell_index)) {
  stop(
    "部分 Mosquito 细胞无法在原始蚊子对象中匹配。请检查两个对象的细胞名称。"
  )
}

sample_map_mosquito <- as.character(
  data@meta.data$sample[data_cell_index]
)

if (anyNA(sample_map_mosquito) || any(sample_map_mosquito == "")) {
  stop("原始蚊子对象中存在缺失的 sample 编号。")
}

seurat_obj@meta.data[mosquito_cells, "orig.ident"] <-
  sample_map_mosquito

# 检查每个蚊子样本是否仅对应一个物种
sample_species_check <- seurat_obj@meta.data %>%
  dplyr::group_by(orig.ident) %>%
  dplyr::summarise(
    n_species = dplyr::n_distinct(Species),
    Species = paste(unique(as.character(Species)), collapse = ","),
    .groups = "drop"
  )

if (any(sample_species_check$n_species != 1)) {
  stop("样本编号与物种对应关系存在冲突。")
}

# 检查替换结果
print(unique(seurat_obj@meta.data$orig.ident))

print(table(
  seurat_obj@meta.data$Species,
  seurat_obj@meta.data$orig.ident
))

# 保存更新后的对象，保留原路径及另存文件名
saveRDS(
  seurat_obj,
  "~/SIBE_2/data-final/process/DEG/all_combined_common_genes_sample_updated.rds")


# 1.2 基本参数
DefaultAssay(seurat_obj) <- "RNA"
seurat_obj <- JoinLayers(seurat_obj, assay = "RNA")

species_levels <- c("Drosophila", "Mosquito")

remove_cells <- c(
  "Mechanosensory",
  "OPN",
  "Unannotated",
  "fru"
)

min_cells <- 20

outdir <- path.expand("~/SIBE_2/data-final/process/DEG/")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

celltypes <- setdiff(
  unique(as.character(seurat_obj$celltype_major)),
  remove_cells
)

celltypes <- celltypes[!is.na(celltypes)]


# 2. 样本信息检查

sample_meta_all <- seurat_obj@meta.data %>%
  dplyr::group_by(orig.ident) %>%
  dplyr::summarise(
    n_species = dplyr::n_distinct(Species),
    Species = as.character(Species[1]),
    n_cells_total = dplyr::n(),
    .groups = "drop"
  )

if (any(sample_meta_all$n_species != 1)) {
  stop("同一个 orig.ident 对应多个 Species。")
}

if (!all(sample_meta_all$Species %in% species_levels)) {
  stop("Species 名称与 species_levels 不一致。")
}

write.csv(
  sample_meta_all,
  file.path(outdir, "sample_metadata_check.csv"),
  row.names = FALSE
)


# 3. 按细胞类型进行 pseudobulk DESeq2
all_results <- list()
sample_qc_list <- list()

for (ct in celltypes) {
  
  message("\nProcessing cell type: ", ct)
  

  # 3.1 提取当前细胞类型
  
  cells_use <- colnames(seurat_obj)[
    !is.na(seurat_obj$celltype_major) &
      seurat_obj$celltype_major == ct
  ]
  
  seurat_temp <- subset(seurat_obj, cells = cells_use)
  
  # 统计各样本的细胞数
  sample_meta <- seurat_temp@meta.data %>%
    dplyr::count(orig.ident, Species, name = "n_cells")
  
  sample_qc_list[[ct]] <- sample_meta %>%
    dplyr::mutate(cell_type = ct)
  
  # 仅保留该细胞类型中至少有 min_cells 个细胞的样本
  keep_samples <- sample_meta %>%
    dplyr::filter(n_cells >= min_cells) %>%
    dplyr::pull(orig.ident)
  
  if (length(keep_samples) == 0) {
    message("跳过：没有样本达到最小细胞数要求")
    next
  }
  
  seurat_temp <- subset(
    seurat_temp,
    cells = colnames(seurat_temp)[
      seurat_temp$orig.ident %in% keep_samples
    ]
  )
  
  # 3.2 建立样本映射
  
  sample_map <- seurat_temp@meta.data %>%
    dplyr::select(orig.ident, Species) %>%
    dplyr::distinct()
  
  if (anyDuplicated(sample_map$orig.ident)) {
    stop("样本编号对应多个物种：", ct)
  }
  
  sample_map$sample_id_pb <- paste0(
    "sample",
    seq_len(nrow(sample_map))
  )
  
  # 按原始样本编号给每个细胞分配临时 ID
  seurat_temp$sample_id_pb <- sample_map$sample_id_pb[
    match(
      as.character(seurat_temp$orig.ident),
      sample_map$orig.ident
    )
  ]
  
  if (anyNA(seurat_temp$sample_id_pb)) {
    stop("部分细胞没有匹配到 pseudobulk 样本 ID：", ct)
  }
  
  # 3.3 聚合原始 counts
  # 使用稀疏矩阵，替代 AggregateExpression()
  
  counts <- GetAssayData(
    seurat_temp,
    assay = "RNA",
    slot = "counts"
  )
  
  # 让分组顺序与 counts 的细胞列顺序严格一致
  cell_sample <- seurat_temp@meta.data[
    colnames(counts),
    "sample_id_pb",
    drop = TRUE
  ]
  
  sample_ids <- sample_map$sample_id_pb
  
  group_factor <- factor(
    as.character(cell_sample),
    levels = sample_ids
  )
  
  if (anyNA(group_factor)) {
    stop("counts 中存在未匹配的样本分组：", ct)
  }
  
  # 细胞 × 样本的稀疏指示矩阵
  membership <- Matrix::sparseMatrix(
    i = seq_along(group_factor),
    j = as.integer(group_factor),
    x = 1,
    dims = c(length(group_factor), length(sample_ids)),
    dimnames = list(colnames(counts), sample_ids)
  )
  
  # 基因 × 细胞 乘以 细胞 × 样本
  # 得到 基因 × 样本 的 pseudobulk 原始 counts
  pb_counts <- counts %*% membership
  
  # 按 pseudobulk counts 列顺序匹配物种信息
  meta_data <- sample_map[
    match(colnames(pb_counts), sample_map$sample_id_pb),
    ,
    drop = FALSE
  ]
  
  rownames(meta_data) <- colnames(pb_counts)
  
  meta_data <- meta_data[, "Species", drop = FALSE]
  

  # 3.4 检查每个物种的样本数

  meta_data$Species <- factor(
    meta_data$Species,
    levels = species_levels
  )
  
  species_n <- table(
    factor(meta_data$Species, levels = species_levels)
  )
  
  print(species_n)
  
  if (any(species_n < 2)) {
    message("跳过：至少一个物种不足 2 个样本")
    next
  }
  

  # 3.5 过滤低表达基因
  
  keep_genes <- Matrix::rowSums(pb_counts >= 10) >= 2
  
  pb_counts <- pb_counts[keep_genes, , drop = FALSE]
  
  if (nrow(pb_counts) == 0) {
    message("跳过：过滤后没有可分析基因")
    next
  }
  
  # 转换为 DESeq2 所需的整数原始 counts
  pb_counts <- as.matrix(pb_counts)
  pb_counts <- round(pb_counts)
  storage.mode(pb_counts) <- "integer"
  

  # 3.6 DESeq2 差异分析
  
  dds <- DESeqDataSetFromMatrix(
    countData = pb_counts,
    colData = meta_data,
    design = ~ Species
  )
  
  dds <- DESeq(dds, quiet = TRUE)
  
  # 检查 DESeq2 实际生成的对比名称
  message("Available resultsNames:")
  print(resultsNames(dds))
  
  # Mosquito vs Drosophila
  # 正 log2FC 表示蚊子表达更高
  # 负 log2FC 表示果蝇表达更高
  res <- results(
    dds,
    contrast = c("Species", "Mosquito", "Drosophila"),
    alpha = 0.05
  )
  

  # 3.7 整理差异分析结果
  
  res_df <- as.data.frame(res) %>%
    tibble::rownames_to_column("Gene") %>%
    dplyr::mutate(
      Cell_type = ct,
      Comparison = "Mosquito_vs_Drosophila",
      Label = dplyr::case_when(
        !is.na(padj) & padj < 0.05 &
          log2FoldChange > 0.25 ~ "Up",
        
        !is.na(padj) & padj < 0.05 &
          log2FoldChange < -0.25 ~ "Down",
        
        TRUE ~ "Not"
      )
    )
  

  # 3.8 保存当前细胞类型结果
  
  ct_dir <- file.path(outdir, make.names(ct))
  
  dir.create(
    ct_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  write.table(
    res_df,
    file.path(ct_dir, "DESeq2_pseudobulk_all.txt"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )
  
  write.table(
    dplyr::filter(res_df, Label == "Up"),
    file.path(ct_dir, "DESeq2_pseudobulk_up.txt"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )
  
  write.table(
    dplyr::filter(res_df, Label == "Down"),
    file.path(ct_dir, "DESeq2_pseudobulk_down.txt"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )
  
  saveRDS(
    dds,
    file.path(ct_dir, "DESeq2_dds.rds")
  )
  
  all_results[[ct]] <- res_df
  
  message(
    "Finished: ", ct,
    " | Up (Mosquito higher) = ",
    sum(res_df$Label == "Up"),
    " | Down (Drosophila higher) = ",
    sum(res_df$Label == "Down")
  )
}

# 4. 汇总结果及样本 QC

if (length(all_results) > 0) {
  
  all_deg <- dplyr::bind_rows(all_results)
  
  write.table(
    all_deg,
    file.path(outdir, "All_celltypes_DESeq2_pseudobulk.txt"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )
  
  deg_summary <- all_deg %>%
    dplyr::group_by(Cell_type) %>%
    dplyr::summarise(
      Up = sum(Label == "Up"),
      Down = sum(Label == "Down"),
      Total_DEG = Up + Down,
      .groups = "drop"
    )
  
  write.csv(
    deg_summary,
    file.path(outdir, "DESeq2_pseudobulk_DEG_summary.csv"),
    row.names = FALSE
  )
  
} else {
  message("没有细胞类型成功完成差异分析，未生成汇总 DEG 文件。")
}

if (length(sample_qc_list) > 0) {
  
  write.csv(
    dplyr::bind_rows(sample_qc_list),
    file.path(outdir, "celltype_sample_cell_counts.csv"),
    row.names = FALSE
  )
}


# 5. 导出全局基因背景集

# 取全对象 RNA 原始 counts
cnt_all <- GetAssayData(
  seurat_obj,
  assay = "RNA",
  slot = "counts"
)

# 每个基因的非零细胞数
n_cells_expr_all <- Matrix::rowSums(cnt_all > 0)

# 至少在一个细胞中表达的基因
all_universe_genes <- names(n_cells_expr_all)[
  n_cells_expr_all > 0
]

writeLines(
  all_universe_genes,
  file.path(outdir, "ALL_universe.txt")
)

message("全局非零基因数: ", length(all_universe_genes))
message("全部分析完成。输出目录: ", outdir)

