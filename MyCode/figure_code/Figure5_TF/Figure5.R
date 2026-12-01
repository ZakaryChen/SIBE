options(device = function(...) grDevices::pdf(file.path(tempdir(), "fig5_implicit_device.pdf")))
###运行环境
user_lib <- path.expand(file.path(
  "~", "R",
  paste0(R.version$platform, "-library"),
  paste0(R.version$major, ".", sub("\\..*$", "", R.version$minor))
))
if (dir.exists(user_lib)) {
  .libPaths(unique(c(user_lib, .libPaths())))
}
library(qs)
library(Seurat)
library(clusterProfiler)
library(org.Dm.eg.db)
library(AnnotationDbi)
library(ggplot2)
library(patchwork)

#####路径
proj_root <- "/data/home/caojt/SIBE_2"
tf_data_dir <- "/data/home/caojt/SIBE_2/final_verified/Figure5-TF/data"
out_root <- "/data/home/caojt/SIBE_2/final_verified/Figure5-TF"

dir_data <- file.path(out_root, "data")
dir_figure <- "/data/home/caojt/SIBE_2/final_verified/Figure5-TF/figure_numbered"
dir_enrichment <- file.path(out_root, "data", "enrichment")

for (one_dir in c(dir_data, dir_figure, dir_enrichment)) {
  dir.create(one_dir, recursive = TRUE, showWarnings = FALSE)
}

#####参数
min_genes <- 5
top_n_celltype <- 10
p_cut <- 0.05
z_limit <- 2.5

#####读入 TF / 靶基因
fly_targets <- read.csv(
  file.path(tf_data_dir, "output_fly", "tfs_target.tsv"),
  stringsAsFactors = FALSE, check.names = FALSE
)
mos_targets <- read.csv(
  file.path(tf_data_dir, "output_mosquito", "tfs_target.tsv"),
  stringsAsFactors = FALSE, check.names = FALSE
)

fly_stats <- read.csv(
  file.path(tf_data_dir, "output_fly", "tables", "regulon_basic_stats.csv"),
  stringsAsFactors = FALSE, check.names = FALSE
)
mos_stats <- read.csv(
  file.path(tf_data_dir, "output_mosquito", "tables", "regulon_basic_stats.csv"),
  stringsAsFactors = FALSE, check.names = FALSE
)

fly_tfs <- unique(fly_stats$tf)
mos_tfs <- unique(mos_stats$tf)
common_tfs <- intersect(fly_tfs, mos_tfs)
fly_unique_tfs <- setdiff(fly_tfs, mos_tfs)
mos_unique_tfs <- setdiff(mos_tfs, fly_tfs)

#####读入细胞类型 RSS
fly_rss <- read.csv(
  file.path(tf_data_dir, "output_fly", "tables", "regulon_RSS_by_celltype.csv"),
  row.names = 1, check.names = FALSE
)
mos_rss <- read.csv(
  file.path(tf_data_dir, "output_mosquito", "tables", "regulon_RSS_by_celltype.csv"),
  row.names = 1, check.names = FALSE
)
shared_celltypes <- intersect(colnames(fly_rss), colnames(mos_rss))

#####读入 TF 表达矩阵与分组表
fly_tf_mean <- read.csv(
  file.path(dir_data, "Figure5_data09_fly_TF_mean_expression.csv"),
  row.names = 1, check.names = FALSE
)
mos_tf_mean <- read.csv(
  file.path(dir_data, "Figure5_data10_mosquito_TF_mean_expression.csv"),
  row.names = 1, check.names = FALSE
)
tf_groups <- read.csv(
  file.path(dir_data, "Figure5_data11_tf_common_unique_groups.csv"),
  stringsAsFactors = FALSE, check.names = FALSE
)

#####基因符号表
# 只保留唯一的大小写映射，避免一个符号对应多个官方名。
valid_symbols <- AnnotationDbi::keys(org.Dm.eg.db, keytype = "SYMBOL")
upper_symbols <- toupper(valid_symbols)
duplicate_upper <- duplicated(upper_symbols) |
  duplicated(upper_symbols, fromLast = TRUE)
valid_symbols <- valid_symbols[!duplicate_upper]
upper_symbols <- upper_symbols[!duplicate_upper]

######富集背景 = 全部 regulon 靶基因的并集
target_universe <- unique(c(fly_targets$target_gene, mos_targets$target_gene))
universe_mapped <- unique(valid_symbols[match(toupper(trimws(target_universe)), upper_symbols)])
universe_mapped <- universe_mapped[!is.na(universe_mapped)]

######第 5 部分筛“文献支持”的已知 TF；显式列出，后续可增删。
known_tfs <- c(
  "repo", "acj6", "Lim1", "ey", "Mef2", "Hr38", "D", "Poxn",
  "Pdp1", "Rfx", "Hnf4", "Mitf", "E", "nej", "Pur-alpha", "pb",
  "unpg", "Atf3", "Stat92E", "dimm", "lola", "Kr", "Blimp-1",
  "cwo", "vri", "Clk", "Cyc", "Otp", "SoxN", "Sox21b"
)

##############################第 1 部分：common TF 的 common 靶基因富集-----------------------------
# 对应图：figure/task1_common_TF_targets_GOBP.pdf
per_tf_rows <- list()

for (one_tf in common_tfs) {
  fly_target_genes <- unique(fly_targets$target_gene[fly_targets$tf == one_tf])
  mos_target_genes <- unique(mos_targets$target_gene[mos_targets$tf == one_tf])
  
  common_target_genes <- intersect(fly_target_genes, mos_target_genes)
  union_target_genes <- union(fly_target_genes, mos_target_genes)
  
  per_tf_rows[[one_tf]] <- data.frame(
    tf = one_tf,
    n_fly = length(fly_target_genes),
    n_mos = length(mos_target_genes),
    n_common = length(common_target_genes),
    n_union = length(union_target_genes),
    jaccard = length(common_target_genes) / max(length(union_target_genes), 1),
    stringsAsFactors = FALSE
  )
}

per_tf_stats <- do.call(rbind, per_tf_rows)
per_tf_stats <- per_tf_stats[order(per_tf_stats$jaccard), ]
write.csv(per_tf_stats, file.path(dir_data, "Figure5_result03_common_TF_target_stats.csv"), row.names = FALSE)
print(per_tf_stats, row.names = FALSE)

# common TF 的靶基因重叠显著性
# Jaccard 低不代表不保守：regulon 大小差异很大，必须和随机期望比。
# 这里用超几何检验：背景是全部靶基因（target_universe）。
per_tf_stats$expected_common <- per_tf_stats$n_fly * per_tf_stats$n_mos /
  length(target_universe)
per_tf_stats$p_hyper <- NA_real_

for (row_index in seq_len(nrow(per_tf_stats))) {
  per_tf_stats$p_hyper[row_index] <- stats::phyper(
    q = per_tf_stats$n_common[row_index] - 1,
    m = per_tf_stats$n_fly[row_index],
    n = length(target_universe) - per_tf_stats$n_fly[row_index],
    k = per_tf_stats$n_mos[row_index],
    lower.tail = FALSE
  )
}

per_tf_stats$fdr_hyper <- stats::p.adjust(per_tf_stats$p_hyper, method = "BH")
per_tf_stats$conservation_class <- ifelse(
  per_tf_stats$fdr_hyper < 0.05,
  "Conserved regulon",
  "Shared TF only"
)

write.csv(
  per_tf_stats,
  file.path(dir_data, "Figure5_result02_common_TF_conservation.csv"),
  row.names = FALSE
)
print(per_tf_stats, row.names = FALSE)

# 可视化：x = Jaccard，y = -log10(FDR)，点大小 = common 靶基因数。
# 右上角 = 重叠高且显著（conserved）；左下角 = 只是 TF 同名（shared only）。
library(ggplot2)
library(ggrepel)
conservation_plot <- ggplot(
  per_tf_stats,
  aes(
    x = jaccard,
    y = -log10(fdr_hyper),
    size = n_common,
    colour = conservation_class
  )
) +
  #散点：带白边（stroke）
  geom_point(alpha = 0.9, stroke = 0.5) +
  #标签
  geom_text_repel(
    aes(label = tf),
    size = 2.4, 
    colour = "grey20", 
    family = "sans",
    max.overlaps = 20, 
    box.padding = 0.4, 
    point.padding = 0.2,
    segment.size = 0.2, 
    segment.colour = "grey60"
  ) +
  #显著性虚线
  geom_hline(
    yintercept = -log10(0.05),
    linetype = 2, linewidth = 0.4, colour = "grey60"
  ) +
  #配色
  scale_colour_manual(
    values = c("Conserved regulon" = "#EF8F98", "Shared TF only" = "#8FB4DC"),
    name = NULL
  ) +
  #气泡大小
  scale_size_continuous(range = c(1.5, 5), name = "Common targets") +
  #坐标轴扩展
  scale_x_continuous(expand = expansion(mult = c(0.1, 0.15))) +
  scale_y_continuous(expand = expansion(mult = c(0.1, 0.15))) +
  #标题与标签
  labs(
    title = "Common TFs: conserved regulon vs shared TF only",
    subtitle = "Hypergeometric test of target overlap; dashed line = FDR 0.05",
    x = "Jaccard index", y = expression(-log[10](FDR))
  ) +
  #黑框 + 细网格
  theme_bw(base_size = 8, base_family = "sans") +
  theme(
    #外围黑框
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.6),
    #内部网格线
    panel.grid.major = element_line(colour = "grey93", linewidth = 0.3),
    panel.grid.minor = element_blank(),
    #隐藏 L 型轴线
    axis.line = element_blank(),
    axis.ticks = element_line(linewidth = 0.35, colour = "black"),
    axis.ticks.length = unit(1.5, "pt"),
    #文本
    axis.text = element_text(size = 7, colour = "black"),
    axis.title = element_text(size = 7.5, margin = margin(t = 4, r = 4)),
    plot.title = element_text(size = 9, face = "bold", margin = margin(b = 2)),
    plot.subtitle = element_text(size = 7, colour = "grey35", margin = margin(b = 8)),
    #图例
    legend.position = "right",
    legend.title = element_text(size = 7),
    legend.text = element_text(size = 6.5),
    legend.key.size = unit(0.4, "cm"),
    #边距
    plot.margin = margin(8, 8, 8, 8)
  )

# 保存
ggsave(
  file.path(dir_figure, "Figure5_Fig01_a_conserved_shared.pdf"),
  conservation_plot, width = 5.5, height = 4.5, device = cairo_pdf
)


common_targets <- character(0)
for (one_tf in common_tfs) {
  fly_target_genes <- unique(fly_targets$target_gene[fly_targets$tf == one_tf])
  mos_target_genes <- unique(mos_targets$target_gene[mos_targets$tf == one_tf])
  common_targets <- c(common_targets, intersect(fly_target_genes, mos_target_genes))
}
common_targets <- unique(common_targets)
write.csv(
  data.frame(gene = common_targets, stringsAsFactors = FALSE),
  file.path(dir_data, "Figure5_result01_common_TF_common_targets.csv"),
  row.names = FALSE
)

# 把 common 靶基因映射到官方符号，再与靶基因背景取交集。
task1_query <- unique(valid_symbols[match(toupper(trimws(common_targets)), upper_symbols)])
task1_query <- task1_query[!is.na(task1_query)]
task1_query <- intersect(task1_query, universe_mapped)

if (length(task1_query) >= min_genes) {
  task1_enrichment <- enrichGO(
    gene = task1_query,
    universe = universe_mapped,
    OrgDb = org.Dm.eg.db,
    keyType = "SYMBOL",
    ont = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff = 1,
    qvalueCutoff = 1,
    readable = TRUE,
    minGSSize = 5,
    maxGSSize = 500
  )
  task1_table <- as.data.frame(task1_enrichment)
  task1_table <- task1_table[order(task1_table$pvalue), ]
  task1_table$Set <- "Common TF common targets"
  other_columns <- setdiff(names(task1_table), "Set")
  task1_table <- task1_table[, c("Set", other_columns)]
  
  write.csv(
    task1_table,
    file.path(dir_enrichment, "Figure5_result20_GOBP_common_TF_common_targets_full.csv"),
    row.names = FALSE
  )
  write.csv(
    task1_table[task1_table$pvalue < p_cut, ],
    file.path(dir_enrichment, "Figure5_result20_GOBP_common_TF_common_targets_significant.csv"),
    row.names = FALSE
  )
  
  # 排除基础转录/RNA/细胞周期/蛋白稳态等通用条目，保留更有功能指向性的 term
  strict_pattern <- paste(
    "nucle", "cytosol", "cytoplasm", "ribosom", "mitochondri",
    "translat", "RNA", "DNA", "chromosom", "chromatin", "spliceosom",
    "proteasom", "respiratory", "oxidative phosphorylation",
    "tricarboxylic", "\\bTCA\\b", "aminoacyl", "amino acid activation",
    "protein targeting to ER", "protein localization to endoplasmic reticulum",
    "establishment of protein localization to endoplasmic reticulum",
    "SRP-dependent", "ERAD", "mitophagy", "spindle", "mitotic",
    "meiotic", "cell cycle", "organelle fission", "cytokinesis",
    "double-strand break", "recombination", "Fanconi", "mismatch repair",
    "base excision", "nucleotide excision", "non-homologous end-joining",
    "chaperone", "folding", "ubiquitin", "histone", "chromatid",
    "kinetochore", "telomere", "replication", "proteasome",
    sep = "|"
  )
  task1_sig <- task1_table[
    task1_table$p.adjust < 0.05 &
      !grepl(strict_pattern, task1_table$Description, ignore.case = TRUE),
  ]
} else {
  task1_table <- NULL
  task1_sig <- NULL
}

if (!is.null(task1_sig) && nrow(task1_sig) > 0) {
  top_table <- head(task1_sig[order(task1_sig$p.adjust), ], 10)
  top_table$score <- -log10(top_table$p.adjust)
  top_table$term  <- factor(top_table$Description,
                            levels = rev(top_table$Description))
  
  task1_plot <- ggplot(top_table, aes(x = score, y = term)) +
    geom_col(fill = "#A6D0C6", width = 0.68) +          # 低饱和棕色，Nature 常用
    geom_text(aes(label = Count),
              hjust = -0.18, size = 2.8, colour = "grey20",
              family = "sans") +
    scale_x_continuous(
      expand = expansion(mult = c(0, 0.22)),
      breaks = scales::pretty_breaks(n = 4)
    ) +
    scale_y_discrete(
      labels = function(x) vapply(strwrap(x, width = 38, simplify = FALSE),
                                  paste, collapse = "\n", FUN.VALUE = character(1))
    ) +
    labs(
      title = "GO-BP enrichment of common TF targets",
      subtitle = paste0(length(common_tfs), " common TFs; ",
                        length(common_targets), " shared targets"),
      x = expression(-log[10](italic(p.adjust))),
      y = NULL,
      caption = "Numbers at bar ends: gene count"
    ) +
    theme_classic(base_size = 6, base_family = "sans") +
    theme(
      plot.title       = element_text(size = 11, face = "bold",
                                      hjust = 0, margin = margin(b = 3)),
      plot.subtitle    = element_text(size = 8.5, colour = "grey35",
                                      hjust = 0, margin = margin(b = 8)),
      plot.caption     = element_text(size = 7.5, colour = "grey45",
                                      hjust = 0, margin = margin(t = 6)),
      axis.text.y      = element_text(size = 7.8, colour = "black"),
      axis.text.x      = element_text(size = 8.5, colour = "black"),
      axis.title.x     = element_text(size = 9, margin = margin(t = 5)),
      axis.line        = element_line(linewidth = 0.4, colour = "black"),
      axis.ticks       = element_line(linewidth = 0.4, colour = "black"),
      axis.ticks.length = unit(2, "pt"),
      panel.grid       = element_blank(),
      plot.margin      = margin(8, 14, 8, 8)
    )
  
  ggsave(file.path(dir_figure, "Figure5_Fig39_sa_common_go.pdf"), task1_plot,
         width = 6.5, height = 4.5, device = cairo_pdf)
}

###########################第 2 部分：TF 表达热图-----------------
# 对应图：figure/task2_TF_expression_heatmap.pdf
shared_expression_celltypes <- intersect(colnames(fly_tf_mean), colnames(mos_tf_mean))
celltype_columns <- c(
  paste0("Dm: ", shared_expression_celltypes),
  paste0("Aa: ", shared_expression_celltypes)
)

common_order <- tf_groups$TF[tf_groups$Group == "Common"]
fly_order <- tf_groups$TF[tf_groups$Group == "Fly unique"]
mos_order <- tf_groups$TF[tf_groups$Group == "Mosquito unique"]
all_tfs <- c(common_order, fly_order, mos_order)

expression_matrix <- matrix(
  NA_real_,
  nrow = length(all_tfs),
  ncol = length(celltype_columns),
  dimnames = list(all_tfs, celltype_columns)
)

fly_present <- intersect(all_tfs, rownames(fly_tf_mean))
expression_matrix[fly_present, 1:length(shared_expression_celltypes)] <-
  as.matrix(fly_tf_mean[fly_present, shared_expression_celltypes, drop = FALSE])

mos_present <- intersect(all_tfs, rownames(mos_tf_mean))
expression_matrix[
  mos_present, (length(shared_expression_celltypes) + 1):length(celltype_columns)
] <- as.matrix(mos_tf_mean[mos_present, shared_expression_celltypes, drop = FALSE])

# 按物种分别做行 z-score。
z_matrix <- matrix(
  NA_real_,
  nrow = nrow(expression_matrix),
  ncol = ncol(expression_matrix),
  dimnames = dimnames(expression_matrix)
)

for (gene_index in seq_len(nrow(expression_matrix))) {
  fly_values <- expression_matrix[gene_index, 1:length(shared_expression_celltypes)]
  fly_ok <- !is.na(fly_values)
  if (sum(fly_ok) >= 2 && stats::sd(fly_values[fly_ok]) > 0) {
    fly_z <- rep(NA_real_, length(fly_values))
    fly_z[fly_ok] <- (fly_values[fly_ok] - mean(fly_values[fly_ok])) /
      stats::sd(fly_values[fly_ok])
    z_matrix[gene_index, 1:length(shared_expression_celltypes)] <- fly_z
  }
  
  mos_values <- expression_matrix[
    gene_index, (length(shared_expression_celltypes) + 1):length(celltype_columns)
  ]
  mos_ok <- !is.na(mos_values)
  if (sum(mos_ok) >= 2 && stats::sd(mos_values[mos_ok]) > 0) {
    mos_z <- rep(NA_real_, length(mos_values))
    mos_z[mos_ok] <- (mos_values[mos_ok] - mean(mos_values[mos_ok])) /
      stats::sd(mos_values[mos_ok])
    z_matrix[
      gene_index, (length(shared_expression_celltypes) + 1):length(celltype_columns)
    ] <- mos_z
  }
}

# 组内按峰值列排序，让相同细胞类型的 TF 挨在一起。
peak_column <- apply(z_matrix, 1, function(one_row) {
  if (all(is.na(one_row))) NA_integer_ else which.max(one_row)
})
max_z <- apply(z_matrix, 1, function(one_row) {
  if (all(is.na(one_row))) NA_real_ else max(one_row, na.rm = TRUE)
})

common_order <- common_order[order(peak_column[common_order], -max_z[common_order])]
fly_order <- fly_order[order(peak_column[fly_order], -max_z[fly_order])]
mos_order <- mos_order[order(peak_column[mos_order], -max_z[mos_order])]
gene_order <- c(common_order, fly_order, mos_order)

y_positions <- length(gene_order):1
names(y_positions) <- gene_order

long_table <- as.data.frame(
  as.table(z_matrix[gene_order, , drop = FALSE]),
  stringsAsFactors = FALSE
)
colnames(long_table) <- c("gene", "celltype", "z")
long_table <- long_table[!is.na(long_table$z), ]
long_table$x <- match(long_table$celltype, celltype_columns)
long_table$y <- y_positions[long_table$gene]

n_common <- length(common_order)
n_fly <- length(fly_order)
n_mos <- length(mos_order)

block_labels <- data.frame(
  x = length(celltype_columns) + 0.9,
  y = c(n_mos + n_fly + n_common / 2, n_mos + n_fly / 2, n_mos / 2),
  label = c(
    paste0("Common (", n_common, ")"),
    paste0("Fly unique (", n_fly, ")"),
    paste0("Mosquito unique (", n_mos, ")")
  ),
  stringsAsFactors = FALSE
)

task2_plot <- ggplot(long_table, aes(x = x, y = y, fill = z)) +
  geom_tile(width = 0.95, height = 0.92, colour = NA) +
  geom_vline(
    xintercept = length(shared_expression_celltypes) + 0.5,
    linetype = 2, linewidth = 0.35, colour = "grey45"
  ) +
  geom_hline(
    yintercept = c(n_mos, n_mos + n_fly) + 0.5,
    linetype = 5, linewidth = 0.4, colour = "grey35"
  ) +
  geom_text(
    data = block_labels,
    aes(x = x, y = y, label = label),
    inherit.aes = FALSE, angle = 90, size = 2.2,
    colour = "grey20", fontface = "bold", family = "sans"
  ) +
  scale_fill_gradient2(
    low = "#8FB4DC", mid = "white", high = "#EF8F98",
    midpoint = 0, limits = c(-z_limit, z_limit), oob = scales::squish,
    na.value = "grey90", name = "Row z-score",
    guide = guide_colourbar(
      title.position = "top", title.hjust = 0.5,
      barwidth = unit(2.2, "cm"), barheight = unit(0.28, "cm"),
      frame.colour = "grey60", frame.linewidth = 0.25,
      ticks.colour = "grey40", ticks.linewidth = 0.25
    )
  ) +
  scale_x_continuous(
    breaks = seq_along(celltype_columns),
    labels = celltype_columns,
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    breaks = unname(y_positions),
    labels = gene_order,
    expand = expansion(add = c(1, 1))
  ) +
  coord_cartesian(
    xlim = c(0.5, length(celltype_columns) + 0.5),
    clip = "off"
  ) +
  labs(
    title = "TF expression: common and species-specific TFs",
    subtitle = "9 shared cell types per species; row z-score within species",
    x = NULL, y = NULL
  ) +
  theme_classic(base_size = 7, base_family = "sans") +
  theme(
    panel.grid       = element_blank(),
    panel.border     = element_rect(colour = "black", fill = NA, linewidth = 0.35),
    axis.line        = element_blank(),
    axis.ticks       = element_blank(),
    axis.text.y      = element_text(size = 3.6, colour = "black"),
    axis.text.x      = element_text(angle = 90, hjust = 1, vjust = 0.5,
                                    size = 5.2, colour = "black"),
    plot.title       = element_text(size = 8, face = "bold", hjust = 0.5,
                                    margin = margin(b = 2)),
    plot.subtitle    = element_text(size = 6, colour = "grey35", hjust = 0.5,
                                    margin = margin(b = 4)),
    legend.position  = "bottom",
    legend.title     = element_text(size = 6),
    legend.text      = element_text(size = 5.5),
    legend.margin    = margin(t = 2, b = 0),
    legend.box.margin = margin(0, 0, 0, 0),
    plot.margin      = margin(6, 60, 6, 8)
  )

ggsave(file.path(dir_figure, "Figure5_Fig02_b_tf_expression_heatmap.pdf"), task2_plot,
       width = 5.2, height = 6.4, device = cairo_pdf)


############################第 3 部分：common TF 但靶基因不同 -> 物种特异靶基因富集---------------------
# 对应图：figure/task3_jaccard.pdf
#         figure/task3_top_term_heatmap.pdf
selected_tfs <- per_tf_stats$tf[
  per_tf_stats$jaccard < 0.2 &
    per_tf_stats$n_fly >= min_genes &
    per_tf_stats$n_mos >= min_genes
]

top_term_rows <- list()
selected_target_rows <- list()

for (one_tf in selected_tfs) {
  fly_target_genes <- unique(fly_targets$target_gene[fly_targets$tf == one_tf])
  mos_target_genes <- unique(mos_targets$target_gene[mos_targets$tf == one_tf])
  fly_specific <- setdiff(fly_target_genes, mos_target_genes)
  mos_specific <- setdiff(mos_target_genes, fly_target_genes)
  
  for (one_species in c("Drosophila", "Mosquito")) {
    if (one_species == "Drosophila") {
      specific_genes <- fly_specific
    } else {
      specific_genes <- mos_specific
    }
    
    query_genes <- unique(valid_symbols[match(toupper(trimws(specific_genes)), upper_symbols)])
    query_genes <- query_genes[!is.na(query_genes)]
    query_genes <- intersect(query_genes, universe_mapped)
    
    if (length(query_genes) < min_genes) {
      next
    }
    
    enrichment_result <- enrichGO(
      gene = query_genes,
      universe = universe_mapped,
      OrgDb = org.Dm.eg.db,
      keyType = "SYMBOL",
      ont = "BP",
      pAdjustMethod = "BH",
      pvalueCutoff = 1,
      qvalueCutoff = 1,
      readable = TRUE,
      minGSSize = 5,
      maxGSSize = 500
    )
    enrichment_table <- as.data.frame(enrichment_result)
    enrichment_table <- enrichment_table[order(enrichment_table$pvalue), ]
    
    safe_name <- paste0(gsub("[^A-Za-z0-9]", "_", one_tf), "_", one_species)
    write.csv(
      enrichment_table,
      file.path(dir_enrichment, paste0("Figure5_result20_GOBP_divergent_", safe_name, "_full.csv")),
      row.names = FALSE
    )
    write.csv(
      enrichment_table[enrichment_table$pvalue < p_cut, ],
      file.path(dir_enrichment, paste0("Figure5_result20_GOBP_divergent_", safe_name, "_significant.csv")),
      row.names = FALSE
    )
    
    significant_table <- enrichment_table[enrichment_table$p.adjust < 0.05, ]
    if (nrow(significant_table) == 0) {
      next
    }
    
    top_table <- significant_table[order(significant_table$p.adjust), ][1, ]
    top_term_rows[[paste(one_tf, one_species)]] <- data.frame(
      tf = one_tf,
      species = one_species,
      term = top_table$Description,
      p_adjust = top_table$p.adjust,
      n_genes = top_table$Count,
      stringsAsFactors = FALSE
    )
    selected_target_rows[[paste(one_tf, one_species)]] <- data.frame(
      tf = one_tf,
      species = one_species,
      term = top_table$Description,
      gene = strsplit(top_table$geneID, "/")[[1]],
      stringsAsFactors = FALSE
    )
  }
}

top_term_table <- do.call(rbind, top_term_rows)
selected_target_table <- do.call(rbind, selected_target_rows)

write.csv(top_term_table, file.path(dir_data, "Figure5_result07_task3_divergent_top_terms.csv"), row.names = FALSE)
write.csv(selected_target_table, file.path(dir_data, "Figure5_result06_task3_divergent_selected_targets.csv"), row.names = FALSE)
print(top_term_table, row.names = FALSE)

# 图 3A：Jaccard
jaccard_table <- per_tf_stats
jaccard_table$tf <- factor(
  jaccard_table$tf,
  levels = jaccard_table$tf[order(jaccard_table$jaccard)]
)
jaccard_plot <- ggplot(jaccard_table, aes(x = jaccard, y = tf)) +
  # 1. 柱子：颜色随 jaccard 渐变（浅粉 -> 深玫瑰红）
  geom_col(aes(fill = jaccard), width = 0.7) +
  # 2. 标签：放置在柱子右侧
  geom_text(
    aes(label = paste0(n_common, "/", n_union)),
    hjust = -0.1, size = 2.4, colour = "grey20", family = "sans"
  ) +
  # 3. 坐标轴：留出右侧空间给标签，横轴范围固定为 0 到 0.2
  scale_x_continuous(
    expand = expansion(mult = c(0, 0.25)),
    limits = c(0, 0.2),
    breaks = seq(0, 0.2, by = 0.05)
  ) +
  # 4. 渐变色设置：使用与之前热图呼应的红粉色系
  scale_fill_gradient(
    low = "#F4A7AE", high = "#B2182B",
    name = "Jaccard index",
    guide = "none" # 隐藏图例，因为横轴已经代表了这个数值
  ) +
  # 5. 标题与标签
  labs(
    title = "Target overlap of common TFs",
    subtitle = "Jaccard index; label = shared / union targets",
    x = "Jaccard index", y = NULL
  ) +
  # 6. Nature 风格主题
  theme_classic(base_size = 8, base_family = "sans") +
  theme(
    # 轴线与刻度
    axis.line = element_line(linewidth = 0.35, colour = "black"),
    axis.ticks = element_line(linewidth = 0.35, colour = "black"),
    axis.ticks.length = unit(1.5, "pt"),
    # 文字大小
    axis.text.y = element_text(size = 7, colour = "black"),
    axis.text.x = element_text(size = 7, colour = "black"),
    axis.title.x = element_text(size = 7.5, margin = margin(t = 4)),
    # 标题
    plot.title = element_text(size = 9, face = "bold", hjust = 0, margin = margin(b = 2)),
    plot.subtitle = element_text(size = 7, colour = "grey35", hjust = 0, margin = margin(b = 8)),
    panel.grid = element_blank(),
    plot.margin = margin(8, 12, 6, 8)
  )

ggsave(file.path(dir_figure, "Figure5_Fig03_c_jaccard.pdf"), jaccard_plot,
       width = 5.5, height = 3.5, device = cairo_pdf)

# 图 3B：每个 TF × species 的最显著条目
library(dplyr)
library(tidyr)
library(ggplot2)
library(stringr)

# 1. 构建原始长表格 (保留所有的 ns 以便后续判断)
heatmap_rows <- list()
for (one_tf in selected_tfs) {
  for (one_species in c("Drosophila", "Mosquito")) {
    one_row <- top_term_table[
      top_term_table$tf == one_tf & top_term_table$species == one_species,
    ]
    
    if (nrow(one_row) == 0) {
      heatmap_rows[[paste(one_tf, one_species)]] <- data.frame(
        tf = one_tf,
        species = one_species,
        term = "ns",
        score = 0,
        stringsAsFactors = FALSE
      )
    } else {
      heatmap_rows[[paste(one_tf, one_species)]] <- data.frame(
        tf = one_tf,
        species = one_species,
        term = one_row$term[1],
        score = -log10(one_row$p_adjust[1]),
        stringsAsFactors = FALSE
      )
    }
  }
}

heatmap_table <- do.call(rbind, heatmap_rows)

# 2. 文本折行处理
heatmap_table$term_short <- ifelse(
  heatmap_table$term == "ns",
  "ns",
  stringr::str_wrap(heatmap_table$term, width = 28)
)

# 3. 排序与过滤逻辑 
# 将数据转宽，以便同时评估两个物种的得分
order_table <- heatmap_table %>%
  dplyr::select(tf, species, score) %>%
  pivot_wider(names_from = species, values_from = score, values_fill = 0)

# 计算权重并过滤掉全为 ns (得分均为 0) 的 TF
order_table <- order_table %>%
  mutate(
    order_score = Drosophila * 2 + Mosquito 
  ) %>%
  filter(Drosophila > 0 | Mosquito > 0) %>% 
  arrange(desc(order_score))

# 仅保留有显著性的 TF，并重置 factor 顺序
heatmap_table <- heatmap_table %>%
  filter(tf %in% order_table$tf)

heatmap_table$tf <- factor(
  heatmap_table$tf,
  levels = rev(order_table$tf) 
)
heatmap_table$species <- factor(
  heatmap_table$species,
  levels = c("Drosophila", "Mosquito")
)

# 限制极端值，防止颜色被压扁
heatmap_table$score_capped <- pmin(heatmap_table$score, 6) 

# 4. 绘图
top_term_plot <- ggplot(
  heatmap_table,
  aes(x = species, y = tf, fill = score_capped)
) +
  geom_tile(colour = "white", linewidth = 0.8) + 
  # 文字颜色自适应：得分高用白字，得分低用深灰字
  geom_text(
    aes(label = term_short, 
        colour = ifelse(score > 3.5, "white", "grey20")), 
    size = 2.1, lineheight = 0.9, family = "sans"
  ) +
  scale_colour_identity() + 
  # 柔和的三色渐变（暖灰白 -> 浅玫瑰 -> 豆沙红）
  scale_fill_gradientn(
    colours = c("#F5F5F5", "#F4C2C2", "#D97C8A", "#B35C6B"),
    name = expression(-log[10](italic(p.adjust))),
    guide = guide_colourbar(
      barwidth = unit(2, "cm"), barheight = unit(0.25, "cm"),
      frame.colour = "grey60", ticks.colour = "grey40", 
      title.position = "top", title.hjust = 0.5
    )
  ) +
  labs(
    title = "Species-specific targets of common TFs",
    subtitle = "Most significant GO-BP term for unique targets",
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 8, base_family = "sans") + 
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(size = 8, colour = "black", face = "bold"),
    axis.text.y = element_text(size = 7.5, colour = "black"),
    plot.title = element_text(size = 9, face = "bold", margin = margin(b = 2)),
    plot.subtitle = element_text(size = 7, colour = "grey35", margin = margin(b = 8)),
    legend.position = "bottom",
    legend.title = element_text(size = 6.5),
    legend.text = element_text(size = 6),
    legend.margin = margin(t = 2),
    plot.margin = margin(8, 8, 8, 8)
  )

# 保存图片
ggsave(file.path(dir_figure, "Figure5_Fig40_s_go_heatmap.pdf"), top_term_plot,
       width = 5.5, height = 6, device = cairo_pdf)



# 第 3.5 部分：全表达基因背景的敏感性富集
# 目的：把“靶基因背景”换成“所有表达基因”，看结论是否还成立。
# 输出：enrichment/GOBP_expressedBg_*.csv
fly_grn_genes <- readLines(file.path(tf_data_dir, "output_fly", "grn_genes.txt"))
mos_grn_genes <- readLines(file.path(tf_data_dir, "output_mosquito", "grn_genes.txt"))

fly_expressed <- unique(valid_symbols[
  match(toupper(trimws(fly_grn_genes)), upper_symbols)
])
fly_expressed <- fly_expressed[!is.na(fly_expressed)]

mos_expressed <- unique(valid_symbols[
  match(toupper(trimws(mos_grn_genes)), upper_symbols)
])
mos_expressed <- mos_expressed[!is.na(mos_expressed)]

shared_expressed <- intersect(fly_expressed, mos_expressed)

message(
  "全表达背景：fly ", length(fly_expressed),
  " | mosquito ", length(mos_expressed),
  " | shared ", length(shared_expressed)
)

####3.5.1 common 靶基因，用 shared expressed 背景-----
common_query_exprBg <- unique(valid_symbols[
  match(toupper(trimws(common_targets)), upper_symbols)
])
common_query_exprBg <- common_query_exprBg[!is.na(common_query_exprBg)]
common_query_exprBg <- intersect(common_query_exprBg, shared_expressed)

if (length(common_query_exprBg) >= min_genes) {
  common_exprBg_enrichment <- enrichGO(
    gene = common_query_exprBg,
    universe = shared_expressed,
    OrgDb = org.Dm.eg.db,
    keyType = "SYMBOL",
    ont = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff = 1,
    qvalueCutoff = 1,
    readable = TRUE,
    minGSSize = 5,
    maxGSSize = 500
  )
  common_exprBg_table <- as.data.frame(common_exprBg_enrichment)
  common_exprBg_table <- common_exprBg_table[order(common_exprBg_table$pvalue), ]
  
  write.csv(
    common_exprBg_table,
    file.path(dir_enrichment, "Figure5_result20_GOBP_expressedBg_common_TF_targets_full.csv"),
    row.names = FALSE
  )
  write.csv(
    common_exprBg_table[common_exprBg_table$pvalue < p_cut, ],
    file.path(dir_enrichment, "Figure5_result20_GOBP_expressedBg_common_TF_targets_significant.csv"),
    row.names = FALSE
  )
  
  common_exprBg_sig <- common_exprBg_table[common_exprBg_table$p.adjust < 0.05, ]
  if (nrow(common_exprBg_sig) > 0) {
    top_table <- head(common_exprBg_sig[order(common_exprBg_sig$p.adjust), ], 10)
    top_table$score <- -log10(top_table$p.adjust)
    top_table$term <- factor(
      top_table$Description,
      levels = rev(top_table$Description)
    )
    
    common_exprBg_plot <- ggplot(top_table, aes(x = score, y = term)) +
      geom_col(fill = "#7F7F7F", width = 0.7) +
      geom_text(aes(label = Count), hjust = -0.15, size = 3) +
      scale_x_continuous(expand = expansion(mult = c(0, 0.25))) +
      labs(
        title = "Common TF targets: GO-BP with all-expressed background",
        subtitle = paste0(length(common_query_exprBg), " targets; background = shared expressed genes"),
        x = expression(-log[10](italic(p.adjust))), y = NULL
      ) +
      theme_bw(base_size = 10) +
      theme(
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank(),
        axis.text.y = element_text(size = 8)
      )
    
    ggsave(
      file.path(dir_figure, "Figure5_Fig38_sa2_expressed_bg.pdf"),
      common_exprBg_plot, width = 8.5, height = 5, device = cairo_pdf
    )
  }
}

# ---------- 3.5.2 每个 common TF 的 species-specific 靶基因 ----------
expressedBg_summary_rows <- list()

for (one_tf in selected_tfs) {
  fly_target_genes <- unique(fly_targets$target_gene[fly_targets$tf == one_tf])
  mos_target_genes <- unique(mos_targets$target_gene[mos_targets$tf == one_tf])
  
  fly_specific <- setdiff(fly_target_genes, mos_target_genes)
  mos_specific <- setdiff(mos_target_genes, fly_target_genes)
  
  for (one_species in c("Drosophila", "Mosquito")) {
    if (one_species == "Drosophila") {
      specific_genes <- fly_specific
      background_genes <- fly_expressed
    } else {
      specific_genes <- mos_specific
      background_genes <- mos_expressed
    }
    
    specific_query <- unique(valid_symbols[
      match(toupper(trimws(specific_genes)), upper_symbols)
    ])
    specific_query <- specific_query[!is.na(specific_query)]
    specific_query <- intersect(specific_query, background_genes)
    
    if (length(specific_query) < min_genes) {
      next
    }
    
    specific_enrichment <- enrichGO(
      gene = specific_query,
      universe = background_genes,
      OrgDb = org.Dm.eg.db,
      keyType = "SYMBOL",
      ont = "BP",
      pAdjustMethod = "BH",
      pvalueCutoff = 1,
      qvalueCutoff = 1,
      readable = TRUE,
      minGSSize = 5,
      maxGSSize = 500
    )
    specific_table <- as.data.frame(specific_enrichment)
    specific_table <- specific_table[order(specific_table$pvalue), ]
    
    safe_tf <- gsub("[^A-Za-z0-9]", "_", one_tf)
    write.csv(
      specific_table,
      file.path(
        dir_enrichment,
        paste0("Figure5_result20_GOBP_expressedBg_", safe_tf, "_", one_species, "_full.csv")
      ),
      row.names = FALSE
    )
    
    expressedBg_summary_rows[[paste(one_tf, one_species)]] <- data.frame(
      tf = one_tf,
      species = one_species,
      n_input = length(specific_query),
      n_tested = nrow(specific_table),
      n_sig = sum(specific_table$p.adjust < 0.05, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  }
}

if (length(expressedBg_summary_rows) > 0) {
  expressedBg_summary <- do.call(rbind, expressedBg_summary_rows)
  write.csv(
    expressedBg_summary,
    file.path(dir_data, "Figure5_result08_task3_expressedBg_summary.csv"),
    row.names = FALSE
  )
  print(expressedBg_summary, row.names = FALSE)
}


#############################第 4 部分：细胞类型 common TF 的 common / different 靶基因富集---------
#提取 common TF 靶基因的平均表达
fly_expr_file <- file.path(dir_data, "Figure5_result04_fly_target_mean_expression.csv")
mos_expr_file <- file.path(dir_data, "Figure5_result05_mosquito_target_mean_expression.csv")
if (!file.exists(fly_expr_file) || !file.exists(mos_expr_file)) {
  
  fly_genes <- unique(fly_targets$target_gene[fly_targets$tf %in% common_tfs])
  mos_genes <- unique(mos_targets$target_gene[mos_targets$tf %in% common_tfs])
  
  # 果蝇
  fly_object <- qread(file.path(tf_data_dir, "output_fly", "scenic_fly.qs"))
  fly_expression <- GetAssayData(fly_object, assay = "RNA", layer = "data")
  fly_index <- match(toupper(fly_genes), toupper(rownames(fly_expression)))
  fly_found <- !is.na(fly_index)
  fly_groups <- as.character(fly_object@meta.data[["fly_major_annotation"]])
  fly_celltypes <- intersect(shared_celltypes, unique(fly_groups))
  
  fly_matrix <- matrix(
    NA_real_, nrow = length(fly_genes), ncol = length(fly_celltypes),
    dimnames = list(fly_genes, fly_celltypes)
  )
  for (one_celltype in fly_celltypes) {
    cells_in_group <- fly_groups == one_celltype
    one_block <- fly_expression[fly_index[fly_found], cells_in_group, drop = FALSE]
    fly_matrix[fly_found, one_celltype] <- rowMeans(as.matrix(one_block))
  }
  write.csv(fly_matrix, fly_expr_file)
  rm(fly_object, fly_expression)
  gc()
  
  # 蚊子
  mos_object <- qread(file.path(tf_data_dir, "output_mosquito", "scenic_mosquito.qs"))
  mos_expression <- GetAssayData(mos_object, assay = "RNA", layer = "data")
  mos_index <- match(toupper(mos_genes), toupper(rownames(mos_expression)))
  mos_found <- !is.na(mos_index)
  mos_groups <- as.character(mos_object@meta.data[["mosquito_major_annotation"]])
  mos_celltypes <- intersect(shared_celltypes, unique(mos_groups))
  
  mos_matrix <- matrix(
    NA_real_, nrow = length(mos_genes), ncol = length(mos_celltypes),
    dimnames = list(mos_genes, mos_celltypes)
  )
  for (one_celltype in mos_celltypes) {
    cells_in_group <- mos_groups == one_celltype
    one_block <- mos_expression[mos_index[mos_found], cells_in_group, drop = FALSE]
    mos_matrix[mos_found, one_celltype] <- rowMeans(as.matrix(one_block))
  }
  write.csv(mos_matrix, mos_expr_file)
  rm(mos_object, mos_expression)
  gc()
}

fly_target_expr <- read.csv(fly_expr_file, row.names = 1, check.names = FALSE)
mos_target_expr <- read.csv(mos_expr_file, row.names = 1, check.names = FALSE)

#######绘图
max_show <- 15          # 气泡图每个 block 展示的 Top 数量
max_terms <- 30         # 富集条形图最多展示的条目数
max_genes_per_panel <- 30  # 旧版 tile 图最多展示的基因数
target_celltypes <- c("Kenyon", "Glia","Glutamatergic","Cholinergic","GABAergic") 

# D 组图的编号：key = celltype|TF|type
d_fig <- c(
  "Cholinergic|Pur-alpha|bubble" = 4,  "Cholinergic|Pur-alpha|common" = 5,  "Cholinergic|Pur-alpha|specific" = 6,
  "Cholinergic|Rfx|bubble" = 7,        "Cholinergic|Rfx|specific" = 8,
  "Cholinergic|acj6|bubble" = 9,       "Cholinergic|acj6|common" = 10,      "Cholinergic|acj6|specific" = 11,
  "GABAergic|Pur-alpha|bubble" = 12,  "GABAergic|Pur-alpha|common" = 13,   "GABAergic|Pur-alpha|specific" = 14,
  "Glia|Hnf4|bubble" = 15,             "Glia|Hnf4|common" = 16,             "Glia|Hnf4|specific" = 17,
  "Glutamatergic|Rfx|bubble" = 18,     "Glutamatergic|Rfx|specific" = 19,
  "Kenyon|Pur-alpha|bubble" = 20,     "Kenyon|Pur-alpha|common" = 21,      "Kenyon|Pur-alpha|specific" = 22,
  "Kenyon|nej|bubble" = 23,            "Kenyon|nej|common" = 24,            "Kenyon|nej|specific" = 25
)
dir_bubble <- dir_figure

for (one_celltype in shared_celltypes) {
  if (!one_celltype %in% target_celltypes) {
    next
  }
  
  fly_top <- rownames(fly_rss)[
    order(fly_rss[, one_celltype], decreasing = TRUE)
  ][seq_len(top_n_celltype)]
  mos_top <- rownames(mos_rss)[
    order(mos_rss[, one_celltype], decreasing = TRUE)
  ][seq_len(top_n_celltype)]
  
  common_celltype_tfs <- intersect(fly_top, mos_top)
  
  if (length(common_celltype_tfs) == 0) {
    message(one_celltype, "：没有 common TF，跳过")
    next
  }
  
  for (one_tf in common_celltype_tfs) {
    
    fly_genes <- unique(fly_targets$target_gene[fly_targets$tf == one_tf])
    mos_genes <- unique(mos_targets$target_gene[mos_targets$tf == one_tf])
    
    common_genes <- intersect(fly_genes, mos_genes)
    fly_specific <- setdiff(fly_genes, mos_genes)
    mos_specific <- setdiff(mos_genes, fly_genes)
    
    ####富集使用完整基因集；气泡图只截取 Top max_show
    common_all <- common_genes
    fly_all <- fly_specific
    mos_all <- mos_specific
    
    # 取该细胞类型里的表达值
    common_expr <- pmax(
      fly_target_expr[
        cbind(
          match(toupper(common_genes), toupper(rownames(fly_target_expr))),
          match(one_celltype, colnames(fly_target_expr))
        )
      ],
      mos_target_expr[
        cbind(
          match(toupper(common_genes), toupper(rownames(mos_target_expr))),
          match(one_celltype, colnames(mos_target_expr))
        )
      ],
      na.rm = TRUE
    )
    fly_expr <- fly_target_expr[
      cbind(
        match(toupper(fly_specific), toupper(rownames(fly_target_expr))),
        match(one_celltype, colnames(fly_target_expr))
      )
    ]
    mos_expr <- mos_target_expr[
      cbind(
        match(toupper(mos_specific), toupper(rownames(mos_target_expr))),
        match(one_celltype, colnames(mos_target_expr))
      )
    ]
    
    ####气泡图每个 block 最多展示 15 个，按表达从高到低
    common_genes <- head(
      common_genes[order(common_expr, decreasing = TRUE, na.last = TRUE)],
      max_show
    )
    fly_specific <- head(
      fly_specific[order(fly_expr, decreasing = TRUE, na.last = TRUE)],
      max_show
    )
    mos_specific <- head(
      mos_specific[order(mos_expr, decreasing = TRUE, na.last = TRUE)],
      max_show
    )
    
    if (length(common_genes) + length(fly_specific) + length(mos_specific) == 0) {
      next
    }
    safe_tf <- gsub("[^A-Za-z0-9]", "_", one_tf)
    bubble_rows <- list()
    for (one_gene in common_genes) {
      fly_value <- fly_target_expr[match(toupper(one_gene), toupper(rownames(fly_target_expr))), match(one_celltype, colnames(fly_target_expr))]
      mos_value <- mos_target_expr[match(toupper(one_gene), toupper(rownames(mos_target_expr))), match(one_celltype, colnames(mos_target_expr))]
      if (!is.na(fly_value)) {
        bubble_rows[[length(bubble_rows) + 1]] <- data.frame(gene = one_gene, species = "Drosophila", expression = fly_value, category = "Common", stringsAsFactors = FALSE)
      }
      if (!is.na(mos_value)) {
        bubble_rows[[length(bubble_rows) + 1]] <- data.frame(gene = one_gene, species = "Mosquito", expression = mos_value, category = "Common", stringsAsFactors = FALSE)
      }
    }
    for (one_gene in fly_specific) {
      fly_value <- fly_target_expr[match(toupper(one_gene), toupper(rownames(fly_target_expr))), match(one_celltype, colnames(fly_target_expr))]
      if (!is.na(fly_value)) {
        bubble_rows[[length(bubble_rows) + 1]] <- data.frame(gene = one_gene, species = "Drosophila", expression = fly_value, category = "Drosophila-specific", stringsAsFactors = FALSE)
      }
    }
    for (one_gene in mos_specific) {
      mos_value <- mos_target_expr[match(toupper(one_gene), toupper(rownames(mos_target_expr))), match(one_celltype, colnames(mos_target_expr))]
      if (!is.na(mos_value)) {
        bubble_rows[[length(bubble_rows) + 1]] <- data.frame(gene = one_gene, species = "Mosquito", expression = mos_value, category = "Mosquito-specific", stringsAsFactors = FALSE)
      }
    }
    bubble_table <- do.call(rbind, bubble_rows)
    if (is.null(bubble_table) || nrow(bubble_table) == 0) {
      next
    }
    gene_levels <- c(rev(mos_specific), rev(fly_specific), rev(common_genes))
    bubble_table$gene <- factor(bubble_table$gene, levels = unique(gene_levels))
    bubble_table$species <- factor(bubble_table$species, levels = c("Drosophila", "Mosquito"))
    bubble_table$category <- factor(bubble_table$category, levels = c("Common", "Drosophila-specific", "Mosquito-specific"))
    bubble_plot <- ggplot(bubble_table, aes(x = species, y = gene, size = expression, colour = category)) +
      geom_point(alpha = 0.85) +
      scale_size_continuous(range = c(0.6, 5.5), name = "Mean expression") +
      scale_colour_manual(values = c("Common" = "#A6D0C6", "Drosophila-specific" = "#8FB4DC", "Mosquito-specific" = "#EF8F98"), name = NULL) +
      labs(
        title = paste0(one_celltype, ": ", one_tf, " target expression"),
        subtitle = paste0("Top ", max_show, " per block shown"),
        x = NULL, y = NULL
      ) +
      theme_bw(base_size = 8, base_family = "sans") +
      theme(
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
        panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
        panel.grid.minor = element_blank(),
        axis.text.y = element_text(size = 6.5, colour = "black"),
        axis.text.x = element_text(size = 8, colour = "black", face = "bold"),
        plot.title = element_text(size = 9, face = "bold", margin = margin(b = 2)),
        plot.subtitle = element_text(size = 7, colour = "grey35", margin = margin(b = 6)),
        legend.position = "right",
        legend.title = element_text(size = 7),
        legend.text = element_text(size = 6),
        plot.margin = margin(6, 8, 6, 8)
      )
    ggsave(file.path(dir_bubble, sprintf("Figure5_Fig%02d_d_%s_%s_bubble.pdf", d_fig[paste(one_celltype, one_tf, "bubble", sep="|")], tolower(gsub("[^A-Za-z0-9]+", "_", one_celltype)), tolower(safe_tf))), 
           bubble_plot, width = 4, height = 7.5, device = cairo_pdf)
    
    # common 富集：用全量 common 基因；展示全部显著条目，最多 max_terms 条
    if (length(common_all) >= min_genes) {
      common_query <- unique(valid_symbols[match(toupper(trimws(common_all)), upper_symbols)])
      common_query <- common_query[!is.na(common_query)]
      common_query <- intersect(common_query, universe_mapped)
      if (length(common_query) >= min_genes) {
        common_enrichment <- enrichGO(gene = common_query, universe = universe_mapped, OrgDb = org.Dm.eg.db, keyType = "SYMBOL", ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1, readable = TRUE, minGSSize = 5, maxGSSize = 500)
        common_table <- as.data.frame(common_enrichment)
        common_table <- common_table[order(common_table$pvalue), ]
        write.csv(common_table, file.path(dir_enrichment, paste0("Figure5_result20_GOBP_bubble_", one_celltype, "_", safe_tf, "_common.csv")), row.names = FALSE)
        
        common_sig <- common_table[common_table$p.adjust < 0.05, ]
        if (nrow(common_sig) > 0) {
          common_sig <- common_sig[order(common_sig$p.adjust), ]
          common_sig <- head(common_sig, max_terms)
          common_sig$score <- -log10(common_sig$p.adjust)
          common_sig$term <- factor(common_sig$Description, levels = rev(common_sig$Description))
          
          common_plot <- ggplot(common_sig, aes(x = score, y = term)) +
            geom_col(fill = "#A6D0C6", width = 0.6) +
            geom_text(aes(label = Count), hjust = -0.15, size = 2.2, colour = "grey20") +
            scale_x_continuous(expand = expansion(mult = c(0, 0.25))) +
            labs(title = paste0(one_celltype, ": ", one_tf, " common targets GO-BP"), x = expression(-log[10](italic(p.adjust))), y = NULL) +
            theme_bw(base_size = 8, base_family = "sans") +
            theme(
              panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
              panel.grid.minor = element_blank(),
              panel.grid.major.y = element_blank(),
              panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3),
              axis.text = element_text(size = 7, colour = "black"), 
              axis.title.x = element_text(size = 7.5, margin = margin(t = 4)), 
              plot.title = element_text(size = 8.5, face = "bold", margin = margin(b = 4)), 
              plot.margin = margin(6, 8, 6, 8)
            )
        } else {
          common_plot <- ggplot() + annotate("text", x = 1, y = 1, label = "No significant GO-BP term", size = 3.5, colour = "grey50") + labs(title = paste0(one_celltype, ": ", one_tf, " common targets GO-BP")) + theme_void()
        }
        ggsave(file.path(dir_bubble, sprintf("Figure5_Fig%02d_d_%s_%s_common_go.pdf", d_fig[paste(one_celltype, one_tf, "common", sep="|")], tolower(gsub("[^A-Za-z0-9]+", "_", one_celltype)), tolower(safe_tf))),
               common_plot, width = 6, height = 4.5, device = cairo_pdf)
      }
    }
    
    # specific 富集：使用全量基因；展示全部显著条目，最多 max_terms 条
    fly_query <- unique(valid_symbols[match(toupper(trimws(fly_all)), upper_symbols)])
    fly_query <- fly_query[!is.na(fly_query)]
    fly_query <- intersect(fly_query, universe_mapped)
    
    mos_query <- unique(valid_symbols[match(toupper(trimws(mos_all)), upper_symbols)])
    mos_query <- mos_query[!is.na(mos_query)]
    mos_query <- intersect(mos_query, universe_mapped)
    
    fly_bar <- ggplot() + annotate("text", x = 1, y = 1, label = "No significant GO-BP term", size = 3.5, colour = "grey50") + labs(title = paste0(one_celltype, ": ", one_tf), subtitle = paste0("Drosophila targets")) + theme_void()
    
    if (length(fly_query) >= min_genes) {
      fly_enrichment <- enrichGO(gene = fly_query, universe = universe_mapped, OrgDb = org.Dm.eg.db, keyType = "SYMBOL", ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1, readable = TRUE, minGSSize = 5, maxGSSize = 500)
      fly_table <- as.data.frame(fly_enrichment)
      fly_table <- fly_table[order(fly_table$pvalue), ]
      
      write.csv(fly_table, file.path(dir_enrichment, paste0("Figure5_result20_GOBP_bubble_", one_celltype, "_", safe_tf, "_Drosophila_full.csv")), row.names = FALSE)
      
      fly_sig <- fly_table[fly_table$p.adjust < 0.05, ]
      if (nrow(fly_sig) > 0) {
        fly_sig <- fly_sig[order(fly_sig$p.adjust), ]
        fly_sig <- head(fly_sig, max_terms)
        fly_sig$score <- -log10(fly_sig$p.adjust)
        fly_sig$term <- factor(fly_sig$Description, levels = rev(fly_sig$Description))
        
        fly_bar <- ggplot(fly_sig, aes(x = score, y = term)) +
          geom_col(fill = "#8FB4DC", width = 0.6) +
          geom_text(aes(label = Count), hjust = -0.15, size = 2.2, colour = "grey20") +
          scale_x_continuous(expand = expansion(mult = c(0, 0.25))) +
          labs(title = paste0(one_celltype, ": ", one_tf), subtitle = "Drosophila targets", x = expression(-log[10](italic(p.adjust))), y = NULL) +
          theme_bw(base_size = 8, base_family = "sans") + 
          theme(
            panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
            panel.grid.minor = element_blank(),
            panel.grid.major.y = element_blank(),
            panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3),
            axis.text = element_text(size = 7, colour = "black"), 
            axis.title.x = element_text(size = 7.5, margin = margin(t = 4)), 
            plot.title = element_text(size = 8.5, face = "bold", margin = margin(b = 2)), 
            plot.subtitle = element_text(size = 7, margin = margin(b = 4)), 
            plot.margin = margin(6, 8, 6, 8)
          )
      }
    }
    
    mos_bar <- ggplot() + annotate("text", x = 1, y = 1, label = "No significant GO-BP term", size = 3.5, colour = "grey50") + labs(title = paste0(one_celltype, ": ", one_tf), subtitle = paste0("Mosquito targets")) + theme_void()
    
    if (length(mos_query) >= min_genes) {
      mos_enrichment <- enrichGO(gene = mos_query, universe = universe_mapped, OrgDb = org.Dm.eg.db, keyType = "SYMBOL", ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1, readable = TRUE, minGSSize = 5, maxGSSize = 500)
      mos_table <- as.data.frame(mos_enrichment)
      mos_table <- mos_table[order(mos_table$pvalue), ]
      
      write.csv(mos_table, file.path(dir_enrichment, paste0("Figure5_result20_GOBP_bubble_", one_celltype, "_", safe_tf, "_Mosquito_full.csv")), row.names = FALSE)
      
      mos_sig <- mos_table[mos_table$p.adjust < 0.05, ]
      if (nrow(mos_sig) > 0) {
        mos_sig <- mos_sig[order(mos_sig$p.adjust), ]
        mos_sig <- head(mos_sig, max_terms)
        mos_sig$score <- -log10(mos_sig$p.adjust)
        mos_sig$term <- factor(mos_sig$Description, levels = rev(mos_sig$Description))
        
        mos_bar <- ggplot(mos_sig, aes(x = score, y = term)) +
          geom_col(fill = "#EF8F98", width = 0.6) +
          geom_text(aes(label = Count), hjust = -0.15, size = 2.2, colour = "grey20") +
          scale_x_continuous(expand = expansion(mult = c(0, 0.25))) +
          labs(title = paste0(one_celltype, ": ", one_tf), subtitle = "Mosquito targets", x = expression(-log[10](italic(p.adjust))), y = NULL) +
          theme_bw(base_size = 8, base_family = "sans") + 
          theme(
            panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
            panel.grid.minor = element_blank(),
            panel.grid.major.y = element_blank(),
            panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3),
            axis.text = element_text(size = 7, colour = "black"), 
            axis.title.x = element_text(size = 7.5, margin = margin(t = 4)), 
            plot.title = element_text(size = 8.5, face = "bold", margin = margin(b = 2)), 
            plot.subtitle = element_text(size = 7, margin = margin(b = 4)), 
            plot.margin = margin(6, 8, 6, 8)
          )
      }
    }
    
    if (length(fly_query) >= min_genes || length(mos_query) >= min_genes) {
      specific_plot <- fly_bar + mos_bar + plot_layout(widths = c(1, 1))
      ggsave(file.path(dir_bubble, sprintf("Figure5_Fig%02d_d_%s_%s_specific_go.pdf", d_fig[paste(one_celltype, one_tf, "specific", sep="|")], tolower(gsub("[^A-Za-z0-9]+", "_", one_celltype)), tolower(safe_tf))), 
             specific_plot, width = 10, height = 5, device = cairo_pdf)
    }
  }
}


###########################第 5 部分：细胞类型 unique 且文献支持的 TF------------------------
# 第 5 部分：按细胞类型画 unique 且文献支持的 TF
# 输出：figure/task5_by_celltype/{celltype}_unique_TF.pdf
library(ggplot2)
library(patchwork)
library(stringr)
e_fig <- c(Cholinergic = 26, Clock = 27, GABAergic = 28, Glia = 29,
           Glutamatergic = 30, Kenyon = 31, Monoaminergic = 32,
           Neuropeptidergic = 33, Poxn = 34)
for (one_celltype in shared_celltypes) {
  
  fly_top <- rownames(fly_rss)[
    order(fly_rss[, one_celltype], decreasing = TRUE)
  ][seq_len(top_n_celltype)]
  mos_top <- rownames(mos_rss)[
    order(mos_rss[, one_celltype], decreasing = TRUE)
  ][seq_len(top_n_celltype)]
  
  fly_only <- intersect(setdiff(fly_top, mos_top), known_tfs)
  mos_only <- intersect(setdiff(mos_top, fly_top), known_tfs)
  
  if (length(fly_only) == 0 && length(mos_only) == 0) {
    message(one_celltype, "：没有文献支持的 unique TF，跳过")
    next
  }
  
  unique_pairs <- data.frame(
    tf = character(0), gene = character(0), category = character(0),
    stringsAsFactors = FALSE
  )
  
  for (one_tf in fly_only) {
    one_genes <- unique(fly_targets$target_gene[fly_targets$tf == one_tf])
    if (length(one_genes) > 0) {
      unique_pairs <- rbind(
        unique_pairs,
        data.frame(tf = one_tf, gene = one_genes, category = "Drosophila",
                   stringsAsFactors = FALSE)
      )
    }
  }
  for (one_tf in mos_only) {
    one_genes <- unique(mos_targets$target_gene[mos_targets$tf == one_tf])
    if (length(one_genes) > 0) {
      unique_pairs <- rbind(
        unique_pairs,
        data.frame(tf = one_tf, gene = one_genes, category = "Mosquito",
                   stringsAsFactors = FALSE)
      )
    }
  }
  
  task5_fig <- c(Cholinergic = 9, Clock = 10, GABAergic = 11, Glia = 12,
                 Glutamatergic = 13, Kenyon = 14, Monoaminergic = 15,
                 Neuropeptidergic = 16, Poxn = 17)
  write.csv(
    unique_pairs,
    file.path(dir_data, sprintf("Figure5_result%02d_task5_%s_unique_pairs.csv",
                                task5_fig[one_celltype], one_celltype)),
    row.names = FALSE
  )
  
  gene_order <- names(sort(table(unique_pairs$gene), decreasing = TRUE))
  gene_order <- head(gene_order, max_genes_per_panel)
  
  tile_data <- expand.grid(
    tf = unique(unique_pairs$tf), gene = gene_order,
    stringsAsFactors = FALSE
  )
  tile_data$category <- NA_character_
  
  for (row_index in seq_len(nrow(unique_pairs))) {
    hit <- tile_data$tf == unique_pairs$tf[row_index] &
      tile_data$gene == unique_pairs$gene[row_index]
    tile_data$category[hit] <- unique_pairs$category[row_index]
  }
  
  # 1. Nature 风格 Tile 图
  unique_tile <- ggplot(tile_data, aes(x = gene, y = tf, fill = category)) +
    geom_tile(colour = "white", linewidth = 0.4) +
    scale_fill_manual(
      values = c("Drosophila" = "#8FB4DC", "Mosquito" = "#EF8F98"),
      na.value = "grey95"
    ) +
    labs(
      title = paste0(one_celltype, ": unique TFs with literature support"),
      subtitle = paste0(
        "Drosophila: ",
        if (length(fly_only) == 0) "none" else paste(fly_only, collapse = ", "),
        " | Mosquito: ",
        if (length(mos_only) == 0) "none" else paste(mos_only, collapse = ", "),
        " (top ", length(gene_order), " genes shown)"
      ),
      x = NULL, y = NULL
    ) +
    theme_minimal(base_size = 8, base_family = "sans") +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6.5, colour = "black"),
      axis.text.y = element_text(size = 7.5, colour = "black"),
      plot.title = element_text(size = 9, face = "bold", margin = margin(b = 2)),
      plot.subtitle = element_text(size = 7, colour = "grey35", margin = margin(b = 6)),
      legend.position = "bottom",
      legend.title = element_blank(),
      legend.text = element_text(size = 6.5),
      legend.margin = margin(t = 0, b = 0)
    )
  
  # 富集计算
  fly_query <- unique(valid_symbols[
    match(toupper(trimws(unique(unique_pairs$gene[unique_pairs$category == "Drosophila"]))), upper_symbols)
  ])
  fly_query <- fly_query[!is.na(fly_query)]
  fly_query <- intersect(fly_query, universe_mapped)
  
  mos_query <- unique(valid_symbols[
    match(toupper(trimws(unique(unique_pairs$gene[unique_pairs$category == "Mosquito"]))), upper_symbols)
  ])
  mos_query <- mos_query[!is.na(mos_query)]
  mos_query <- intersect(mos_query, universe_mapped)
  
  fly_result <- NULL
  if (length(fly_query) >= min_genes) {
    fly_enrichment <- enrichGO(
      gene = fly_query, universe = universe_mapped,
      OrgDb = org.Dm.eg.db, keyType = "SYMBOL", ont = "BP",
      pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1,
      readable = TRUE, minGSSize = 5, maxGSSize = 500
    )
    fly_result <- as.data.frame(fly_enrichment)
    fly_result <- fly_result[order(fly_result$pvalue), ]
    write.csv(
      fly_result,
      file.path(dir_enrichment, paste0("Figure5_result20_GOBP_celltype_", one_celltype, "_unique_Drosophila_full.csv")),
      row.names = FALSE
    )
  }
  
  mos_result <- NULL
  if (length(mos_query) >= min_genes) {
    mos_enrichment <- enrichGO(
      gene = mos_query, universe = universe_mapped,
      OrgDb = org.Dm.eg.db, keyType = "SYMBOL", ont = "BP",
      pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1,
      readable = TRUE, minGSSize = 5, maxGSSize = 500
    )
    mos_result <- as.data.frame(mos_enrichment)
    mos_result <- mos_result[order(mos_result$pvalue), ]
    write.csv(
      mos_result,
      file.path(dir_enrichment, paste0("Figure5_result20_GOBP_celltype_", one_celltype, "_unique_Mosquito_full.csv")),
      row.names = FALSE
    )
  }
  
  enrichment_rows <- list()
  
  if (!is.null(fly_result)) {
    fly_sig <- fly_result[fly_result$p.adjust < 0.05, ]
    if (nrow(fly_sig) > 0) {
      fly_sig <- head(fly_sig[order(fly_sig$p.adjust), ], 8)
      enrichment_rows[["Drosophila"]] <- data.frame(
        species = "Drosophila",
        term = fly_sig$Description,
        score = -log10(fly_sig$p.adjust),
        Count = fly_sig$Count,
        stringsAsFactors = FALSE
      )
    }
  }
  
  if (!is.null(mos_result)) {
    mos_sig <- mos_result[mos_result$p.adjust < 0.05, ]
    if (nrow(mos_sig) > 0) {
      mos_sig <- head(mos_sig[order(mos_sig$p.adjust), ], 8)
      enrichment_rows[["Mosquito"]] <- data.frame(
        species = "Mosquito",
        term = mos_sig$Description,
        score = -log10(mos_sig$p.adjust),
        Count = mos_sig$Count,
        stringsAsFactors = FALSE
      )
    }
  }
  
  # 2. Nature 风格 Bar 图
  if (length(enrichment_rows) > 0) {
    enrichment_table <- do.call(rbind, enrichment_rows)
    
    # 长文本自动折行，防止长出天际
    enrichment_table$term_short <- str_wrap(enrichment_table$term, width = 35)
    
    # 按得分排序，以便在图中显示有序
    enrichment_table$term_short <- factor(
      enrichment_table$term_short,
      levels = unique(enrichment_table$term_short[order(enrichment_table$score)])
    )
    
    unique_bar <- ggplot(
      enrichment_table,
      aes(x = score, y = term_short, fill = species)
    ) +
      geom_col(width = 0.65) +
      geom_text(aes(label = Count), hjust = -0.15, size = 2.2, colour = "grey20") +
      scale_fill_manual(values = c("Drosophila" = "#8FB4DC", "Mosquito" = "#EF8F98")) +
      scale_x_continuous(expand = expansion(mult = c(0, 0.25))) +
      labs(
        title = paste0(one_celltype, ": GO-BP of unique TF targets"),
        x = expression(-log[10](italic(p.adjust))),
        y = NULL, fill = NULL
      ) +
      theme_classic(base_size = 8, base_family = "sans") +
      theme(
        axis.line = element_line(linewidth = 0.35, colour = "black"),
        axis.ticks = element_line(linewidth = 0.35, colour = "black"),
        axis.text = element_text(size = 7, colour = "black"),
        axis.title.x = element_text(size = 7.5, margin = margin(t = 4)),
        plot.title = element_text(size = 8.5, face = "bold", margin = margin(b = 6)),
        legend.position = "bottom",
        legend.text = element_text(size = 6.5),
        legend.margin = margin(t = 0, b = 0),
        plot.margin = margin(6, 8, 6, 8)
      )
  } else {
    unique_bar <- ggplot() + 
      annotate("text", x = 1, y = 1, label = "No significant GO-BP term", size = 3.5, colour = "grey50") + 
      theme_void()
  }
  
  # 保存
  unique_plot <- unique_tile / unique_bar +
    plot_layout(heights = c(1.2, 1))
  
  ggsave(
    file.path(dir_figure, sprintf("Figure5_Fig%02d_e_%s_unique_tf.pdf", e_fig[one_celltype], tolower(one_celltype))),
    unique_plot, width = 8, height = 7, device = cairo_pdf
  )
}


##################################第 6 部分：TF 活性（RSS）分析--------------------------
#   6.1 common TF 的 RSS 热图（细胞类型 × 物种）
#   6.2 common TF 在两个物种间的 RSS 相关性
#   6.3 RSS 与 TF 表达的相关性
# 输出：
#   figure/task6_RSS_heatmap.pdf
#   figure/task6_RSS_cross_species_correlation.pdf
#   figure/task6_RSS_vs_expression.pdf
#   data/task6_RSS_cross_species_correlation.csv
#   data/task6_RSS_expression_correlation.csv
# 只取两个物种 RSS 里都有的 common TF。
rss_tfs <- intersect(common_tfs, intersect(rownames(fly_rss), rownames(mos_rss)))
message("RSS 分析 TF 数：", length(rss_tfs))

##########6.1 RSS 热图
rss_columns <- c(
  paste0("Dm: ", shared_celltypes),
  paste0("Aa: ", shared_celltypes)
)

rss_matrix <- matrix(
  NA_real_,
  nrow = length(rss_tfs),
  ncol = length(rss_columns),
  dimnames = list(rss_tfs, rss_columns)
)

rss_matrix[rss_tfs, 1:length(shared_celltypes)] <-
  as.matrix(fly_rss[rss_tfs, shared_celltypes, drop = FALSE])
rss_matrix[
  rss_tfs, (length(shared_celltypes) + 1):length(rss_columns)
] <- as.matrix(mos_rss[rss_tfs, shared_celltypes, drop = FALSE])

# 按物种分别做行 z-score，避免两个物种 RSS 尺度不同。
rss_z <- matrix(
  NA_real_,
  nrow = nrow(rss_matrix),
  ncol = ncol(rss_matrix),
  dimnames = dimnames(rss_matrix)
)

for (row_index in seq_len(nrow(rss_matrix))) {
  fly_values <- rss_matrix[row_index, 1:length(shared_celltypes)]
  fly_ok <- !is.na(fly_values)
  if (sum(fly_ok) >= 2 && stats::sd(fly_values[fly_ok]) > 0) {
    fly_z <- rep(NA_real_, length(fly_values))
    fly_z[fly_ok] <- (fly_values[fly_ok] - mean(fly_values[fly_ok])) /
      stats::sd(fly_values[fly_ok])
    rss_z[row_index, 1:length(shared_celltypes)] <- fly_z
  }
  
  mos_values <- rss_matrix[
    row_index, (length(shared_celltypes) + 1):length(rss_columns)
  ]
  mos_ok <- !is.na(mos_values)
  if (sum(mos_ok) >= 2 && stats::sd(mos_values[mos_ok]) > 0) {
    mos_z <- rep(NA_real_, length(mos_values))
    mos_z[mos_ok] <- (mos_values[mos_ok] - mean(mos_values[mos_ok])) /
      stats::sd(mos_values[mos_ok])
    rss_z[
      row_index, (length(shared_celltypes) + 1):length(rss_columns)
    ] <- mos_z
  }
}

# ---------- 6.2 跨物种 RSS 相关性
rss_cor_rows <- list()

for (one_tf in rss_tfs) {
  fly_values <- as.numeric(fly_rss[one_tf, shared_celltypes])
  mos_values <- as.numeric(mos_rss[one_tf, shared_celltypes])
  ok <- !is.na(fly_values) & !is.na(mos_values)
  
  if (sum(ok) >= 3 && stats::sd(fly_values[ok]) > 0 && stats::sd(mos_values[ok]) > 0) {
    cor_result <- stats::cor.test(
      fly_values[ok], mos_values[ok], method = "spearman"
    )
    rho <- unname(cor_result$estimate)
    p_value <- cor_result$p.value
  } else {
    rho <- NA_real_
    p_value <- NA_real_
  }
  
  rss_cor_rows[[one_tf]] <- data.frame(
    tf = one_tf,
    rho = rho,
    p_value = p_value,
    stringsAsFactors = FALSE
  )
}

rss_cor_table <- do.call(rbind, rss_cor_rows)
rss_cor_table$fdr <- stats::p.adjust(rss_cor_table$p_value, method = "BH")
rss_cor_table$conservation_class <- per_tf_stats$conservation_class[
  match(rss_cor_table$tf, per_tf_stats$tf)
]

write.csv(
  rss_cor_table,
  file.path(dir_data, "Figure5_result18_task6_RSS_cross_species_correlation.csv"),
  row.names = FALSE
)
print(rss_cor_table, row.names = FALSE)

# 热图行顺序：按跨物种相关性从低到高，相关性高的排在上面。
rss_order <- rss_cor_table$tf[order(rss_cor_table$rho, na.last = TRUE)]

rss_long <- as.data.frame(
  as.table(rss_z[rss_order, , drop = FALSE]),
  stringsAsFactors = FALSE
)
colnames(rss_long) <- c("tf", "celltype", "z")
rss_long <- rss_long[!is.na(rss_long$z), ]
rss_long$x <- match(rss_long$celltype, rss_columns)

y_positions <- length(rss_order):1
names(y_positions) <- rss_order
rss_long$y <- y_positions[rss_long$tf]
rss_long$tf <- factor(rss_long$tf, levels = rss_order)
rss_long$celltype <- factor(rss_long$celltype, levels = rss_columns)

rss_heatmap <- ggplot(rss_long, aes(x = x, y = y, fill = z)) +
  geom_tile(width = 0.95, height = 0.92, colour = NA) +
  geom_vline(
    xintercept = length(shared_celltypes) + 0.5,
    linetype = 2, linewidth = 0.4, colour = "grey40"
  ) +
  scale_fill_gradient2(
    low = "#2166AC", mid = "white", high = "#B2182B",
    midpoint = 0, limits = c(-z_limit, z_limit), oob = scales::squish,
    na.value = "grey90", name = "RSS z-score"
  ) +
  scale_x_continuous(
    breaks = seq_along(rss_columns),
    labels = rss_columns,
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    breaks = unname(y_positions),
    labels = rss_order,
    expand = expansion(add = c(0.5, 0.5))
  ) +
  labs(
    title = "Common TF activity (RSS) across cell types",
    subtitle = "Row z-score within each species; rows ordered by cross-species correlation",
    x = NULL, y = NULL
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7),
    axis.text.y = element_text(size = 7),
    legend.position = "bottom"
  )

ggsave(
  file.path(dir_figure, "Figure5_Fig35_f_rss_heatmap.pdf"),
  rss_heatmap, width = 8, height = 5.5, device = cairo_pdf
)


# 跨物种相关性条形图
rss_cor_table$tf <- factor(
  rss_cor_table$tf,
  levels = rss_cor_table$tf[order(rss_cor_table$rho, na.last = TRUE)]
)
rss_cor_plot <- ggplot(
  rss_cor_table,
  aes(x = rho, y = tf, fill = conservation_class)
) +
  # 柱子宽度微调
  geom_col(width = 0.65) +
  # 显著性星号：稍微调整高度，颜色改成黑色以便看清
  geom_text(
    aes(label = ifelse(is.na(fdr), "", ifelse(fdr < 0.05, "*", ""))),
    hjust = -0.4, size = 3, colour = "black"
  ) +
  # 柔和配色
  scale_fill_manual(
    values = c("Conserved regulon" = "#EF8F98", "Shared TF only" = "#8FB4DC"),
    name = NULL
  ) +
  # 增加 X 轴右侧留白，防止最长的柱子标签被切掉
  scale_x_continuous(
    expand = expansion(mult = c(0, 0.25)),
    limits = c(0, 1.0) # 强制 X 轴范围 0~1，保证所有图尺度一致
  ) +
  labs(
    title = "Common TF activity correlation between species",
    subtitle = "Spearman rho across 9 shared cell types; * = FDR < 0.05",
    x = "Spearman rho", y = NULL
  ) +
  # Nature 风格极简主题
  theme_classic(base_size = 8, base_family = "sans") +
  theme(
    # 轴线和刻度
    axis.line = element_line(linewidth = 0.35, colour = "black"),
    axis.ticks = element_line(linewidth = 0.35, colour = "black"),
    axis.ticks.length = unit(1.5, "pt"),
    # 轴文本
    axis.text.y = element_text(size = 7, colour = "black"),
    axis.text.x = element_text(size = 7, colour = "black"),
    axis.title.x = element_text(size = 7.5, margin = margin(t = 4)),
    # 标题
    plot.title = element_text(size = 9, face = "bold", margin = margin(b = 2)),
    plot.subtitle = element_text(size = 7, colour = "grey35", margin = margin(b = 6)),
    # 背景网格
    panel.grid = element_blank(),
    # 图例
    legend.position = "bottom",
    legend.text = element_text(size = 6.5),
    legend.key.size = unit(0.4, "cm"),
    legend.margin = margin(t = 0, b = 0),
    # 边距
    plot.margin = margin(8, 8, 8, 8)
  )

ggsave(
  file.path(dir_figure, "Figure5_Fig36_g_rss_correlation.pdf"),
  rss_cor_plot, width = 4.5, height = 3.5, device = cairo_pdf
)


# ---------- 6.3 RSS 与 TF 表达的相关性
rss_expr_rows <- list()

for (one_tf in rss_tfs) {
  for (one_species in c("Drosophila", "Mosquito")) {
    if (one_species == "Drosophila") {
      rss_values <- as.numeric(fly_rss[one_tf, shared_celltypes])
      if (one_tf %in% rownames(fly_tf_mean)) {
        expr_values <- as.numeric(fly_tf_mean[one_tf, shared_celltypes])
      } else {
        expr_values <- rep(NA_real_, length(shared_celltypes))
      }
    } else {
      rss_values <- as.numeric(mos_rss[one_tf, shared_celltypes])
      if (one_tf %in% rownames(mos_tf_mean)) {
        expr_values <- as.numeric(mos_tf_mean[one_tf, shared_celltypes])
      } else {
        expr_values <- rep(NA_real_, length(shared_celltypes))
      }
    }
    
    ok <- !is.na(rss_values) & !is.na(expr_values)
    if (sum(ok) >= 3 && stats::sd(rss_values[ok]) > 0 && stats::sd(expr_values[ok]) > 0) {
      cor_result <- stats::cor.test(
        rss_values[ok], expr_values[ok], method = "spearman"
      )
      rho <- unname(cor_result$estimate)
      p_value <- cor_result$p.value
    } else {
      rho <- NA_real_
      p_value <- NA_real_
    }
    
    rss_expr_rows[[paste(one_tf, one_species)]] <- data.frame(
      tf = one_tf,
      species = one_species,
      rho = rho,
      p_value = p_value,
      stringsAsFactors = FALSE
    )
  }
}

rss_expr_table <- do.call(rbind, rss_expr_rows)
write.csv(
  rss_expr_table,
  file.path(dir_data, "Figure5_result19_task6_RSS_expression_correlation.csv"),
  row.names = FALSE
)
print(rss_expr_table, row.names = FALSE)

# 宽表：一行一个 TF，分别放 fly/mos 的 RSS–expression rho。
rss_expr_wide <- data.frame(
  tf = rss_tfs,
  rho_fly = NA_real_,
  rho_mos = NA_real_,
  stringsAsFactors = FALSE
)

for (row_index in seq_len(nrow(rss_expr_wide))) {
  one_tf <- rss_expr_wide$tf[row_index]
  rss_expr_wide$rho_fly[row_index] <- rss_expr_table$rho[
    rss_expr_table$tf == one_tf & rss_expr_table$species == "Drosophila"
  ][1]
  rss_expr_wide$rho_mos[row_index] <- rss_expr_table$rho[
    rss_expr_table$tf == one_tf & rss_expr_table$species == "Mosquito"
  ][1]
}

rss_expr_wide$conservation_class <- per_tf_stats$conservation_class[
  match(rss_expr_wide$tf, per_tf_stats$tf)
]

library(ggplot2)
library(ggrepel)
rss_expr_plot <- ggplot(
  rss_expr_wide,
  aes(x = rho_fly, y = rho_mos, colour = conservation_class)
) +
  # 中心十字辅助线
  geom_hline(yintercept = 0, linetype = 2, linewidth = 0.4, colour = "grey60") +
  geom_vline(xintercept = 0, linetype = 2, linewidth = 0.4, colour = "grey60") +
  # 散点：带白边（stroke）
  geom_point(size = 2.8, alpha = 0.9, stroke = 0.5) +
  # 标签
  geom_text_repel(
    aes(label = tf),
    size = 2.2, 
    colour = "grey20", 
    family = "sans",
    max.overlaps = 30, 
    box.padding = 0.4, 
    point.padding = 0.2,
    segment.size = 0.2, 
    segment.colour = "grey60"
  ) +
  # 配色
  scale_colour_manual(
    values = c("Conserved regulon" = "#EF8F98", "Shared TF only" = "#8FB4DC"),
    name = NULL
  ) +
  # 坐标轴扩展
  scale_x_continuous(expand = expansion(mult = c(0.15, 0.15))) +
  scale_y_continuous(expand = expansion(mult = c(0.15, 0.15))) +
  
  labs(
    title = "RSS vs TF expression correlation",
    subtitle = "Spearman rho across 9 shared cell types",
    x = "Drosophila rho (RSS vs expression)",
    y = "Mosquito rho (RSS vs expression)"
  ) +
  theme_bw(base_size = 8, base_family = "sans") +
  theme(
    # 加上外围黑色边框
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.6),
    #内部网格线
    panel.grid.major = element_line(colour = "grey93", linewidth = 0.3),
    panel.grid.minor = element_blank(),
    #隐藏外围轴线
    axis.line = element_blank(),
    axis.ticks = element_line(linewidth = 0.35, colour = "black"),
    axis.ticks.length = unit(1.5, "pt"),
    #文字大小
    axis.text = element_text(size = 7, colour = "black"),
    axis.title = element_text(size = 7.5, margin = margin(t = 4, r = 4)),
    #标题
    plot.title = element_text(size = 9, face = "bold", margin = margin(b = 2)),
    plot.subtitle = element_text(size = 7, colour = "grey35", margin = margin(b = 8)),
    #图例
    legend.position = "bottom",
    legend.text = element_text(size = 6.5),
    legend.key.size = unit(0.4, "cm"),
    legend.margin = margin(t = 0, b = 0),
    #边距
    plot.margin = margin(8, 8, 8, 8)
  )


# 保存图片
ggsave(
  file.path(dir_figure, "Figure5_Fig37_h_rss_expression.pdf"),
  rss_expr_plot, width = 4.5, height = 4.5, device = cairo_pdf
)

#### GOBP enrichment of TF target sets (integrated from TFGO_mosquito.R) ----
# 无 KEGG；仅保留 GO-BP。参数与 TFGO_mosquito.R 保持一致。
tfgo_groups <- shared_celltypes
tfgo_min_genes <- 5
tfgo_max_set_size <- 500

tfgo_fly_file <- file.path(tf_data_dir, "TF_target_by_celltype_expressed_fly.csv")
tfgo_mos_file <- file.path(tf_data_dir, "TF_target_by_celltype_expressed_mosquito.csv")
tfgo_fly <- read.csv(tfgo_fly_file, check.names = FALSE, stringsAsFactors = FALSE)
tfgo_mos <- read.csv(tfgo_mos_file, check.names = FALSE, stringsAsFactors = FALSE)
tfgo_fly <- tfgo_fly[
  tfgo_fly$Celltype %in% tfgo_groups &
    as.logical(as.character(tfgo_fly$Target_in_matrix)), ,
  drop = FALSE
]
tfgo_mos <- tfgo_mos[
  tfgo_mos$Celltype %in% tfgo_groups &
    as.logical(as.character(tfgo_mos$Target_in_matrix)), ,
  drop = FALSE
]

tfgo_shared_tfs <- sort(intersect(unique(tfgo_fly$TF), unique(tfgo_mos$TF)))
tfgo_fly_only_tfs <- sort(setdiff(unique(tfgo_fly$TF), unique(tfgo_mos$TF)))
tfgo_mos_only_tfs <- sort(setdiff(unique(tfgo_mos$TF), unique(tfgo_fly$TF)))

tfgo_fly_by_tf <- split(toupper(tfgo_fly$Target), tfgo_fly$TF)
tfgo_mos_by_tf <- split(toupper(tfgo_mos$Target), tfgo_mos$TF)

tfgo_shared_membership <- list()
tfgo_fly_specific <- list()
tfgo_mos_specific <- list()
for (one_tf in tfgo_shared_tfs) {
  fg <- unique(tfgo_fly_by_tf[[one_tf]])
  mg <- unique(tfgo_mos_by_tf[[one_tf]])
  if (is.null(fg)) fg <- character(0)
  if (is.null(mg)) mg <- character(0)
  tfgo_shared_membership[[one_tf]] <- intersect(fg, mg)
  tfgo_fly_specific[[one_tf]] <- setdiff(fg, mg)
  tfgo_mos_specific[[one_tf]] <- setdiff(mg, fg)
}

tfgo_make_long <- function(x, set_name) {
  if (length(x) == 0L || sum(lengths(x)) == 0L) return(NULL)
  data.frame(
    Scope = "All_shared_groups", Set = set_name,
    TF = rep(names(x), lengths(x)),
    Target = unlist(x, use.names = FALSE),
    stringsAsFactors = FALSE
  )
}

tfgo_membership <- rbind(
  tfgo_make_long(tfgo_shared_membership, "Shared_TF_shared_target"),
  tfgo_make_long(tfgo_fly_specific, "Shared_TF_fly_specific_target"),
  tfgo_make_long(tfgo_mos_specific, "Shared_TF_mosquito_specific_target")
)

tfgo_fly_only <- tfgo_fly[tfgo_fly$TF %in% tfgo_fly_only_tfs, , drop = FALSE]
tfgo_mos_only <- tfgo_mos[tfgo_mos$TF %in% tfgo_mos_only_tfs, , drop = FALSE]
if (nrow(tfgo_fly_only) > 0L) {
  tfgo_membership <- rbind(
    tfgo_membership,
    data.frame(
      Scope = "All_shared_groups", Set = "Fly_only_TF_target",
      TF = tfgo_fly_only$TF, Target = toupper(tfgo_fly_only$Target),
      stringsAsFactors = FALSE
    )
  )
}
if (nrow(tfgo_mos_only) > 0L) {
  tfgo_membership <- rbind(
    tfgo_membership,
    data.frame(
      Scope = "All_shared_groups", Set = "Mosquito_only_TF_target",
      TF = tfgo_mos_only$TF, Target = toupper(tfgo_mos_only$Target),
      stringsAsFactors = FALSE
    )
  )
}
tfgo_sets <- lapply(split(tfgo_membership$Target, tfgo_membership$Set), unique)

# 背景：两物种靶基因并集
tfgo_valid <- AnnotationDbi::keys(org.Dm.eg.db, keytype = "SYMBOL")
tfgo_symbol_map <- data.frame(
  upper = toupper(tfgo_valid), SYMBOL = tfgo_valid,
  stringsAsFactors = FALSE
)
tfgo_dup <- duplicated(tfgo_symbol_map$upper) |
  duplicated(tfgo_symbol_map$upper, fromLast = TRUE)
tfgo_symbol_map <- tfgo_symbol_map[!tfgo_dup, , drop = FALSE]
tfgo_map <- function(x) {
  x <- trimws(as.character(x))
  tfgo_symbol_map$SYMBOL[match(toupper(x), tfgo_symbol_map$upper)]
}
tfgo_map_unique <- function(x) {
  y <- tfgo_map(x)
  unique(y[!is.na(y) & y != ""])
}
tfgo_universe <- tfgo_map_unique(unique(c(tfgo_fly$Target, tfgo_mos$Target)))

# 与 Figure3 功能富集相同的排除规则
tfgo_pathway_exclude <- paste(
  "RNA", "rRNA", "mRNA", "tRNA", "translation", "ribosom", "spliceos", "transcription",
  "nucleobase", "nucleoside", "nucleotide", "ribonucle",
  "oxidative phosphorylation", "electron transport", "respirasome", "respiratory chain",
  "ATP synthesis", "ATP metabolic", "cellular respiration", "aerobic respiration",
  "energy derivation", "generation of precursor metabolites and energy",
  "mitochondrial ATP", "mitochondrial electron", "proton-transporting", "hydrogen-transporting",
  "NADH", "ubiquinone", "fatty acid beta-oxidation", "fatty acid oxidation", "lipid oxidation",
  "canonical glycolysis", "glycolytic process", "gluconeogenesis",
  "glucose catabolic", "glucose metabolic", "hexose catabolic", "monosaccharide catabolic",
  "proton transmembrane transport", "proton motive force", "chemiosmotic",
  "mitochondrion organization", "mitochondrial respiratory chain",
  sep = "|"
)

tfgo_enrich <- function(genes, set_name) {
  genes <- intersect(tfgo_map_unique(genes), tfgo_universe)
  if (length(genes) < tfgo_min_genes) return(NULL)
  ego <- tryCatch(
    clusterProfiler::enrichGO(
      gene = genes, universe = tfgo_universe,
      OrgDb = org.Dm.eg.db, keyType = "SYMBOL", ont = "BP",
      pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1,
      readable = TRUE, minGSSize = tfgo_min_genes, maxGSSize = tfgo_max_set_size
    ),
    error = function(e) NULL
  )
  if (is.null(ego)) return(NULL)
  out <- as.data.frame(ego)
  if (nrow(out) == 0L) return(NULL)
  out$Scope <- "All_shared_groups"
  out$Set <- set_name
  out$Collection <- "GO_BP"
  out$InputGeneN <- length(genes)
  out$BackgroundN <- length(tfgo_universe)
  out <- out[!grepl(tfgo_pathway_exclude, out$Description, ignore.case = TRUE), , drop = FALSE]
  out[out$pvalue < 0.05, , drop = FALSE]
}

tfgo_results <- lapply(names(tfgo_sets), function(s) tfgo_enrich(tfgo_sets[[s]], s))
names(tfgo_results) <- names(tfgo_sets)
tfgo_sig <- dplyr::bind_rows(tfgo_results)
tfgo_sig <- tfgo_sig[order(tfgo_sig$pvalue), , drop = FALSE]

tfgo_set_names <- c(
  "Fly_only_TF_target", "Mosquito_only_TF_target",
  "Shared_TF_shared_target", "Shared_TF_fly_specific_target",
  "Shared_TF_mosquito_specific_target"
)
tfgo_set_labels <- c(
  "Fly_only_TF_target" = "Fly only",
  "Mosquito_only_TF_target" = "Mosquito only",
  "Shared_TF_shared_target" = "Shared TF\nshared",
  "Shared_TF_fly_specific_target" = "Shared TF\nfly-specific",
  "Shared_TF_mosquito_specific_target" = "Shared TF\nmosquito-specific"
)
tfgo_set_labels <- tfgo_set_labels[tfgo_set_names]

tfgo_top <- tfgo_sig %>%
  dplyr::group_by(Set) %>%
  dplyr::arrange(pvalue, .by_group = TRUE) %>%
  dplyr::slice_head(n = 10) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    Term = stringr::str_wrap(Description, 30),
    Set_label = factor(tfgo_set_labels[Set], levels = tfgo_set_labels)
  )

tfgo_summary <- data.frame(
  Scope = "All_shared_groups",
  Set = tfgo_set_names,
  n_targets_raw = as.integer(sapply(tfgo_sets[tfgo_set_names], function(x) length(unique(x)))),
  n_targets_mapped = as.integer(sapply(tfgo_sets[tfgo_set_names], function(x) length(tfgo_map_unique(x)))),
  stringsAsFactors = FALSE
)
tfgo_summary$Set <- factor(tfgo_summary$Set, levels = tfgo_set_names)
tfgo_summary$Set_label <- factor(tfgo_set_labels[tfgo_summary$Set], levels = tfgo_set_labels)

write.csv(tfgo_membership,
          file.path(dir_data, "Figure5_result21_tf_target_sets_long.csv"),
          row.names = FALSE)
write.csv(tfgo_summary,
          file.path(dir_data, "Figure5_result22_tf_target_set_summary.csv"),
          row.names = FALSE)
write.csv(tfgo_sig,
          file.path(dir_data, "Figure5_result23_tf_target_GOBP_significant.csv"),
          row.names = FALSE)
write.csv(tfgo_top,
          file.path(dir_data, "Figure5_result24_tf_target_GOBP_top10.csv"),
          row.names = FALSE)

tfgo_diag <- data.frame(
  Scope = "All_shared_groups",
  Set = names(tfgo_results),
  Collection = "GO_BP",
  InputGeneN = as.integer(sapply(names(tfgo_results), function(s) length(intersect(tfgo_map_unique(tfgo_sets[[s]]), tfgo_universe)))),
  BackgroundN = length(tfgo_universe),
  SignificantTerms = as.integer(sapply(tfgo_results, nrow)),
  stringsAsFactors = FALSE
)
write.csv(tfgo_diag,
          file.path(dir_data, "Figure5_result25_tf_target_GOBP_diagnostics.csv"),
          row.names = FALSE)

# 图1：target set 大小
p_tfgo_summary <- ggplot(tfgo_summary, aes(x = Set_label, y = n_targets_mapped, fill = Set)) +
  geom_col(width = 0.65) +
  geom_text(aes(label = n_targets_mapped), hjust = -0.2, size = 3) +
  coord_flip() +
  scale_fill_manual(values = c(
    "Fly_only_TF_target" = "#7FB069",
    "Mosquito_only_TF_target" = "#E07A5F",
    "Shared_TF_shared_target" = "#4C72B0",
    "Shared_TF_fly_specific_target" = "#2C7FB8",
    "Shared_TF_mosquito_specific_target" = "#D98E04"
  ), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(
    x = NULL, y = "Unique expressed targets",
    title = "TF target-set sizes (all shared groups)",
    subtitle = "Unique expressed targets after mapping to target background"
  ) +
  theme_bw(base_size = 8) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold", size = 9),
    plot.subtitle = element_text(size = 7, colour = "grey35"),
    axis.text = element_text(size = 7, colour = "black"),
    plot.margin = margin(8, 10, 8, 8)
  )

ggsave(file.path(dir_figure, "Figure5_Fig41_i_tf_target_set_summary.pdf"),
       p_tfgo_summary, width = 7.5, height = 4.5, device = cairo_pdf)

# 图2：GO-BP 气泡图
p_tfgo_go <- ggplot(
  tfgo_top,
  aes(x = 1, y = Term, size = Count, colour = -log10(pvalue))
) +
  geom_point() +
  facet_wrap(~ Set_label, scales = "free_y", ncol = 5) +
  scale_colour_gradient(low = "#FDBF6F", high = "#B2182B", name = "-log10(P)") +
  scale_size_continuous(name = "Target genes", range = c(2, 5)) +
  scale_x_continuous(limits = c(0.5, 1.5), breaks = NULL) +
  theme_bw(base_size = 8) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    panel.grid = element_blank(),
    plot.title = element_text(face = "bold"),
    legend.position = "bottom",
    legend.box = "horizontal",
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 6, colour = "black"),
    strip.clip = "off",
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
    plot.margin = margin(5, 20, 5, 5, unit = "pt")
  ) +
  labs(
    x = NULL, y = NULL,
    title = "GO-BP enrichment of TF target sets",
    subtitle = "Top 10 terms per target set (or all available); nominal P < 0.05"
  )

ggsave(file.path(dir_figure, "Figure5_Fig42_i_tf_target_GOBP_enrichment.pdf"),
       p_tfgo_go, width = 10, height = 4, device = cairo_pdf)

message("TF target GO-BP integration complete: Figure5_Fig41/42")
