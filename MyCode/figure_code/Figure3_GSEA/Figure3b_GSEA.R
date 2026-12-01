# ============================================================================
# Figure3b-GSEA：GO-BP GSEA 的整理与主图筛选
#
# 输入（原始数据）：
#   data/Figure3b_data01_Cholinergic_GSEA.csv / .rds
#   ... data08_Poxn
#
# 输出：
#   data/Figure3b_result01_GSEA_all_celltypes.csv
#   data/Figure3b_result02_selected_NES_long.csv
#   data/Figure3b_result03_top5_dotplot_data.csv
#   data/Figure3b_result04_curve_ridge_terms.csv
#   figure/Figure3b_Fig01 ... Fig10
#
# 说明：
#   CSV 用于汇总/热图/点图；RDS 为 clusterProfiler gseaResult，
#   用于 gseaplot2 富集曲线和 ridgeplot 山脊图。
# ============================================================================
select <- dplyr::select
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(pheatmap)
  library(RColorBrewer)
  library(forcats)
  library(enrichplot)
})

base_dir   <- "/data/home/caojt/SIBE_2/final_verified/Figure3_repro/Figure3b-GSEA"
data_dir   <- file.path(base_dir, "data")
figure_dir <- file.path(base_dir, "figure")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

cell_types <- c("Cholinergic", "GABAergic", "Glia", "Glutamatergic",
                "Kenyon", "Monoaminergic", "Neuropeptidergic", "Poxn")

# 展示时排除 RNA 相关与能量代谢相关 term
pathway_exclude <- paste(c(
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
  "mitochondrion organization", "mitochondrial respiratory chain"
), collapse = "|")

# ---------------------------------------------------------------------------
# 1. 读取 8 个细胞类型的原始 GSEA 结果并合并
# ---------------------------------------------------------------------------
gsea_list <- list()
for (i in seq_along(cell_types)) {
  ct <- cell_types[i]
  csv_file <- file.path(
    data_dir,
    sprintf("Figure3b_data%02d_%s_GSEA.csv", i, ct)
  )
  one <- read.csv(csv_file, stringsAsFactors = FALSE, check.names = FALSE)
  one$CellType <- ct
  gsea_list[[ct]] <- one
}
gsea_all <- bind_rows(gsea_list) %>%
  mutate(p_use = ifelse(!is.na(p.adjust) & p.adjust < 0.05, p.adjust, pvalue))

choose_std <- function(df) {
  if (nrow(df) == 0) return("p")
  if (all(!is.na(df$p.adjust) & df$p.adjust < 0.05)) "padj" else "p"
}

write.csv(
  gsea_all,
  file.path(data_dir, "Figure3b_result01_GSEA_all_celltypes.csv"),
  row.names = FALSE
)

# ---------------------------------------------------------------------------
# 2. Fig01：选中 term 的 NES 热图
#
# 选择逻辑：
#   - 负 NES：突触传递、行为、学习记忆、突触囊泡与神经递质转运；
#   - 正 NES：Glia 的 receptor signaling / response to endogenous stimulus。
# 展示时排除 RNA 相关与能量代谢相关 term。
# ---------------------------------------------------------------------------
selected_terms <- c(
  "trans-synaptic signaling",
  "synaptic signaling",
  "chemical synaptic transmission",
  "anterograde trans-synaptic signaling",
  "behavior",
  "learning or memory",
  "cognition",
  "cell-cell signaling",
  "nervous system process",
  "enzyme-linked receptor protein signaling pathway",
  "response to endogenous stimulus",
  "cellular response to endogenous stimulus",
  "synaptic vesicle cycle",
  "neurotransmitter transport",
  "circadian rhythm",
  "chemosensory behavior"
)

sub <- gsea_all %>%
  filter(Description %in% selected_terms, !is.na(p_use), p_use < 0.05)

fig01_std <- choose_std(sub)
sub <- sub %>%
  mutate(p_display = if (fig01_std == "padj") p.adjust else pvalue) %>%
  filter(!is.na(p_display), p_display < 0.05)

nes_long <- sub %>%
  dplyr::select(Description, CellType, NES, pvalue, p.adjust, p_use, p_display, setSize) %>%
  mutate(CellType = factor(CellType, levels = cell_types))
write.csv(
  nes_long,
  file.path(data_dir, "Figure3b_result02_selected_NES_long.csv"),
  row.names = FALSE
)

nes_mat <- nes_long %>%
  dplyr::select(Description, CellType, NES) %>%   # 加上 dplyr::
  pivot_wider(names_from = CellType, values_from = NES) %>%
  tibble::column_to_rownames("Description")

padj_mat <- nes_long %>%
  select(Description, CellType, p_display) %>%
  pivot_wider(names_from = CellType, values_from = p_display) %>%
  tibble::column_to_rownames("Description")

nes_mat  <- nes_mat[selected_terms, cell_types, drop = FALSE]
padj_mat <- padj_mat[selected_terms, cell_types, drop = FALSE]
# 不显著（含 P 校正后与名义 P 均不显著）的格子不展示 NES
nes_mat[is.na(padj_mat) | padj_mat >= 0.05] <- NA

star_mat <- matrix("", nrow = nrow(nes_mat), ncol = ncol(nes_mat),
                   dimnames = dimnames(nes_mat))
star_mat[!is.na(padj_mat) & padj_mat < 0.001] <- "***"
star_mat[!is.na(padj_mat) & padj_mat >= 0.001 & padj_mat < 0.01] <- "**"
star_mat[!is.na(padj_mat) & padj_mat >= 0.01 & padj_mat < 0.05] <- "*"
star_mat[is.na(padj_mat)] <- "-"

wrap_term <- function(x, width = 60) {
  vapply(strwrap(x, width = width, simplify = FALSE),
         paste, collapse = "\n", FUN.VALUE = character(1))
}

nes_lim <- max(abs(nes_mat), na.rm = TRUE)

pdf(file.path(figure_dir, "Figure3b_Fig01_GSEA_NES_heatmap.pdf"),
    width = 6.5, height = 8)
# 定义柔和的红蓝配色（深蓝 -> 纯白 -> 砖红）
soft_colors <- colorRampPalette(c("#4575B4", "#91BFDB", "#E0F3F8", "#FFFFFF", "#FEE090", "#FC8D59", "#D73027"))(100)

pheatmap(
  nes_mat,
  cluster_rows = FALSE, cluster_cols = FALSE,
  display_numbers = star_mat,
  number_color = "black", fontsize_number = 7,
  labels_row = wrap_term(selected_terms, 45),
  fontsize_row = 8.0, fontsize_col = 8,
  color = soft_colors,  # <--- 替换为自定义的柔和配色
  breaks = seq(-nes_lim, nes_lim, length.out = 101),
  na_col = "grey90", border_color = "white", # 边框改为白色，看起来更清爽
  angle_col = "45",  
  main = "GO-BP GSEA: selected terms across cell types (* p<0.05, ** p<0.01, *** p<0.001)"
)
dev.off()

# ---------------------------------------------------------------------------
# 3. Fig02：各细胞类型 top5 GSEA 通路点图
# ---------------------------------------------------------------------------
top_dot <- gsea_all %>%
  filter(p.adjust < 0.05) %>%
  filter(!grepl(pathway_exclude, Description, ignore.case = TRUE)) %>%
  group_by(CellType) %>%
  arrange(pvalue, .by_group = TRUE) %>%
  slice_head(n = 5) %>%
  ungroup() %>%
  mutate(
    Term = wrap_term(Description, 48),
    neglog10padj = -log10(p_use),
    Key = fct_reorder(paste0(CellType, "|", Term), pvalue, .desc = TRUE)
  )

write.csv(
  top_dot %>%
    select(CellType, Description, NES, pvalue, p.adjust, p_use, setSize, Term),
  file.path(data_dir, "Figure3b_result03_top5_dotplot_data.csv"),
  row.names = FALSE
)

p_dot <- ggplot(top_dot, aes(x = NES, y = Key)) +
  geom_segment(aes(x = 0, xend = NES, yend = Key), colour = "grey80") +
  geom_point(aes(size = setSize, colour = neglog10padj)) +
  scale_y_discrete(labels = function(x) sub("^[^|]*\\|", "", x)) +
  scale_colour_gradientn(
    colours = c("#FFD966", "#F4795B", "#B22D4B"),
    name = expression(-log[10]("Padj"))
  ) +
  scale_size_continuous(name = "Gene set size", range = c(1.5, 7)) +
  facet_wrap(~ CellType, scales = "free_y", ncol = 4) +
  labs(x = "NES", y = NULL,
       title = "GO-BP: top5 GSEA pathways per cell type") +
  theme_bw(base_size = 10) +
  theme(
    strip.text = element_text(size = 9, face = "bold"),
    panel.grid.minor = element_blank()
  )

ggsave(
  file.path(figure_dir, "Figure3b_Fig02_GSEA_top5_dotplot.pdf"),
  p_dot, width = 17, height = 8.5, device = cairo_pdf
)

# ---------------------------------------------------------------------------
# 4. Fig03–Fig06：选中细胞类型的 GSEA 富集曲线
#     Fig07–Fig10：对应细胞类型的 ridgeplot
#
# 选择 Glia / Monoaminergic / Poxn / Cholinergic：
#   - Glia：positive receptor signaling + negative synaptic；
#   - Monoaminergic / Poxn：突触/行为负向富集最明显；
#   - Cholinergic：突触 + 线粒体代谢负向富集。
# ---------------------------------------------------------------------------
plot_celltypes <- c("Glia", "Monoaminergic", "Poxn", "Cholinergic")
plot_index     <- c(Glia = 3, Monoaminergic = 4, Poxn = 5, Cholinergic = 6)
ridge_index    <- c(Glia = 7, Monoaminergic = 8, Poxn = 9, Cholinergic = 10)

curve_rows <- list()

for (ct in plot_celltypes) {
  i <- match(ct, cell_types)
  rds_file <- file.path(
    data_dir,
    sprintf("Figure3b_data%02d_%s_GSEA.rds", i, ct)
  )
  res <- readRDS(rds_file)
  res_df <- as.data.frame(res)
  res_df$p_use <- ifelse(!is.na(res_df$p.adjust) & res_df$p.adjust < 0.05,
                         res_df$p.adjust, res_df$pvalue)
  res_df <- res_df[!grepl(pathway_exclude, res_df$Description, ignore.case = TRUE), ]
  res_df <- res_df[!is.na(res_df$p_use) & res_df$p_use < 0.05, ]
  res_df <- res_df[order(res_df$p_use), ]

  res_display <- res
  res_display@result$p_use <- ifelse(
    !is.na(res_display@result$p.adjust) & res_display@result$p.adjust < 0.05,
    res_display@result$p.adjust, res_display@result$pvalue
  )
  res_display@result <- res_display@result[
    !grepl(pathway_exclude, res_display@result$Description, ignore.case = TRUE) &
      !is.na(res_display@result$p_use) & res_display@result$p_use < 0.05, , drop = FALSE
  ]

  # 每个细胞类型取 top3 term 画富集曲线
  ids <- head(res_df$ID, 3)
  p_curve <- tryCatch(
    gseaplot2(
      res, geneSetID = ids, pvalue_table = FALSE,
      title = paste0("GO-BP | ", ct,
                     " (NES=", paste(round(res_df$NES[match(ids, res_df$ID)], 2),
                                     collapse = ", "), ")")
    ),
    error = function(e) NULL
  )
  if (!is.null(p_curve)) {
    ggsave(
      file.path(
        figure_dir,
        sprintf("Figure3b_Fig%02d_%s_GSEA_curve.pdf", plot_index[[ct]], ct)
      ),
      p_curve, width = 10.5, height = 7, device = cairo_pdf
    )
  }

  # ridgeplot 展示 top12 term 的 log2FC 分布
  p_ridge <- tryCatch(
    ridgeplot(res_display, showCategory = 8, fill = "pvalue") +
      labs(title = paste0("GO-BP | ", ct)),
    error = function(e) NULL
  )
  if (!is.null(p_ridge)) {
    ggsave(
      file.path(
        figure_dir,
        sprintf("Figure3b_Fig%02d_%s_GSEA_ridge.pdf", ridge_index[[ct]], ct)
      ),
      p_ridge, width = 12.5, height = 7.5, device = cairo_pdf
    )
  }

  curve_rows[[ct]] <- data.frame(
    CellType = ct,
    CurveFigure = sprintf("Fig%02d", plot_index[[ct]]),
    RidgeFigure = sprintf("Fig%02d", ridge_index[[ct]]),
    TopTerms = paste(res_df$Description[1:3], collapse = "; "),
    TopNES = paste(round(res_df$NES[1:3], 2), collapse = "; "),
    stringsAsFactors = FALSE
  )
}

write.csv(
  bind_rows(curve_rows),
  file.path(data_dir, "Figure3b_result04_curve_ridge_terms.csv"),
  row.names = FALSE
)

message("Figure3b-GSEA 完成：", figure_dir)

# ---------------------------------------------------------------------------
# 5. Fig11–Fig13：补充 GSEA 气泡图 / lollipop
#
# 对应 results/GSEA/气泡图 中的展示思路：
#   Fig11：多个细胞类型共享的 down GSEA term（synaptic / behavior / energy）；
#   Fig12：多个细胞类型共享的 up GSEA term（receptor / hormone / lipid）；
#   Fig13：选中 10 条通路的 lollipop，按 Synaptic / Behavior / Glial receptor 三类分组。
# ---------------------------------------------------------------------------
down_terms <- c(
  "chemical synaptic transmission",
  "synaptic vesicle cycle",
  "learning or memory",
  "circadian rhythm",
  "chemosensory behavior",
  "neurotransmitter transport",
  "response to ethanol",
  "behavior"
)

up_terms <- c(
  "response to endogenous stimulus",
  "cellular response to hormone stimulus",
  "fatty acid metabolic process",
  "neuropeptide signaling pathway",
  "lipid modification",
  "response to insulin",
  "cell surface receptor protein tyrosine kinase signaling pathway",
  "lipid catabolic process"
)

make_common_bubble <- function(change = c("down", "up"), terms, min_cell,
                               fig_no, low_col, high_col, out_file) {
  change <- match.arg(change)

  sub <- gsea_all %>%
    filter(Description %in% terms, !is.na(p_use), p_use < 0.05)
  if (change == "down") {
    sub <- sub %>% filter(NES < 0)
  } else {
    sub <- sub %>% filter(NES > 0)
  }

  keep <- sub %>%
    count(Description) %>%
    filter(n >= min_cell) %>%
    pull(Description)
  sub <- sub %>% filter(Description %in% keep)

  bubble_std <- choose_std(sub)
  sub <- sub %>%
    mutate(p_display = if (bubble_std == "padj") p.adjust else pvalue) %>%
    filter(!is.na(p_display), p_display < 0.05) %>%
    mutate(
      Description = factor(Description, levels = rev(terms[terms %in% keep])),
      CellType = factor(CellType, levels = cell_types),
      score = -log10(pmax(p_display, 1e-10))
    )

  write.csv(
    sub %>%
      select(Description, CellType, NES, pvalue, p.adjust, p_use, p_display, score, setSize),
    file.path(data_dir, out_file),
    row.names = FALSE
  )

  p <- ggplot(sub, aes(x = CellType, y = Description)) +
    geom_point(aes(colour = NES, size = score)) +
    scale_colour_gradient(low = low_col, high = high_col, name = "NES") +
    scale_size_continuous(range = c(1.5, 7),
                          name = expression(-log[10]("P"))) +
    labs(
      x = NULL, y = NULL,
      title = paste0("Shared GSEA ", change, " programs across cell types"),
      subtitle = paste0(if (bubble_std == "padj") "p.adjust < 0.05" else "nominal P < 0.05",
                        "; detected in at least ", min_cell, " cell types")
    ) +
    scale_y_discrete(labels = function(x) wrap_term(x, 30)) +
    theme_bw(base_size = 10) +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1,
                                 colour = "black", size = 9),
      axis.text.y = element_text(colour = "black", size = 8),
      plot.margin = margin(5, 10, 5, 20),
      plot.title = element_text(face = "bold"),
      plot.subtitle = element_text(size = 8.5, colour = "grey35"),
      legend.title = element_text(size = 8),
      legend.text = element_text(size = 7)
    )

  ggsave(
    file.path(figure_dir, sprintf("Figure3b_Fig%02d_%s.pdf", fig_no,
                                  ifelse(change == "down",
                                         "GSEA_common_down_bubble",
                                         "GSEA_common_up_bubble"))),
    p, width = 11.5, height = 5.5, device = cairo_pdf
  )
}

make_common_bubble(
  change = "down", terms = down_terms, min_cell = 4,
  fig_no = 11, low_col = "#014f84", high_col = "#58bbfe",
  out_file = "Figure3b_result05_common_down_bubble_data.csv"
)

make_common_bubble(
  change = "up", terms = up_terms, min_cell = 2,
  fig_no = 12, low_col = "darksalmon", high_col = "#CD5C5C",
  out_file = "Figure3b_result06_common_up_bubble_data.csv"
)

# lollipop：每个 term 取 p.adjust 最小的一个细胞类型展示
lollipop_ids <- c(
  "GO:0099537", "GO:0099003", "GO:0048499", "GO:0140029", "GO:0007268",
  "GO:0007269", "GO:0007626", "GO:0007612", "GO:0007611", "GO:0007167"
)

lollipop <- gsea_all %>%
  filter(ID %in% lollipop_ids) %>%
  mutate(p_use = ifelse(!is.na(p.adjust) & p.adjust < 0.05, p.adjust, pvalue)) %>%
  filter(!is.na(p_use), p_use < 0.05) %>%
  group_by(ID) %>%
  slice_min(order_by = p_use, n = 1, with_ties = FALSE) %>%
  ungroup()

lollipop_std <- choose_std(lollipop)
lollipop <- lollipop %>%
  mutate(p_display = if (lollipop_std == "padj") p.adjust else pvalue) %>%
  filter(!is.na(p_display), p_display < 0.05) %>%
  mutate(
    category = case_when(
      ID %in% c("GO:0099537", "GO:0099003", "GO:0048499",
                "GO:0140029", "GO:0007268", "GO:0007269") ~ "Synaptic Signaling & Vesicle Cycle",
      ID %in% c("GO:0007611", "GO:0007612", "GO:0007626") ~ "Behavior & Cognition",
      ID == "GO:0007167" ~ "Glial Receptor Signaling",
      TRUE ~ "Other"
    ),
    log10p = -log10(pmax(p_display, 1e-10)),
    significance = case_when(
      p_display < 0.001 ~ "***",
      p_display < 0.01  ~ "**",
      p_display < 0.05  ~ "*",
      TRUE ~ "ns"
    )
  )

category_levels <- c("Synaptic Signaling & Vesicle Cycle",
                     "Behavior & Cognition",
                     "Glial Receptor Signaling")
lollipop$category <- factor(lollipop$category, levels = category_levels)
lollipop <- lollipop %>%
  arrange(category, desc(NES)) %>%
  mutate(Description = factor(Description, levels = rev(Description)))

write.csv(
  lollipop %>%
    select(ID, Description, CellType, NES, pvalue, p.adjust, p_use, p_display, setSize,
           category, log10p, significance),
  file.path(data_dir, "Figure3b_result07_lollipop_selected_terms.csv"),
  row.names = FALSE
)

category_colors <- c(
  "Synaptic Signaling & Vesicle Cycle" = "#A8D5E2",
  "Behavior & Cognition"               = "#FAD9A0",
  "Glial Receptor Signaling"           = "#C9A8D4"
)

p_lollipop <- ggplot(lollipop, aes(x = NES, y = Description)) +
  geom_segment(aes(x = 0, xend = NES, y = Description, yend = Description,
                   colour = category), linewidth = 1.4) +
  geom_point(aes(fill = NES, size = log10p),
             shape = 21, colour = "grey35", stroke = 0.5) +
  geom_text(aes(label = significance,
                x = ifelse(NES > 0, NES + 0.08, NES - 0.08)),
            size = 3.6, vjust = 0.5,
            hjust = ifelse(lollipop$NES > 0, 0, 1)) +
  geom_vline(xintercept = 0, linetype = "solid", colour = "grey65", linewidth = 0.5) +
  scale_colour_manual(values = category_colors, name = "Category") +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                       midpoint = 0, name = "NES") +
  scale_size_continuous(range = c(2, 8), name = expression(-log[10]("P"))) +
  scale_y_discrete(labels = function(x) wrap_term(x, 42)) +
  labs(
    title = "Selected GSEA pathways across cell types",
    subtitle = "Best cell type per term; grouped by synaptic, behavior and glial signaling",
    x = "NES", y = NULL
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
    axis.text.y = element_text(size = 8.5, colour = "black"),
    axis.text.x = element_text(size = 9),
    plot.margin = margin(5, 10, 5, 20),
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(size = 8.5, colour = "grey35"),
    legend.position = "right"
  )

ggsave(
  file.path(figure_dir, "Figure3b_Fig13_GSEA_selected_lollipop.pdf"),
  p_lollipop, width = 10.5, height = 7, device = cairo_pdf
)
