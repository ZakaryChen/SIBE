# 补充用户 R 包路径（仅复现运行环境）
user_lib <- path.expand("~/R/x86_64-pc-linux-gnu-library/4.4")
if (dir.exists(user_lib)) .libPaths(unique(c(user_lib, .libPaths())))

#############################GO功能富集--------
# GO 富集结果可视化
library(data.table)
library(ggplot2)
library(dplyr)
library(stringr)
library(readr)
library(tidyr)
library(forcats)
library(patchwork)
library(RColorBrewer)
options(device = function(...) grDevices::pdf(file.path(tempdir(), "fig3_implicit_device.pdf")))
# 公共配色
dir_colors <- c(
  "up"   = "#D95F5F",  # 柔和珊瑚红
  "down" = "#4A7BB7"   # 经典灰蓝色
)
# 展示时排除 RNA 相关与能量代谢相关 term；top 展示会自动向后续 term 递补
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
# 富集网络图额外排除：RNA/翻译类以及所有线粒体/能量代谢相关 term
network_exclude <- paste(
  pathway_exclude,
  "mitochondri|oxidative stress|glucose homeostasis",
  sep = "|"
)

# 1. 参数设置
enrich_root <- path.expand("/data/home/caojt/SIBE_2/final_verified/Figure3_repro/Figure3-GO/data/GO")
plot_root   <- path.expand("/data/home/caojt/SIBE_2/final_verified/Figure3_repro/Figure3-GO/figure_numbered/")
dir.create(plot_root, recursive = TRUE, showWarnings = FALSE)
ontologies <- c("BP")

######每个方向展示的 term
top_n_term <- 15
# 绘图主题
theme_go <- theme_bw(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "grey92"),
    axis.text.y     = element_text(size = 10),
    axis.text.x     = element_text(size = 10),
    plot.title      = element_text(face = "bold", hjust = 0.5),
    strip.background = element_rect(fill = "grey90", color = NA),
    strip.text      = element_text(face = "bold")
  )

# 2. 读取汇总结果
read_go_summary <- function(ont) {
  f <- file.path(enrich_root, ont, paste0("ALL_GO_", ont, "_summary.csv"))
  if (!file.exists(f)) return(NULL)
  df <- read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
  if (nrow(df) == 0) return(NULL)
  df$Ontology <- ont
  df
}

go_all <- bind_rows(lapply(ontologies, read_go_summary)) |>
  mutate(p_use = ifelse(!is.na(p.adjust) & p.adjust < 0.05, p.adjust, pvalue))

# 计算 gene ratio
go_all <- go_all |>
  mutate(
    GeneRatio_num = as.numeric(sub("/.*", "", GeneRatio)),
    GeneRatio_den = as.numeric(sub(".*/", "", GeneRatio)),
    GeneRatio_val = GeneRatio_num / GeneRatio_den,
    Direction = factor(Direction, levels = c("up", "down")),
    p_use = ifelse(!is.na(p.adjust) & p.adjust < 0.05, p.adjust, pvalue),
    neg_log10_padj = -log10(p_use),
    Description_short = ifelse(
      nchar(Description) > 60,
      paste0(substr(Description, 1, 57), "..."),
      Description
    )
  )

# 每张图统一显著性标准：全部达到 padj 则用 padj，否则该图统一用名义 P
choose_std <- function(df) {
  if (nrow(df) == 0) return("p")
  if (all(!is.na(df$p.adjust) & df$p.adjust < 0.05)) "padj" else "p"
}
p_display <- function(df, std) {
  df$p_display <- if (std == "padj") df$p.adjust else df$pvalue
  df
}
fig_std_log <- list()


#######单细胞类型 up/down 并列条形图------
make_bar <- function(df_sub, title_txt, force_std = NULL) {
  df_sub <- df_sub |>
    filter(!grepl(pathway_exclude, Description, ignore.case = TRUE)) |>
    filter(!is.na(p_use), p_use < 0.05)
  if (nrow(df_sub) == 0) return(NULL)

  if (!is.null(force_std) && force_std == "p") {
    df_top <- df_sub |>
      filter(!is.na(pvalue), pvalue < 0.05) |>
      arrange(pvalue) |>
      slice_head(n = top_n_term)
    std <- "p"
  } else if (!is.null(force_std) && force_std == "padj") {
    df_top <- df_sub |>
      filter(!is.na(p.adjust), p.adjust < 0.05) |>
      arrange(p.adjust) |>
      slice_head(n = top_n_term)
    std <- "padj"
  } else {
    df_top <- df_sub |>
      arrange(p_use) |>
      slice_head(n = top_n_term)
    std <- choose_std(df_top)
    if (std == "padj") df_top <- df_top |> filter(!is.na(p.adjust), p.adjust < 0.05)
  }
  if (nrow(df_top) == 0) return(NULL)
  df_top <- p_display(df_top, std)

  df_top <- df_top |>
    mutate(Description_short = fct_reorder(Description_short, -log10(p_display)))

  p <- ggplot(df_top, aes(x = -log10(p_display), y = Description_short, fill = Direction)) +
    geom_col(width = 0.7) +
    scale_fill_manual(values = dir_colors, guide = "none") +
    labs(
      title = title_txt,
      x = if (std == "padj") "-log10(Padj)" else "-log10(P)",
      y = NULL
    ) +
    theme_go
  attr(p, "std") <- std
  attr(p, "n") <- nrow(df_top)
  p
}

for (ont in ontologies) {
  df_ont <- go_all |> filter(Ontology == ont)
  if (nrow(df_ont) == 0) next
  
  # 编号：8 个细胞类型 × up/down，占 Fig03–Fig18
  bar_celltypes <- c("Cholinergic", "GABAergic", "Glia", "Glutamatergic",
                     "Kenyon", "Monoaminergic", "Neuropeptidergic", "Poxn")
  bar_start <- setNames(seq(3, 17, by = 2), bar_celltypes)
  
  for (ct in unique(df_ont$CellType)) {
    df_ct <- df_ont |> filter(CellType == ct)
    if (nrow(df_ct) == 0) next
    # 按 Direction 分别画图（up / down 各一张）
    for (dir in unique(df_ct$Direction)) {
      df_sub <- df_ct |> filter(Direction == dir)
      if (nrow(df_sub) == 0) next
      fig_num <- bar_start[ct] + ifelse(dir == "down", 1, 0)
      p <- make_bar(
        df_sub,
        paste0(ont, " | ", ct, " | ", dir),
        force_std = "p"
      )
      if (is.null(p)) next
      fig_file <- sprintf("Figure3_Fig%02d_bp_%s_%s.pdf", fig_num, tolower(ct), dir)
      ggsave(
        file.path(plot_root, fig_file),
        p, width = 8, height = 6, device = cairo_pdf
      )
      fig_std_log[[length(fig_std_log) + 1]] <- data.frame(
        figure = fig_file, standard = attr(p, "std"),
        n_terms = attr(p, "n"), stringsAsFactors = FALSE
      )
    }
  }
}


####全局诊断：每个细胞类型富集 term 数（up/down 堆叠）----
diag_files <- file.path(
  enrich_root, ontologies,
  paste0("ALL_GO_", ontologies, "_diagnostics.csv")
)
diag_files <- diag_files[file.exists(diag_files)]

if (length(diag_files) > 0) {
  diag_all <- bind_rows(lapply(diag_files, read.csv, stringsAsFactors = FALSE))
  diag_all <- diag_all |>
    mutate(Direction = factor(Direction, levels = c("up", "down")))
  p_diag <- ggplot(
    diag_all,
    aes(x = CellType, y = EnrichedTerms, fill = Direction)
  ) +
    geom_col(position = position_dodge(width = 0.8), width = 0.7) +
    facet_wrap(~ Ontology, scales = "free_y", ncol = 1) +
    scale_fill_manual(values = dir_colors) +
    labs(
      title = "Enriched GO terms per cell type",
      x = NULL, y = "Enriched terms (p < 0.05)"
    ) +
    theme_go +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(
    file.path(plot_root, "Figure3_Fig02_diagnostics_enriched_terms.pdf"),
    p_diag, width = 6, height = 4.5, device = cairo_pdf
  )
  
}

#######显著性最强的 Top term 全局条形图----
go_top <- go_all |>
  filter(!grepl(pathway_exclude, Description, ignore.case = TRUE)) |>
  filter(!is.na(p_use), p_use < 0.05) |>
  group_by(Ontology, Direction) |>
  arrange(p_use, .by_group = TRUE) |>
  slice_head(n = 10) |>
  ungroup()

fig01_std <- choose_std(go_top)
if (fig01_std == "padj") go_top <- go_top |> filter(!is.na(p.adjust), p.adjust < 0.05)
go_top <- p_display(go_top, fig01_std) |>
  mutate(
    label = paste0(Description_short, " [", Ontology, "]"),
    label = fct_reorder(label, -log10(p_display))
  )

p_top <- ggplot(
  go_top,
  aes(x = -log10(p_display), y = label, fill = Direction)
) +
  geom_col(width = 0.7) +
  facet_grid(Ontology ~ Direction, scales = "free_y", space = "free_y") +
  scale_fill_manual(values = dir_colors, guide = "none") +
  labs(
    title = "Top enriched GO terms (BP / MF / CC)",
    x = if (fig01_std == "padj") "-log10(Padj)" else "-log10(P)", y = NULL
  ) +
  theme_go

ggsave(
  file.path(plot_root, "Figure3_Fig01_top_terms_overview.pdf"),
  p_top, width = 12, height = 12, device = cairo_pdf
)
fig_std_log[[length(fig_std_log) + 1]] <- data.frame(
  figure = "Figure3_Fig01_top_terms_overview.pdf", standard = fig01_std,
  n_terms = nrow(go_top), stringsAsFactors = FALSE
)


####################通路筛选气泡图-----
library(tidyverse)
library(ggplot2)

#####kenyon细胞
read_go_summary <- function(ont) {
  f <- file.path(enrich_root, ont, paste0("ALL_GO_", ont, "_summary.csv"))
  if (!file.exists(f)) return(NULL)
  df <- read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
  if (nrow(df) == 0) return(NULL)
  df$Ontology <- ont
  df
}

go_all <- bind_rows(lapply(ontologies, read_go_summary)) |>
  mutate(p_use = ifelse(!is.na(p.adjust) & p.adjust < 0.05, p.adjust, pvalue))
target_pathways <- c(
  ###最经典
  "associative learning",
  "olfactory learning",
  "memory",
  "short-term memory",
  "regulation of short-term neuronal synaptic plasticity",
  
  ###与其功能相关
  "learning or memory",
  "circadian rhythm",
  "circadian behavior",
  "regulation of circadian sleep/wake cycle",
  "sleep",
  "visual learning"
  
)

# 2. 筛选 go_all：细胞类型含 "Kenyon" + 目标通路
plot_df <- go_all %>%
  filter(str_detect(CellType, "Kenyon")) %>%          # 只保留 Kenyon 相关细胞
  filter(Description %in% target_pathways) %>%        # 只保留目标通路
  filter(!is.na(p_use), p_use < 0.05) %>%
  group_by(CellType, Description) %>%
  slice_min(p_use, n = 1) %>%                         # 同细胞类型同通路保留最显著一条
  ungroup()

bubble_std <- choose_std(plot_df)
if (bubble_std == "padj") plot_df <- plot_df %>% filter(!is.na(p.adjust), p.adjust < 0.05)
plot_df <- p_display(plot_df, bubble_std) %>%
  mutate(logP = -log10(p_display))



# 固定 y 轴顺序：只保留实际出现的通路，按 target_pathways 原顺序排列
present_pathways <- target_pathways[target_pathways %in% unique(plot_df$Description)]
plot_df$Description <- factor(plot_df$Description,
                              levels = rev(present_pathways))

# 固定 x 轴细胞类型顺序（按字母排序；如需自定义顺序可手动指定 levels）
plot_df$CellType <- factor(plot_df$CellType,
                           levels = sort(unique(plot_df$CellType)))


# 3. 气泡图
p <- ggplot(plot_df, aes(x = CellType, y = Description)) +
  geom_point(aes(size = Count, color = logP, shape = Direction)) +
  scale_color_gradient(low = "#2166AC", high = "#B2182B",
                       name = expression(-log[10]("P"))) +
  scale_size_continuous(name = "Gene count", range = c(1, 8)) +
  scale_shape_manual(name = "Regulation",
                     values = c("up" = 15, "down" = 16)) +
  labs(x = "Cell type", y = NULL,
       title = "kenyon cell functional pathway enrichment",
       subtitle = "GO Biological Process enrichment") +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(face = "bold", size = 13),
    panel.grid.major = element_line(color = "grey92")
  )

p
dev.new()
ggsave("/data/home/caojt/SIBE_2/final_verified/Figure3_repro/Figure3-GO/figure_numbered/Figure3_Fig19_go_kenyon_bubble.pdf", p,
       width  = max(5, 0.7 * length(unique(plot_df$CellType)) + 3),
       height = max(4, 0.45 * length(present_pathways) + 2))


#####胶质细胞
read_go_summary <- function(ont) {
  f <- file.path(enrich_root, ont, paste0("ALL_GO_", ont, "_summary.csv"))
  if (!file.exists(f)) return(NULL)
  df <- read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
  if (nrow(df) == 0) return(NULL)
  df$Ontology <- ont
  df
}
go_all <- bind_rows(lapply(ontologies, read_go_summary)) |>
  mutate(p_use = ifelse(!is.na(p.adjust) & p.adjust < 0.05, p.adjust, pvalue))
library(tidyverse)
library(ggplot2)

target_pathways <- c(
  
  "carbohydrate metabolic process",
  "amino acid transport",
  
  # 脂质动员与转运
  "lipid transport",
  "phospholipid catabolic process",
  "calcium-dependent phospholipid binding",
  
  
  "regulation of short-term neuronal synaptic plasticity"
  
)


# 2. 筛选 go_all：细胞类型含 "Glia" + 目标通路
plot_df <- go_all %>%
  filter(str_detect(CellType, "Glia")) %>%          # 只保留 Kenyon 相关细胞
  filter(Description %in% target_pathways) %>%        # 只保留目标通路
  filter(!is.na(p_use), p_use < 0.05) %>%
  group_by(CellType, Description) %>%
  slice_min(p_use, n = 1) %>%                         # 同细胞类型同通路保留最显著一条
  ungroup()

bubble_std <- choose_std(plot_df)
if (bubble_std == "padj") plot_df <- plot_df %>% filter(!is.na(p.adjust), p.adjust < 0.05)
plot_df <- p_display(plot_df, bubble_std) %>%
  mutate(logP = -log10(p_display))



# 固定 y 轴顺序：只保留实际出现的通路，按 target_pathways 原顺序排列
present_pathways <- target_pathways[target_pathways %in% unique(plot_df$Description)]
plot_df$Description <- factor(plot_df$Description,
                              levels = rev(present_pathways))

# 固定 x 轴细胞类型顺序（按字母排序；如需自定义顺序可手动指定 levels）
plot_df$CellType <- factor(plot_df$CellType,
                           levels = sort(unique(plot_df$CellType)))


# 3. 气泡图

p <- ggplot(plot_df, aes(x = CellType, y = Description)) +
  geom_point(aes(size = Count, color = logP, shape = Direction)) +
  scale_color_gradient(low = "#2166AC", high = "#B2182B",
                       name = expression(-log[10]("P"))) +
  scale_size_continuous(name = "Gene count", range = c(1, 8)) +
  scale_shape_manual(name = "Regulation",
                     values = c("up" = 15, "down" = 16)) +
  labs(x = "Cell type", y = NULL,
       title = "Glia cell functional pathway enrichment",
       subtitle = "GO Biological Process enrichment") +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(face = "bold", size = 13),
    panel.grid.major = element_line(color = "grey92")
  )


p

ggsave("/data/home/caojt/SIBE_2/final_verified/Figure3_repro/Figure3-GO/figure_numbered/Figure3_Fig20_go_glia_bubble.pdf", p,
       width  = max(5, 0.7 * length(unique(plot_df$CellType)) + 3),
       height = max(8, 0.45 * length(present_pathways) + 2))

#####神经元细胞
library(tidyverse)
library(ggplot2)
read_go_summary <- function(ont) {
  f <- file.path(enrich_root, ont, paste0("ALL_GO_", ont, "_summary.csv"))
  if (!file.exists(f)) return(NULL)
  df <- read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
  if (nrow(df) == 0) return(NULL)
  df$Ontology <- ont
  df
}
go_all <- bind_rows(lapply(ontologies, read_go_summary)) |>
  mutate(p_use = ifelse(!is.na(p.adjust) & p.adjust < 0.05, p.adjust, pvalue))
target_pathways <- c(
  
  "asymmetric neuroblast division resulting in ganglion mother cell formation",
  "neuron development",
  "axonogenesis",
  "neuron projection development",
  "regulation of asymmetric cell division"
  
)


# 2. 筛选 go_all：细胞类型含 "Glia" + 目标通路
plot_df <- go_all %>%
  filter(CellType %in% c("Cholinergic", "Glutamatergic", "Monoaminergic","Neuropeptidergic",
                         "GABAergic","Poxn")) %>%   # 列出你要的细胞类型
  filter(Description %in% target_pathways) %>%
  filter(!is.na(p_use), p_use < 0.05) %>%
  group_by(CellType, Description) %>%
  slice_min(p_use, n = 1) %>%
  ungroup()

bubble_std <- choose_std(plot_df)
if (bubble_std == "padj") plot_df <- plot_df %>% filter(!is.na(p.adjust), p.adjust < 0.05)
plot_df <- p_display(plot_df, bubble_std) %>%
  mutate(logP = -log10(p_display))


# 固定 y 轴顺序：只保留实际出现的通路，按 target_pathways 原顺序排列
present_pathways <- target_pathways[target_pathways %in% unique(plot_df$Description)]
plot_df$Description <- factor(plot_df$Description,
                              levels = rev(present_pathways))

# 固定 x 轴细胞类型顺序（按字母排序；如需自定义顺序可手动指定 levels）
plot_df$CellType <- factor(plot_df$CellType,
                           levels = sort(unique(plot_df$CellType)))


# 3. 气泡图

p <- ggplot(plot_df, aes(x = CellType, y = Description)) +
  geom_point(aes(size = Count, color = logP, shape = Direction)) +
  scale_color_gradient(low = "#2166AC", high = "#B2182B",
                       name = expression(-log[10]("P"))) +
  scale_size_continuous(name = "Gene count", range = c(1, 8)) +
  scale_shape_manual(name = "Regulation",
                     values = c("up" = 15, "down" = 16)) +
  labs(x = "Cell type", y = NULL,
       title = "细胞功能通路富集",
       subtitle = "GO Biological Process enrichment") +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(face = "bold", size = 13),
    panel.grid.major = element_line(color = "grey92")
  )



p

ggsave("/data/home/caojt/SIBE_2/final_verified/Figure3_repro/Figure3-GO/figure_numbered/Figure3_Fig21_go_neuro_bubble.pdf", p,
       width  = max(12, 0.7 * length(unique(plot_df$CellType)) + 3),
       height = max(4, 0.45 * length(present_pathways) + 2))


#####化学感觉与神经信号传递
library(tidyverse)
library(ggplot2)
read_go_summary <- function(ont) {
  f <- file.path(enrich_root, ont, paste0("ALL_GO_", ont, "_summary.csv"))
  if (!file.exists(f)) return(NULL)
  df <- read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
  if (nrow(df) == 0) return(NULL)
  df$Ontology <- ont
  df
}
go_all <- bind_rows(lapply(ontologies, read_go_summary)) |>
  mutate(p_use = ifelse(!is.na(p.adjust) & p.adjust < 0.05, p.adjust, pvalue))
target_pathways <- c(
  
  "sensory perception of smell",              # 化学感觉的核心
  "sensory perception of chemical stimulus",  # 化学感觉的父级，覆盖嗅觉+味觉
  "chemical synaptic transmission",           # 神经信号传递的最具体条目
  "synaptic signaling",                       # 突触信号传递的父级
  "trans-synaptic signaling",                 # 跨突触信号，涵盖顺行/逆行
  "regulation of membrane potential" 
  
)


# 2. 筛选 go_all：细胞类型含 "Glia" + 目标通路
plot_df <- go_all %>%
  filter(CellType %in% c("Cholinergic", "Glutamatergic", "Monoaminergic","Neuropeptidergic",
                         "GABAergic","Poxn")) %>%   # 列出你要的细胞类型
  filter(Description %in% target_pathways) %>%
  filter(!is.na(p_use), p_use < 0.05) %>%
  group_by(CellType, Description) %>%
  slice_min(p_use, n = 1) %>%
  ungroup()

bubble_std <- choose_std(plot_df)
if (bubble_std == "padj") plot_df <- plot_df %>% filter(!is.na(p.adjust), p.adjust < 0.05)
plot_df <- p_display(plot_df, bubble_std) %>%
  mutate(logP = -log10(p_display))


# 固定 y 轴顺序：只保留实际出现的通路，按 target_pathways 原顺序排列
present_pathways <- target_pathways[target_pathways %in% unique(plot_df$Description)]
plot_df$Description <- factor(plot_df$Description,
                              levels = rev(present_pathways))

# 固定 x 轴细胞类型顺序（按字母排序；如需自定义顺序可手动指定 levels）
plot_df$CellType <- factor(plot_df$CellType,
                           levels = sort(unique(plot_df$CellType)))


# 3. 气泡图

p <- ggplot(plot_df, aes(x = CellType, y = Description)) +
  geom_point(aes(size = Count, color = logP, shape = Direction)) +
  scale_color_gradient(low = "#2166AC", high = "#B2182B",
                       name = expression(-log[10]("P"))) +
  scale_size_continuous(name = "Gene count", range = c(1, 8)) +
  scale_shape_manual(name = "Regulation",
                     values = c("up" = 15, "down" = 16)) +
  labs(x = "Cell type", y = NULL,
       title = "细胞功能通路富集",
       subtitle = "GO Biological Process enrichment") +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(face = "bold", size = 13),
    panel.grid.major = element_line(color = "grey92")
  )

p


ggsave("/data/home/caojt/SIBE_2/final_verified/Figure3_repro/Figure3-GO/figure_numbered/Figure3_Fig22_go_neuro_bubble2.pdf", p,
       width  = max(7, 0.7 * length(unique(plot_df$CellType)) + 4),
       height = max(1.5, 0.45 * length(present_pathways) + 1))

##########富集网络图-----
library(AnnotationDbi)
library(org.Dm.eg.db)
library(AnnotationDbi)
library(ggplot2)
library(dplyr)
library(tidyr)
library(Seurat)
library(SeuratData)
library(clusterProfiler)
library(enrichplot)

####UP / DOWN compareCluster + emapplot
deg_all <- data.table::fread(
  "/data/home/caojt/SIBE_2/final_verified/Figure3_repro/Figure3-GO/data/Figure3_data02_All_celltypes_DESeq2_pseudobulk.txt",
  sep = "\t", header = TRUE, data.table = FALSE, check.names = FALSE
)
cell_types <- c("Cholinergic", "GABAergic", "Glia", "Glutamatergic",
                "Kenyon", "Monoaminergic", "Neuropeptidergic", "Poxn")

symbol_map <- AnnotationDbi::select(
  org.Dm.eg.db,
  keys = AnnotationDbi::keys(org.Dm.eg.db, keytype = "SYMBOL"),
  columns = "ENTREZID", keytype = "SYMBOL"
)
alias_map <- AnnotationDbi::select(
  org.Dm.eg.db,
  keys = AnnotationDbi::keys(org.Dm.eg.db, keytype = "ALIAS"),
  columns = "ENTREZID", keytype = "ALIAS"
)
entrez_map <- rbind(
  data.frame(gene = symbol_map$SYMBOL, ENTREZID = symbol_map$ENTREZID,
             stringsAsFactors = FALSE),
  data.frame(gene = alias_map$ALIAS,  ENTREZID = alias_map$ENTREZID,
             stringsAsFactors = FALSE)
)
entrez_map <- entrez_map[!is.na(entrez_map$ENTREZID), , drop = FALSE]
entrez_map$gene_lower <- tolower(entrez_map$gene)
entrez_map <- entrez_map[!duplicated(entrez_map$gene_lower), , drop = FALSE]

enlarge_emapplot_nodes <- function(plot, scale_factor = 3) {
  # 1) 放大实际节点：主饼图层使用 pathway_size
  for (i in seq_along(plot$layers)) {
    d <- plot$layers[[i]]$data
    if (is.null(d)) next
    if ("pathway_size" %in% names(d)) {
      d$pathway_size <- d$pathway_size * scale_factor
      plot$layers[[i]]$data <- d
    }
  }

  # 2) 同步放大 scatterpie 自带的圆圈大小图例
  #    geom_scatterpie_legend 的图层使用 r / maxr；标签 label 保持真实计数
  for (i in seq_along(plot$layers)) {
    d <- plot$layers[[i]]$data
    if (is.null(d) || !"r" %in% names(d)) next
    if (!"pathway_size" %in% names(d)) {
      d$r <- d$r * scale_factor
      if ("maxr" %in% names(d)) d$maxr <- d$maxr * scale_factor
      # 同步拉开大小图例的纵向间距，避免放大后圆圈/标签重叠
      if ("y" %in% names(d)) {
        y0 <- min(d$y, na.rm = TRUE)
        d$y <- y0 + (d$y - y0) * scale_factor
      }
      plot$layers[[i]]$data <- d
    }
  }
  plot
}

cell_pal <- c("Cholinergic"        = "#B5DEB5",
              "Kenyon"             = "#9BC4E2",
              "Glutamatergic"      = "#A895CF",
              "Monoaminergic"      = "#E8A09A",
              "Neuropeptidergic"   = "#4DBBD5FF",
              "GABAergic"          = "#F4C95D",
              "Glia"               = "#8FBF8F",
              "Poxn"               = "#F1E6A8")

# ---------------------------- UP -----------------------------------------
deg_up <- deg_all[deg_all$Label == "Up" & deg_all$Cell_type %in% cell_types, , drop = FALSE]
deg_up$gene_lower <- tolower(deg_up$Gene)
deg_up <- merge(deg_up, entrez_map[, c("gene_lower", "ENTREZID")],
                by = "gene_lower", all.x = TRUE)

gene_clusters_up <- split(deg_up$ENTREZID, deg_up$Cell_type)
gene_clusters_up <- lapply(gene_clusters_up, function(x) unique(x[!is.na(x)]))
gene_clusters_up <- gene_clusters_up[lengths(gene_clusters_up) > 0L]

if (length(gene_clusters_up) > 0L) {
  set.seed(666)
  go_up <- clusterProfiler::compareCluster(
    geneClusters  = gene_clusters_up,
    fun           = "enrichGO",
    pAdjustMethod = "BH",
    ont           = "BP",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.05,
    OrgDb         = "org.Dm.eg.db"
  )
  go_up_table <- as.data.frame(go_up)
  go_up_table <- go_up_table[
    !grepl(network_exclude, go_up_table$Description, ignore.case = TRUE), ,
    drop = FALSE
  ]
  write.csv(
    go_up_table,
    "/data/home/caojt/SIBE_2/final_verified/Figure3_repro/Figure3-GO/data/Figure3_result01_dm_up_comparecluster.csv",
    row.names = FALSE
  )
  if (nrow(go_up_table) > 0L) {
    go_up@compareClusterResult <- go_up_table
    go_up_sim <- enrichplot::pairwise_termsim(go_up)

    fig23_std <- choose_std(go_up_table)
    p_emap_up <- enrichplot::emapplot(
      go_up_sim,
      showCategory  = 10,
      pie           = "Count",
      layout        = "nicely",
      label_format  = 30
    ) +
      scale_fill_manual(values = cell_pal)

    p_emap_up <- enlarge_emapplot_nodes(p_emap_up, scale_factor = 3)

    ggsave(
      "/data/home/caojt/SIBE_2/final_verified/Figure3_repro/Figure3-GO/figure_numbered/Figure3_Fig23_dm_up_comparecluster.pdf",
      plot = p_emap_up, width = 10, height = 8
    )
    fig_std_log[[length(fig_std_log) + 1]] <- data.frame(
      figure = "Figure3_Fig23_dm_up_comparecluster.pdf",
      standard = fig23_std, n_terms = nrow(go_up_table),
      stringsAsFactors = FALSE
    )
  }
}

# ---------------------------- DOWN ----------------------------------------
deg_down <- deg_all[deg_all$Label == "Down" & deg_all$Cell_type %in% cell_types, , drop = FALSE]
deg_down$gene_lower <- tolower(deg_down$Gene)
deg_down <- merge(deg_down, entrez_map[, c("gene_lower", "ENTREZID")],
                  by = "gene_lower", all.x = TRUE)

gene_clusters_down <- split(deg_down$ENTREZID, deg_down$Cell_type)
gene_clusters_down <- lapply(gene_clusters_down, function(x) unique(x[!is.na(x)]))
gene_clusters_down <- gene_clusters_down[lengths(gene_clusters_down) > 0L]

if (length(gene_clusters_down) > 0L) {
  set.seed(666)
  go_down <- clusterProfiler::compareCluster(
    geneClusters  = gene_clusters_down,
    fun           = "enrichGO",
    pAdjustMethod = "BH",
    ont           = "BP",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.05,
    OrgDb         = "org.Dm.eg.db"
  )
  go_down_table <- as.data.frame(go_down)
  go_down_table <- go_down_table[
    !grepl(network_exclude, go_down_table$Description, ignore.case = TRUE), ,
    drop = FALSE
  ]
  write.csv(
    go_down_table,
    "/data/home/caojt/SIBE_2/final_verified/Figure3_repro/Figure3-GO/data/Figure3_result02_dm_down_comparecluster.csv",
    row.names = FALSE
  )
  if (nrow(go_down_table) > 0L) {
    go_down@compareClusterResult <- go_down_table
    go_down_sim <- enrichplot::pairwise_termsim(go_down)

    fig24_std <- choose_std(go_down_table)
    p_emap_down <- enrichplot::emapplot(
      go_down_sim,
      showCategory  = 10,
      pie           = "Count",
      layout        = "nicely",
      label_format  = 30
    ) +
      scale_fill_manual(values = cell_pal)

    p_emap_down <- enlarge_emapplot_nodes(p_emap_down, scale_factor = 3)

    ggsave(
      "/data/home/caojt/SIBE_2/final_verified/Figure3_repro/Figure3-GO/figure_numbered/Figure3_Fig24_dm_down_comparecluster.pdf",
      plot = p_emap_down, width = 10, height = 8
    )
    fig_std_log[[length(fig_std_log) + 1]] <- data.frame(
      figure = "Figure3_Fig24_dm_down_comparecluster.pdf",
      standard = fig24_std, n_terms = nrow(go_down_table),
      stringsAsFactors = FALSE
    )
  }
}

####25、8 个细胞类型 GO BP term 的 Venn/UpSet 与 common pathway----
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})

venn_celltypes <- c("Cholinergic", "GABAergic", "Glia", "Glutamatergic",
                    "Kenyon", "Monoaminergic", "Neuropeptidergic", "Poxn")

venn_sig <- go_all |>
  filter(Ontology == "BP", !is.na(p_use), p_use < 0.05) |>
  filter(!grepl(pathway_exclude, Description, ignore.case = TRUE))

fig25_std <- "padj"
venn_sig <- venn_sig |> filter(!is.na(p.adjust), p.adjust < 0.05)
venn_sig$p_display <- venn_sig$p.adjust

venn_presence <- data.frame(
  term = sort(unique(venn_sig$Description)),
  stringsAsFactors = FALSE
)
for (ct in venn_celltypes) {
  venn_presence[[ct]] <- venn_presence$term %in% venn_sig$Description[venn_sig$CellType == ct]
}

write.csv(
  venn_presence,
  file.path(enrich_root, "..", "Figure3_result03_go_venn_presence.csv"),
  row.names = FALSE
)

# 每个 term 出现在多少个细胞类型中
venn_presence$n_celltypes <- rowSums(venn_presence[, venn_celltypes])

core_terms <- venn_presence |>
  filter(n_celltypes >= 7) |>
  arrange(desc(n_celltypes), term)

core_terms$missing <- apply(
  core_terms[, venn_celltypes], 1,
  function(x) paste(venn_celltypes[!as.logical(x)], collapse = "; ")
)

write.csv(
  core_terms[, c("term", "n_celltypes", "missing")],
  file.path(enrich_root, "..", "Figure3_result04_go_common_terms.csv"),
  row.names = FALSE
)

# UpSet：只展示至少 2 个细胞类型共享的 intersection；单细胞类型特有 term 由左侧 set size 展示
venn_combo <- apply(
  venn_presence[, venn_celltypes], 1,
  function(x) paste(venn_celltypes[as.logical(x)], collapse = "&")
)
combo_df <- as.data.frame(table(venn_combo), stringsAsFactors = FALSE)
names(combo_df) <- c("combo", "n")
combo_df <- combo_df[lengths(strsplit(combo_df$combo, "&")) >= 2, ]
combo_df <- combo_df[order(-combo_df$n), ]
combo_df <- head(combo_df, 20)
combo_df$id <- seq_len(nrow(combo_df))

combo_mat <- combo_df |>
  dplyr::select(combo, n, id) |>   # 加上 dplyr::
  expand_grid(CellType = venn_celltypes)
combo_mat$in_set <- mapply(
  function(z, ct) ct %in% strsplit(z, "&")[[1]],
  as.character(combo_mat$combo),
  as.character(combo_mat$CellType)
)
combo_mat$CellType <- factor(combo_mat$CellType, levels = rev(venn_celltypes))
combo_mat$combo <- factor(combo_mat$combo, levels = combo_df$combo)

p_upset_top <- ggplot(combo_df, aes(x = id, y = n)) +
  geom_col(fill = "#3B6EA5", width = 0.72) +
  geom_text(aes(label = n), vjust = -0.25, size = 2.8) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(y = "Shared terms", x = NULL, title = "Intersection size") +
  theme_classic(base_size = 9) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    plot.title = element_text(size = 9, face = "bold")
  )

set_counts <- colSums(venn_presence[, venn_celltypes])
p_upset_labels <- ggplot(
  data.frame(
    CellType = factor(venn_celltypes, levels = rev(venn_celltypes)),
    x = 0,
    label = paste0(venn_celltypes, " (", set_counts[venn_celltypes], ")")
  ),
  aes(x, CellType, label = label)
) +
  geom_text(hjust = 1, size = 2.9) +
  theme_void() +
  coord_cartesian(clip = "off")

p_upset_mat <- ggplot(combo_mat, aes(x = id, y = CellType)) +
  geom_point(aes(fill = in_set), shape = 21, size = 2.8,
             colour = "grey35", stroke = 0.4) +
  geom_line(
    data = filter(combo_mat, in_set),
    aes(group = combo), colour = "grey35", linewidth = 0.35
  ) +
  scale_fill_manual(values = c(`TRUE` = "black", `FALSE` = "white"), guide = "none") +
  scale_y_discrete(limits = rev(venn_celltypes)) +
  labs(x = NULL, y = NULL) +
  theme_classic(base_size = 9) +
  theme(
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text = element_blank()
  )

set_df <- data.frame(
  CellType = factor(venn_celltypes, levels = rev(venn_celltypes)),
  n = colSums(venn_presence[, venn_celltypes])
)
p_upset_set <- ggplot(set_df, aes(x = n, y = CellType)) +
  geom_col(fill = "grey55", width = 0.7) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(x = "Terms", y = NULL, title = "Set size") +
  theme_classic(base_size = 9) +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.line.y = element_blank(),
    plot.title = element_text(size = 9, face = "bold")
  )

upset_top_row <- (plot_spacer() | plot_spacer() | p_upset_top) +
  plot_layout(widths = c(1, 1.8, 4))
upset_bottom_row <- (p_upset_set | p_upset_labels | p_upset_mat) +
  plot_layout(widths = c(1, 1.8, 4))
p_upset <- upset_top_row / upset_bottom_row +
  plot_layout(heights = c(1.2, 2))

# common pathways：9 条在 ≥7 个细胞类型中显著的 term
core_long <- venn_sig |>
  filter(Description %in% core_terms$term) |>
  dplyr::select(Description, CellType, Direction, p_display) |>   # 这里加 dplyr::
  mutate(
    Description = factor(Description, levels = rev(core_terms$term)),
    CellType = factor(CellType, levels = venn_celltypes),
    logP = -log10(pmax(p_display, 1e-10))
  )
p_core <- ggplot(core_long, aes(x = CellType, y = Description)) +
  geom_point(aes(size = logP, colour = Direction)) +
  scale_colour_manual(
    values = c(down = "#3B6EA5", up = "#D95F4C"),
    name = "Direction", drop = FALSE
  ) +
  scale_size_continuous(range = c(1.5, 6), name = expression(-log[10]("P"))) +
  labs(
    x = NULL, y = NULL,
    title = "Common GO BP pathways",
    subtitle = sprintf(
      "%d terms shared by at least 7/8 cell types; no term shared by all 8",
      nrow(core_terms)
    )
  ) +
  theme_bw(base_size = 9) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1, colour = "black", size = 8),
    axis.text.y = element_text(colour = "black", size = 8),
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(size = 8, colour = "grey30")
  )

p_venn <- patchwork::wrap_elements(full = p_upset) / p_core +
  plot_layout(heights = c(1.4, 1))

ggsave(
  file.path(plot_root, "Figure3_Fig25_venn_go_terms.pdf"),
  p_venn, width = 8, height = 10, device = cairo_pdf
)
fig_std_log[[length(fig_std_log) + 1]] <- data.frame(
  figure = "Figure3_Fig25_venn_go_terms.pdf", standard = fig25_std,
  n_terms = nrow(venn_sig), stringsAsFactors = FALSE
)
# Bubble figures all use the same per-figure rule; these are p-standard figures.
for (bubble_fig in c("Figure3_Fig19_go_kenyon_bubble.pdf",
                     "Figure3_Fig20_go_glia_bubble.pdf",
                     "Figure3_Fig21_go_neuro_bubble.pdf",
                     "Figure3_Fig22_go_neuro_bubble2.pdf")) {
  fig_std_log[[length(fig_std_log) + 1]] <- data.frame(
    figure = bubble_fig, standard = "p", n_terms = NA_integer_,
    stringsAsFactors = FALSE
  )
}


# 每张图使用的显著性标准
if (length(fig_std_log) > 0) {
  std_df <- dplyr::bind_rows(fig_std_log)
  write.csv(std_df, file.path(enrich_root, "..", "..", "Figure3_figure_significance_standards.csv"), row.names = FALSE)
}
