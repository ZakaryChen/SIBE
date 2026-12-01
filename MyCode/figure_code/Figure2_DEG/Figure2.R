library(ggplot2)
library(ggrepel)
library(ggrastr)
library(dplyr)
library(Seurat)
# 设置路径
base_path <- "/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/figure_numbered/"
outdir <- "/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/figure_numbered/"
###########################DEG数量统计图-------
#####1、统计条形图----
library(data.table)
options(device = function(...) grDevices::pdf(file.path(tempdir(), "fig2_implicit_device.pdf")))
all_deg <- fread(
  "/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/data/Figure2_data01_All_celltypes_DESeq2_pseudobulk.txt",
  sep         = "\t",
  header      = TRUE,
  data.table  = FALSE,
  check.names = FALSE
)
padj_cutoff <- 0.05
lfc_cutoff  <- 0.25

deg_summary <- all_deg %>%
  dplyr::group_by(Cell_type) %>%
  dplyr::summarise(
    Up   = sum(Label == "Up",   na.rm = TRUE),
    Down = sum(Label == "Down", na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    Total = Up + Down,
    # 依据 Total 或 Up 排序，让图形更好看
    Cell_type = factor(Cell_type, levels = Cell_type[order(Total)])
  )

deg_long <- deg_summary %>%
  dplyr::select(Cell_type, Up, Down) %>%
  tidyr::pivot_longer(cols = c("Up", "Down"),
                      names_to = "Direction",
                      values_to = "N") %>%
  dplyr::mutate(
    Direction = factor(Direction, levels = c("Up", "Down")),
    N_signed  = ifelse(Direction == "Up", N, -N)
  )

p_bar <- ggplot(deg_long, aes(x = Cell_type, y = N_signed, fill = Direction)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 0, color = "grey20", linewidth = 0.3) +
  coord_flip() +
  scale_fill_manual(
    values = c("Up" = "#E8B28E", "Down" = "#A0BCB1"),
    labels = c("Up" = "Up (Mosquito)", "Down" = "Down (Drosophila)"),
    name = NULL
  ) +
  scale_y_continuous(
    labels = function(x) abs(x),
    breaks = scales::pretty_breaks()
  ) +
  labs(
    x = NULL,
    y = "Number of DEGs",
    title = "DEG counts per cell type (pseudobulk DESeq2)",
    subtitle = paste0("padj < ", padj_cutoff, " & |log2FC| > ", lfc_cutoff)
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "top",
    plot.title = element_text(face = "bold")
  )
p_bar
ggsave(file.path(outdir, "Figure2_Fig01_deg_counts.pdf"),
       p_bar, width = 7.5, height = 6, device = "pdf")


# 额外保存数值表
write.csv(deg_summary,
          file.path("/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/data/Figure2_result01_deg_counts.csv"),
          row.names = FALSE)

####2、曼哈顿图-----
man_df <- all_deg %>%
  dplyr::filter(!is.na(padj)) %>%
  dplyr::mutate(
    neg_log10_padj = -log10(padj),
    neg_log10_padj = ifelse(is.infinite(neg_log10_padj),
                            max(neg_log10_padj[is.finite(neg_log10_padj)]) + 5,
                            neg_log10_padj),
    Label = factor(Label, levels = c("Up", "Down", "Not"))
  )

# 给每个细胞类型一个 x 位置
ct_levels <- unique(man_df$Cell_type)
ct_levels <- ct_levels[order(
  sapply(ct_levels, function(x)
    sum(man_df$Label[man_df$Cell_type == x] %in% c("Up", "Down")))
)]
man_df$Cell_type <- factor(man_df$Cell_type, levels = ct_levels)

# 每个点加一点水平抖动，避免完全重叠
set.seed(1)
man_df$x_jitter <- as.numeric(man_df$Cell_type) +
  runif(nrow(man_df), -0.35, 0.35)

library(dplyr)
library(ggplot2)
library(scales)
library(grid)   
# 细胞类型顺序
ct_levels <- all_deg %>%
  dplyr::filter(Label %in% c("Up", "Down")) %>%
  dplyr::count(Cell_type, sort = TRUE) %>%
  dplyr::pull(Cell_type)

# 每个细胞类型一个颜色
type_colors <- c(
  "Cholinergic"        = "#B5DEB5",  # 浅绿
  "Kenyon"             = "#9BC4E2",  # 天蓝
  "Glutamatergic"      = "#A895CF",  # 浅桃
  "Monoaminergic"      = "#E8A09A",  # 珊瑚粉
  "Neuropeptidergic"   = "#4DBBD5FF",# 中绿
  "GABAergic"          = "#F4C95D",  # 芥末黄
  "Glia"               = "#8FBF8F",  # 苔绿
  "Poxn"               = "#F1E6A8"   # 浅黄
)

# 只保留显著 DEG（Up / Down），用于画点
sig_deg <- all_deg %>%
  dplyr::filter(Label %in% c("Up", "Down")) %>%
  dplyr::mutate(
    Cell_type = factor(Cell_type, levels = ct_levels),
    Label     = factor(Label, levels = c("Up", "Down"))
  )

# 每个 cell type × Label 的数目统计（用于 tile 上的文字）
count_df <- sig_deg %>%
  dplyr::group_by(Cell_type, Label) %>%
  dplyr::summarise(N = dplyr::n(), .groups = "drop")

print(count_df)
p_main <- ggplot(sig_deg,
                 aes(x = Cell_type,
                     y = log2FoldChange,
                     colour = Cell_type)) +
  # jitter 点，避免所有点重叠成一条线
  geom_jitter(size = 0.4, width = 0.25, alpha = 0.7) +
  scale_colour_manual(values = type_colors) +
  # 水平参考线
  geom_hline(yintercept = 0,          linetype = "dashed", color = "gray50") +
  geom_hline(yintercept =  0.25,      linetype = "dotted", color = "gray70") +
  geom_hline(yintercept = -0.25,      linetype = "dotted", color = "gray70") +
  # 上下调分开：用分面
  facet_grid(Label ~ .,
             scales = "free_y",
             space  = "free_y",
             labeller = labeller(Label = c(Up = "Up (Mosquito)",
                                           Down = "Down (Drosophila)"))) +
  labs(title = "Mosquito vs Drosophila - Differential Expression Summary",
       y     = expression(log[2]~"Fold Change"),
       x     = NULL) +
  theme_classic(base_size = 11) +
  theme(
    legend.position   = "none",
    axis.text.x       = element_text(angle = 45, hjust = 1),
    strip.background  = element_rect(fill = "grey92", color = NA),
    strip.text        = element_text(face = "bold"),
    panel.grid.major.y = element_line(color = "grey90", linewidth = 0.2)
  )

print(p_main)

ggsave("/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/figure_numbered/Figure2_Fig02_deg_upset_plot.pdf",
       plot = p_main, width = 10, height = 6)


###3、common统计图----
library(data.table)
library(dplyr)
markers <- fread(
  "/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/data/Figure2_data01_All_celltypes_DESeq2_pseudobulk.txt",
  sep         = "\t",
  header      = TRUE,
  data.table  = FALSE,
  check.names = FALSE
)

# 先确认列名，改成你数据里实际的名称
colnames(markers)
head(markers)
padj_cutoff <- 0.05
lfc_cutoff  <- 1

# 3. 按细胞类型构建差异基因 list
deg_list <- markers %>%
  filter(!is.na(padj), padj < padj_cutoff, abs(log2FoldChange) > lfc_cutoff) %>%
  group_by(Cell_type) %>%
  summarise(genes = list(unique(Gene))) %>%
  tibble::deframe()

# 各细胞类型 DEG 数目
sapply(deg_list, length)
# 4. 统计所有细胞类型中都存在的差异基因
common_genes <- Reduce(intersect, deg_list)
cat("所有细胞类型共有的差异基因数目：", length(common_genes), "\n")
print(common_genes)
# 5. 保存结果 
write.table(data.frame(gene = common_genes),
            file = "/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/data/Figure2_result02_common_genes.txt",
            sep = "\t", quote = FALSE, row.names = FALSE)

# 统计每个基因出现在多少种细胞类型中，方便查看"接近共有"的基因
gene_freq <- sort(table(unlist(deg_list)), decreasing = TRUE)
gene_freq_df <- data.frame(
  gene      = names(gene_freq),
  n_celltype = as.integer(gene_freq)
)

# 按出现次数排序保存
write.table(gene_freq_df,
            file = "/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/data/Figure2_result03_gene_celltype_freq.txt",
            sep = "\t", quote = FALSE, row.names = FALSE)

# 查看出现在 >= (n-1) 个细胞类型中的基因
n_celltype <- length(deg_list)
head(gene_freq_df[gene_freq_df$n_celltype >= n_celltype - 1, ], 20)

#####绘制条形统计图
library(ggplot2)
library(dplyr)
#统计出现在 1~8 个细胞类型中的基因数目
freq_summary <- gene_freq_df %>%
  count(n_celltype, name = "n_gene") %>%
  arrange(n_celltype)

print(freq_summary)
n_celltype_total <- length(deg_list)
cat("细胞类型总数：", n_celltype_total, "\n")

# 只保留 1~8（若总数 < 8 就取到总数）
max_n <- min(8, n_celltype_total)
freq_summary <- gene_freq_df %>%
  filter(n_celltype <= max_n) %>%
  count(n_celltype, name = "n_gene") %>%
  arrange(n_celltype)

# 补全缺失的类别（比如没有基因出现在 5 个细胞类型中，也要显示为 0）
freq_summary <- freq_summary %>%
  tidyr::complete(n_celltype = 1:max_n, fill = list(n_gene = 0))

print(freq_summary)

#保存统计结果
write.table(freq_summary,
            file = "/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/data/Figure2_result04_gene_freq_1to8.txt",
            sep = "\t", quote = FALSE, row.names = FALSE)

number_colors <- c(
  "1" = "#AA2F46",
  "2" = "#E8A09A",
  "3" = "#E78663",  
  "4" = "#F7B77D",  
  "5" = "#F4DDA4",
  "6" = "#A3D2E4",
  "7" = "#3789C3",
  "8" = "#3A5DA3")
#绘制条形图
p_freq <- ggplot(freq_summary, aes(x = factor(n_celltype), y = n_gene)) +
  geom_col(fill =number_colors, width = 0.7) +
  geom_text(aes(label = n_gene), vjust = -0.3, size = 4) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  labs(
    x = "Number of cell types",
    y = "Number of genes",
    title = "Distribution of DEGs across cell types",
    subtitle = paste0("Genes shared by 1 to ", max_n, " cell types")
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title    = element_text(face = "bold"),
    axis.text     = element_text(color = "black")
  )
print(p_freq)
ggsave("/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/figure_numbered/Figure2_Fig03_deg_gene_freq.pdf",
       p_freq, width = 7, height = 5)


###4、upset图和花----
library(UpSetR)
# 构建 0/1 矩阵
all_genes <- unique(unlist(deg_list))
mat <- sapply(deg_list, function(g) as.integer(all_genes %in% g))
rownames(mat) <- all_genes
mat_df <- as.data.frame(mat)

# 指定细胞类型对应的颜色
set_colors <- c(
  "Cholinergic"      = "#AA2F46",  # 柔和薄荷绿
  "Kenyon"           = "#E8A09A",  # 灰蓝
  "Glutamatergic"    = "#E78663",  # 浅杏色
  "Monoaminergic"    = "#F7B77D",  # 灰粉
  "GABAergic"        = "#F4DDA4",  # 柔黄
  "Glia"             = "#A3D2E4",  # 灰绿
  "Poxn"             = "#3789C3",  # 浅黄
  "Neuropeptidergic" = "#3A5DA3"  # 灰紫
)
set_colors_use <- set_colors[colnames(mat_df)]

###绘制 UpSet 图
pdf("/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/figure_numbered/Figure2_Fig04_deg_upset.pdf",
    height = 4.5, width = 6, onefile = FALSE)

p <- upset(
  mat_df,
  nsets           = ncol(mat_df),
  nintersects     = 50,
  matrix.color    = "#FDC086",
  main.bar.color  = "#73BAD6",
  sets.bar.color  = set_colors_use,   # 按细胞类型指定颜色
  shade.color     = "#F7A685",
  mb.ratio        = c(0.6, 0.4),
  order.by        = c("freq", "freq"),
  decreasing      = c(TRUE, TRUE),
  show.numbers    = "no",
  point.size      = 1,
  line.size       = 0.5
)

print(p)
dev.off()

###花
library(plotrix)
# flower_plot:#函数
flower_plot <- function(sample, otu_num, core_otu, start, a, b, r, ellipse_col, circle_col) {
  par( bty = 'n', ann = F, xaxt = 'n', yaxt = 'n', mar = c(1,1,1,1))
  plot(c(0,10),c(0,10),type='n')
  n   <- length(sample)
  deg <- 360 / n
  res <- lapply(1:n, function(t){
    draw.ellipse(x = 5 + cos((start + deg * (t - 1)) * pi / 180), 
                 y = 5 + sin((start + deg * (t - 1)) * pi / 180), 
                 col = ellipse_col[t],
                 border = ellipse_col[t],
                 a = a, b = b, angle = deg * (t - 1))
    text(x = 5 + 2.5 * cos((start + deg * (t - 1)) * pi / 180),
         y = 5 + 2.5 * sin((start + deg * (t - 1)) * pi / 180),
         otu_num[t])
    if (deg * (t - 1) < 180 && deg * (t - 1) > 0 ) {
      text(x = 5 + 3.3 * cos((start + deg * (t - 1)) * pi / 180),
           y = 5 + 3.3 * sin((start + deg * (t - 1)) * pi / 180),
           sample[t],
           srt = deg * (t - 1) - start,
           adj = 1,
           cex = 1
      )
    } else {
      text(x = 5 + 3.3 * cos((start + deg * (t - 1)) * pi / 180),
           y = 5 + 3.3 * sin((start + deg * (t - 1)) * pi / 180),
           sample[t],
           srt = deg * (t - 1) + start,
           adj = 0,
           cex = 1
      )
    }
  })
  draw.circle(x = 5, y = 5, r = r, col = circle_col, border = NA)
  text(x = 5, y = 5, paste('Core:', core_otu))
}
#下面是画图部分，可以用R弄或者用excel
v1 <- c("Cholinergic",
        "GABAergic",
        "Glia",
        "Glutamatergic" ,
        "Kenyon",
        "Monoaminergic",
        "Neuropeptidergic",
        "Poxn")
# 统计每个细胞类型独有的基因

unique_genes <- lapply(names(deg_list), function(ct) {
  this   <- deg_list[[ct]]
  others <- setdiff(names(deg_list), ct)
  other_genes <- unique(unlist(deg_list[others]))
  setdiff(this, other_genes)          # 只在本类型出现
})
names(unique_genes) <- names(deg_list)

# 各细胞类型独有基因数目
unique_summary <- data.frame(
  celltype      = names(unique_genes),
  n_unique      = sapply(unique_genes, length),
  stringsAsFactors = FALSE
) %>%
  arrange(desc(n_unique))

print(unique_summary)

# 保存数目统计
write.table(unique_summary,
            file = "/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/data/Figure2_result05_unique_number.txt",
            sep = "\t", quote = FALSE, row.names = FALSE)
# 按 v1 的细胞类型顺序取真实 private DEG 数，避免标签与数值错位
v2 <- unique_summary$n_unique[match(v1, unique_summary$celltype)]
stopifnot(!anyNA(v2), sum(v2) == 750)

pdf("/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/figure_numbered/Figure2_Fig05_deg_flower.pdf",height = 6,width = 6)
p <- flower_plot(sample = v1, 
                 otu_num = v2, 
                 core_otu = 488, #画图
                 start = 90, a = 0.5, b = 2, r = 1, 
                 ellipse_col = c("Cholinergic"      = "#A8D5BA",  # 柔和薄荷绿
                                 "Kenyon"           = "#9CC3E0",  # 灰蓝
                                 "Glutamatergic"    = "#F5D6B8",  # 浅杏色
                                 "Monoaminergic"    = "#E8A6A0",  # 灰粉
                                 "GABAergic"        = "#F2C66D",  # 柔黄
                                 "Glia"             = "#A9CFA3",  # 灰绿
                                 "Poxn"             = "#EFE3A8",  # 浅黄
                                 "Neuropeptidergic" = "#C9BCDD"), 
                 circle_col = 'white')
print(p)
dev.off()



###5、DEG瀑布图----
###加载包和画图资源
library(tidyverse)
library(reshape2)
library(rstatix)
library(ggpubr)
library(GGally)
library(ggsci)
source("/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/code/custom_function.R")
source("/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/code/custom_plot_function.R")
#读入数据
all_deg <- fread(
  "/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/data/Figure2_data01_All_celltypes_DESeq2_pseudobulk.txt",
  sep         = "\t",
  header      = TRUE,
  data.table  = FALSE,
  check.names = FALSE
)
library(tidyverse)

# 去掉 pvalue 为 NA 的行
all_deg <- all_deg[!is.na(all_deg$pvalue), ]
# 构造 condition 列（timepoint + change）
all_deg$condition <- paste(all_deg$Cell_type, all_deg$Label, sep = "_")
all_deg$cluster <- all_deg$Cell_type

marker_condition <- all_deg
group1_name = "Up"
group2_name = "Down"
plot1_d = 40
plot2_d = 20
text.size = 4

deg.group1 = marker_condition[str_detect(marker_condition$condition,
                                         paste0("_", group1_name)), ]
deg.group2 = marker_condition[str_detect(marker_condition$condition,
                                         paste0("_", group2_name)), ]

### 先画 group1（up） 中高表达的基因
timepoint.order.name = names(sort(table(deg.group1$cluster)))
timepoint.order = 1:length(timepoint.order.name)
names(timepoint.order) = timepoint.order.name

gene.shared = sort(table(deg.group1$Gene))[sort(table(deg.group1$Gene)) >= 2]
gene.shared = names(gene.shared)
gene.unique = sort(table(deg.group1$Gene))[sort(table(deg.group1$Gene)) < 2]
gene.unique = names(gene.unique)

group1.gene.shared = deg.group1[deg.group1$Gene %in% gene.shared,
                                c("Gene", "condition", "cluster")]

gene.shared.freq = as.data.frame(sort(table(group1.gene.shared$Gene)))
colnames(gene.shared.freq) = c("Gene", "freq")
gene.shared.freq$Gene = as.character(gene.shared.freq$Gene)

gene.order = c()
for (freqi in rev(unique(gene.shared.freq$freq))) {
  one.freq.df = as.data.frame(gene.shared.freq %>% filter(freq == freqi))
  if (dim(one.freq.df)[1] > 1) {
    one.gene.left = c()
    for (genei in one.freq.df[, "Gene"]) {
      one.gene.distribution = group1.gene.shared[group1.gene.shared$Gene %in% genei, ]
      one.gene.left = append(one.gene.left,
                             min(timepoint.order[one.gene.distribution$cluster]))
    }
    one.gene.lefttimepoint.df = as.data.frame(one.gene.left)
    one.gene.lefttimepoint.df$Gene = one.freq.df[, "Gene"]
    one.gene.lefttimepoint.df = one.gene.lefttimepoint.df %>% arrange(one.gene.left)
    gene.order = append(gene.order, one.gene.lefttimepoint.df$Gene)
  } else {
    gene.order = append(gene.order, one.freq.df[1, "Gene"])
  }
}

group1.gene.unique = deg.group1[deg.group1$Gene %in% gene.unique,
                                c("Gene", "condition", "cluster")]
group1.gene.unique$cluster = factor(group1.gene.unique$cluster,
                                    levels = timepoint.order.name)
group1.gene.unique = group1.gene.unique %>% arrange(cluster)
gene.order = append(gene.order, group1.gene.unique$Gene)

group1.plot.data = deg.group1[, c("Gene", "condition", "cluster")]
group1.plot.data$Gene = factor(group1.plot.data$Gene, levels = rev(gene.order))
group1.plot.data$cluster = factor(group1.plot.data$cluster,
                                  levels = timepoint.order.name)

p1 = group1.plot.data %>% ggplot(aes(x = cluster, y = Gene)) +
  geom_stripped_cols(odd = "#d9d9d9", even = "white", alpha = 0.5) +
  geom_tile(aes(width = 0.9), color = "#EA6987", fill = "#EA6987") +
  geom_hline(yintercept = length(gene.unique) + 0.5, linetype = 5) +
  scale_y_discrete(paste0("shared: ", length(gene.shared),
                          " genes; unique: ", length(gene.unique), " genes")) +
  scale_x_discrete(expand = c(0, 0)) +
  labs(title = paste0(group1_name, " DEGs")) +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    axis.ticks.y.left = element_blank(),
    axis.text.y.left = element_blank(),
    axis.title.y.left = element_text(size = 16),
    axis.text.x.bottom = element_text(angle = 45, hjust = 1, size = 14, color = "black"),
    axis.title.x.bottom = element_blank(),
    plot.title = element_text(size = 18, hjust = 0.5)
  )

plot1.lower.text.df = as.data.frame(table(group1.gene.unique$cluster))
group1.gene.shared$cluster = factor(group1.gene.shared$cluster,
                                    levels = timepoint.order.name)
plot1.upper.text.df = as.data.frame(table(group1.gene.shared$cluster))
plot1_h = length(gene.unique)
p1
p3 = p1 +
  geom_text(data = plot1.lower.text.df,
            mapping = aes(x = Var1, y = plot1_d, label = Freq), size = text.size) +
  geom_text(data = plot1.upper.text.df,
            mapping = aes(x = Var1, y = plot1_d + plot1_h, label = Freq), size = text.size)
p3


### 再画group2(DOWN)中高表达的基因
timepoint.order.name=names(sort(table(deg.group2$cluster)))
timepoint.order=1:length(timepoint.order.name)
names(timepoint.order)=timepoint.order.name

gene.shared=sort(table(deg.group2$Gene))[sort(table(deg.group2$Gene)) >= 2]
gene.shared=names(gene.shared)
gene.unique=sort(table(deg.group2$Gene))[sort(table(deg.group2$Gene)) < 2]
gene.unique=names(gene.unique)

group2.gene.shared=deg.group2[deg.group2$Gene %in% gene.shared,c("Gene","condition","cluster")]

gene.shared.freq=as.data.frame(sort(table(group2.gene.shared$Gene)))
colnames(gene.shared.freq)=c("Gene","freq")
gene.shared.freq$Gene=as.character(gene.shared.freq$Gene)
gene.order=c()
for (freqi in rev(unique(gene.shared.freq$freq))) {
  one.freq.df=as.data.frame(gene.shared.freq %>% filter(freq == freqi))
  if (dim(one.freq.df)[1] > 1) {
    one.gene.left=c()
    for (genei in one.freq.df[,"Gene"]) {
      one.gene.distribution=group2.gene.shared[group2.gene.shared$Gene %in% genei,]
      one.gene.left=append(one.gene.left,min(timepoint.order[one.gene.distribution$cluster]))
    }
    one.gene.lefttimepoint.df=as.data.frame(one.gene.left)
    one.gene.lefttimepoint.df$Gene=one.freq.df[,"Gene"]
    one.gene.lefttimepoint.df=one.gene.lefttimepoint.df%>%arrange(one.gene.left)
    gene.order=append(gene.order,one.gene.lefttimepoint.df$Gene)
  }else{
    gene.order=append(gene.order,one.freq.df[1,"Gene"])
  }
}

group2.gene.unique=deg.group2[deg.group2$Gene %in% gene.unique,c("Gene","condition","cluster")]
group2.gene.unique$cluster=factor(group2.gene.unique$cluster,levels = timepoint.order.name)
group2.gene.unique=group2.gene.unique%>%arrange(cluster)
gene.order=append(gene.order,group2.gene.unique$Gene)

group2.plot.data=deg.group2[,c("Gene","condition","cluster")]
group2.plot.data$Gene=factor(group2.plot.data$Gene,levels = rev(gene.order))
group2.plot.data$cluster=factor(group2.plot.data$cluster,levels = timepoint.order.name)

p2=group2.plot.data%>%ggplot(aes(x=cluster,y=Gene))+
  geom_stripped_cols(odd = "#d9d9d9",even ="white",alpha=0.5)+
  geom_tile(aes(width=0.9),color="#2F95BE",fill="#2F95BE")+
  geom_hline(yintercept = length(gene.unique)+0.5,linetype=5)+
  scale_y_discrete(paste0("shared: ",length(gene.shared)," genes; unique: ",length(gene.unique)," genes"))+
  scale_x_discrete(expand = c(0,0))+
  labs(title = paste0(group2_name," DEGs"))+
  theme_bw()+
  theme(
    panel.grid = element_blank(),
    axis.ticks.y.left = element_blank(),
    axis.text.y.left = element_blank(),
    axis.title.y.left = element_text(size = 16),
    axis.text.x.bottom = element_text(angle = 45,hjust = 1,size = 14,color = "black"),
    axis.title.x.bottom = element_blank(),
    plot.title = element_text(size = 18,hjust = 0.5)
  )

plot2.lower.text.df=as.data.frame(table(group2.gene.unique$cluster))
group2.gene.shared$cluster=factor(group2.gene.shared$cluster,levels = timepoint.order.name)
plot2.upper.text.df=as.data.frame(table(group2.gene.shared$cluster))
plot2_h = length(gene.unique)

p4 = p2+
  geom_text(data = plot2.lower.text.df,mapping = aes(x=Var1,y=plot2_d,label=Freq),size=text.size)+
  geom_text(data = plot2.upper.text.df,mapping = aes(x=Var1,y=plot2_d+plot2_h,label=Freq),size=text.size)
p4

p3 + p4

p5 <- p3 + p4

ggsave(p5,file = "/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/figure_numbered/Figure2_Fig06_waterfall.pdf", width = 7.5, height = 8)
write.csv(group1.plot.data,"/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/data/Figure2_result06_waterfall_up.csv")
write.csv(group2.plot.data,"/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/data/Figure2_result07_waterfall_down.csv")

#####################################具体差异基因展示-----------------
####6、旋转柱状图(待挑选基因)----
library(gdata)
library(reshape2)
library(tidyverse)
library(ggplot2)
library(dplyr)
data <- fread(
  "/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/data/Figure2_data01_All_celltypes_DESeq2_pseudobulk.txt",
  sep         = "\t",
  header      = TRUE,
  data.table  = FALSE,
  check.names = FALSE
)

# 去掉 DESeq2 表中可能存在的全 NA 占位行
data <- data[!is.na(data$Gene) & !is.na(data$Cell_type) & !is.na(data$Label), ]

deg_up <- subset(data,subset = data$Label %in% "Up")
deg_down <- subset(data,subset = data$Label %in% "Down")

# 展示在多个细胞类型中共同上调、且能串起本课题故事的通路基因：
# WNT（WNT5/DLP）、Semaphorin（SEMA2A）、Slit（SLI）、
# ECM（TIMP）、PVR/PDGF-VEGF（PVF1/PVR）、RTK/GPCR（EGFR/GRK）、
# 黏附（CADN2）、代谢（GYG）、转录调控（HNF4）
gene_list <- c("WNT5", "DLP", "SEMA2A", "TIMP", "PVF1", "PVR",
               "GRK", "EGFR", "SLI", "CADN2", "GYG", "HNF4")

df <- subset(deg_up, Gene %in% gene_list)

gene_counts <- table(df$Gene) 
df <- df %>% mutate(tf_count = gene_counts[Gene])
df <- df %>% filter(tf_count > 1) 
# 按“该基因上调的细胞类型数目”从小到大排序，决定圆环上的旋转顺序
gene_order <- df %>%
  dplyr::distinct(Gene, tf_count) %>%
  dplyr::arrange(tf_count, Gene) %>%
  dplyr::pull(Gene)

df$Gene <- factor(as.character(df$Gene), levels = gene_order)

cell_types <- c("Cholinergic",  "GABAergic", "Glia", "Glutamatergic", "Kenyon",
                "Monoaminergic","Neuropeptidergic","Poxn")
df$Cell_type <- factor(df$Cell_type, levels = cell_types)
df <- unique(df)
# 让输出 CSV 也按“上调细胞类型数从小到大”排列
df <- df %>% dplyr::arrange(Gene, Cell_type)

label_data <- df %>%
  group_by(Gene) %>%
  summarise(total_height = sum(ifelse(is.na(Cell_type), 0, 1)), .groups = "drop") %>%
  mutate(y_pos = total_height + 1.5)

label_data$Gene <- factor(as.character(label_data$Gene), levels = gene_order)  

label_data <- label_data %>%
  mutate(y_pos = ifelse(total_height == 6, 6.5, y_pos),
         y_pos = ifelse(total_height == 5, 5.5, y_pos),
         y_pos = ifelse(total_height == 4, 4.5, y_pos)) 

p <- ggplot(df, aes(x = Gene)) +  
  geom_bar(aes(fill = Cell_type), width = 0.9, color = "white", size = 0.25) +  
  coord_polar(theta = "x", start = 1, clip = "off") +
  
  geom_text(data = label_data, 
            aes(x = Gene, y = y_pos, label = Gene),
            inherit.aes = FALSE,
            size = 2, color = "black", hjust = 0.5, vjust = 0) +
  
  scale_fill_manual(values = c("Cholinergic"      = "#3A5DA3",  # 柔和薄荷绿
                               "Kenyon"           = "#3789C3",  # 灰蓝
                               "Glutamatergic"    = "#A3D2E4",  # 浅杏色
                               "Monoaminergic"    = "#F4DDA4",  # 灰粉
                               "GABAergic"        = "#F7B77D",  # 柔黄
                               "Glia"             = "#E78663",  # 灰绿
                               "Poxn"             = "#E8A09A",  # 浅黄
                               "Neuropeptidergic" = "#AA2F46"  # 灰紫
  )) + 
  guides(fill = guide_legend(reverse = TRUE, title = "Cell type")) + 
  ylim(c(-1, max(label_data$y_pos, na.rm = TRUE) + 0.5)) +
  theme_void() +
  theme(axis.text.x = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        legend.position = "right")

p

ggsave("/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/figure_numbered/Figure2_Fig07_barplot_up.pdf",p,height = 8,width = 8) 
write.csv(df,"/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/data/Figure2_result08_barplot_up.csv")


############下调
# 下调基因选择：突出“突触释放/学习记忆—代谢—胶质/单胺”协同下调，
# 既覆盖经典 marker，也覆盖本课题中与突触和代谢重编程相关的基因。
gene_list <- c("HNF4", "VGLUT", "GAD1", "COX4", "DH31", "IDH",
               "SK", "BRP", "CAMKII", "DDC", "DOP2R", "PFK")

df <- subset(deg_down, Gene %in% gene_list)

gene_counts <- table(df$Gene)
df <- df %>% mutate(tf_count = gene_counts[Gene])

# 按“该基因下调的细胞类型数目”从小到大排序
gene_order <- df %>%
  dplyr::distinct(Gene, tf_count) %>%
  dplyr::arrange(tf_count, Gene) %>%
  dplyr::pull(Gene)

df$Gene <- factor(as.character(df$Gene), levels = gene_order)

df$Cell_type <- factor(df$Cell_type, levels = cell_types)
df <- unique(df)
# 让输出 CSV 也按“下调细胞类型数从小到大”排列
df <- df %>% dplyr::arrange(Gene, Cell_type)

label_data <- df %>%
  group_by(Gene) %>%
  summarise(total_height = sum(ifelse(is.na(Cell_type), 0, 1)), .groups = "drop") %>%
  mutate(y_pos = total_height + 1.5)

label_data$Gene <- factor(as.character(label_data$Gene), levels = gene_order)

label_data <- label_data %>%
  mutate(y_pos = ifelse(total_height == 6, 6.5, y_pos),
         y_pos = ifelse(total_height == 5, 5.5, y_pos),
         y_pos = ifelse(total_height == 4, 4.5, y_pos))

p <- ggplot(df, aes(x = Gene)) +
  geom_bar(aes(fill = Cell_type), width = 0.9, color = "white", size = 0.25) + 
  coord_polar(theta = "x", start = 1, clip = "off") +
  geom_text(data = label_data, 
            aes(x = Gene, y = y_pos, label = Gene),
            inherit.aes = FALSE,
            size = 2, color = "black", hjust = 0.5, vjust = 0) +
  
  scale_fill_manual(values = c("Cholinergic"      = "#AA2F46",  # 柔和薄荷绿
                               "Kenyon"           = "#E8A09A",  # 灰蓝
                               "Glutamatergic"    = "#E78663",  # 浅杏色
                               "Monoaminergic"    = "#F7B77D",  # 灰粉
                               "GABAergic"        = "#F4DDA4",  # 柔黄
                               "Glia"             = "#A3D2E4",  # 灰绿
                               "Poxn"             = "#3789C3",  # 浅黄
                               "Neuropeptidergic" = "#3A5DA3"  # 灰紫
  )) + 
  guides(fill = guide_legend(reverse = TRUE, title = "Cell type")) + 
  ylim(c(-1, max(label_data$y_pos, na.rm = TRUE) + 0.5)) +
  theme_void() +
  theme(axis.text.x = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        legend.position = "right")

p

ggsave("/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/figure_numbered/Figure2_Fig08_barplot_down.pdf",p,height = 8,width = 8) 
write.csv(df,"/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/data/Figure2_result09_barplot_down.csv")

####7、common基因热图（和统计结果一起跑）----
library(data.table)
library(dplyr)
library(tidyr)
library(pheatmap)

# 1. 读取差异结果
markers <- fread(
  "/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/data/Figure2_data01_All_celltypes_DESeq2_pseudobulk.txt",
  sep = "\t", header = TRUE, data.table = FALSE, check.names = FALSE
)

# 2. 从 488 个全共享 DEG 中选取具有展示意义的基因
#    按功能分为 7 个模块；所有基因均来自 Figure2_result02_common_genes.txt
common_genes <- read.table(
  "/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/data/Figure2_result02_common_genes.txt",
  header = TRUE, stringsAsFactors = FALSE
)$gene

gene_modules <- list(
  Synaptic = c("BRP", "RDL", "PKA-C1", "RUT", "DNC", "CAMKI"),
  Neurotransmitter = c("DDC", "DOP2R", "DATI", "NACHRBETA1", "5-HT1B", "SNPF"),
  Metabolism = c("SIMA", "ENO", "OSI", "IDH3A", "UCP4A"),
  TF = c("PDP1", "PROS", "ONECUT"),
  `ECM/adhesion` = c("TIMP", "CADN", "FAS2", "SDC"),
  `GPCR/Ca2+` = c("BARK", "TRPGAMMA", "ARR2", "IPK1"),
  `Vesicle/centriole` = c("LOVIT", "CP110")
)

target_genes <- unlist(gene_modules, use.names = FALSE)
target_genes <- intersect(target_genes, common_genes)

# 3. 基因 × 细胞类型 log2FC 矩阵（不转置：行=基因，列=细胞类型）
mat_lfc <- markers %>%
  filter(Gene %in% target_genes) %>%
  dplyr::select(Gene, Cell_type, log2FoldChange) %>%
  pivot_wider(names_from = Cell_type, values_from = log2FoldChange) %>%
  tibble::column_to_rownames("Gene") %>%
  as.matrix()

heat_celltypes <- c("Cholinergic", "GABAergic", "Glia", "Glutamatergic",
                    "Kenyon", "Monoaminergic", "Neuropeptidergic", "Poxn")
mat_lfc <- mat_lfc[target_genes, heat_celltypes, drop = FALSE]

# 4. Nature 风格：以 0 为中心的发散色，蓝负红正；极端值 winsorize 到 ±8
lim <- min(8, max(abs(mat_lfc), na.rm = TRUE))
mat_plot <- mat_lfc
mat_plot[mat_plot >  lim] <-  lim
mat_plot[mat_plot < -lim] <- -lim

# 5. 行注释：功能模块
module_vec <- rep(names(gene_modules), lengths(gene_modules))
module_vec <- module_vec[match(target_genes, unlist(gene_modules, use.names = FALSE))]
annotation_row <- data.frame(
  Module = factor(module_vec, levels = names(gene_modules)),
  row.names = target_genes
)

# 6. 列注释：细胞类型 + 细胞大类
celltype_colors <- c(
  "Cholinergic"      = "#AA2F46",
  "GABAergic"        = "#F4DDA4",
  "Glia"             = "#A3D2E4",
  "Glutamatergic"    = "#E78663",
  "Kenyon"           = "#E8A09A",
  "Monoaminergic"    = "#F7B77D",
  "Neuropeptidergic" = "#3A5DA3",
  "Poxn"             = "#3789C3"
)
group_colors <- c(
  "Glia"   = "#A8D5BA",
  "Kenyon" = "#9CC3E0",
  "Neuron" = "#C9BCDD"
)
annotation_col <- data.frame(
  Group = factor(
    ifelse(heat_celltypes == "Glia", "Glia",
           ifelse(heat_celltypes == "Kenyon", "Kenyon", "Neuron")),
    levels = names(group_colors)
  ),
  Cell_type = factor(heat_celltypes, levels = names(celltype_colors)),
  row.names = heat_celltypes
)

module_colors <- c(
  "Synaptic"          = "#4C72B0",
  "Neurotransmitter"  = "#C44E52",
  "Metabolism"        = "#55A868",
  "TF"                = "#8172B3",
  "ECM/adhesion"      = "#DD8452",
  "GPCR/Ca2+"         = "#CCB974",
  "Vesicle/centriole" = "#64B5CD"
)

annotation_colors <- list(
  Module    = module_colors,
  Cell_type = celltype_colors,
  Group     = group_colors
)

pheatmap(
  mat_plot,
  color             = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
  breaks            = seq(-lim, lim, length.out = 101),
  cluster_rows      = TRUE,
  cluster_cols      = FALSE,
  clustering_method = "ward.D2",
  annotation_row    = annotation_row,
  annotation_col    = annotation_col,
  annotation_colors = annotation_colors,
  show_rownames     = TRUE,
  show_colnames     = TRUE,
  fontsize_row      = 8.5,
  fontsize_col      = 8.5,
  angle_col         = 45,
  border_color      = NA,
  treeheight_row    = 20,
  treeheight_col    = 0,
  cellwidth         = 20,
  cellheight        = 14,
  legend            = TRUE,
  filename          = "/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/figure_numbered/Figure2_Fig10_deg_common_heatmap.pdf",
  width             = 9.5,
  height            = 8.6
)

###8、差异四象火山图----
library(tidyverse)
library(ggrepel)

kenyon_deg <- fread(
  "/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/data/Figure2_data03_Kenyon_DESeq2_pseudobulk_all.txt",
  sep         = "\t",
  header      = TRUE,
  data.table  = FALSE,
  check.names = FALSE
)
glia_deg <- fread(
  "/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/data/Figure2_data04_Glia_DESeq2_pseudobulk_all.txt",
  sep         = "\t",
  header      = TRUE,
  data.table  = FALSE,
  check.names = FALSE
)
plot.data1 <- kenyon_deg %>%
  dplyr::select(Gene, kenyon_log2FoldChange = log2FoldChange, kenyon_padj = padj) %>%
  inner_join(
    glia_deg %>% 
      dplyr::select(Gene, glia_log2FoldChange = log2FoldChange, glia_padj = padj),
    by = "Gene"
  ) %>%
  filter(is.finite(kenyon_log2FoldChange) & is.finite(glia_log2FoldChange)) %>%
  mutate(
    status = case_when(
      kenyon_log2FoldChange >  0.58 & glia_log2FoldChange >  0.58 ~ "kenyon_Upregulated",
      kenyon_log2FoldChange >  0.58 & glia_log2FoldChange < -0.58 ~ "glia_Upregulated",
      kenyon_log2FoldChange < -0.58 & glia_log2FoldChange >  0.58 ~ "kenyon_Downregulated",
      kenyon_log2FoldChange < -0.58 & glia_log2FoldChange < -0.58 ~ "glia_Downregulated",
      TRUE ~ "No-change"
    )
  )

counts <- plot.data1 %>%
  dplyr::count(status) %>%        # 强制使用 dplyr
  pivot_wider(names_from = status, values_from = n, values_fill = 0)

get_count <- function(df, name){
  if (name %in% colnames(df)) df[[name]] else 0
}

n_kenyonUp  <- get_count(counts, "kenyon_Upregulated")
n_kenyonDn  <- get_count(counts, "kenyon_Downregulated")
n_gliaUp <- get_count(counts, "glia_Upregulated")
n_gliaDn <- get_count(counts, "glia_Downregulated")
n_NoCh <- get_count(counts, "No-change")

# Kenyon vs Glia 展示基因：兼顾“共同下调的突触/学习记忆基因”、
# “Kenyon 上调而 Glia 下调的胶质/谷氨酸相关基因”和“共同上调的胶质身份基因”
top_genes <- c("PKA-C1", "RUT", "NEP1", "RDL",
               "HNF4", "SARM", "VGLUT",
               "REPO")

my_colors <- c(
  "kenyon_Upregulated"   = "#D9CCE3",
  "kenyon_Downregulated" = "#9E6A97",
  "glia_Upregulated"  = "#D6DDF7",
  "glia_Downregulated"= "#C789C9",
  "No-change"       = "gray75"
)

p <- ggplot(plot.data1, aes(x = kenyon_log2FoldChange, y = glia_log2FoldChange, color = status)) +
  geom_point(alpha = 0.78, size = 2.1) +
  scale_color_manual(values = my_colors, name = "Regulation Status") +
  
  geom_vline(xintercept = c(-0.58, 0.58), linetype="dashed", size=0.5) +
  geom_hline(yintercept = c(-0.58, 0.58), linetype="dashed", size=0.5) +
  
  coord_cartesian(xlim = c(-10,10), ylim = c(-10,10)) +
  labs(
    x = expression(log[2]*" Fold Change  in kenyon"),
    y = expression(log[2]*" Fold Change  in glia")
  ) +
  
  theme_minimal(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(size=0.6, color="black"),
    axis.ticks = element_line(size=0.6),
    legend.position = c(0.92,0.83),
    legend.background = element_blank()
  ) +
  
  annotate("text", x=-4.8, y=3.5, label="kenyon_Downregulated", fontface="bold", size=5) +
  annotate("text", x=-4.8, y=3.0, label=n_kenyonDn, size=5) +
  annotate("text", x=4.8, y=3.5,  label="kenyon_Upregulated",  fontface="bold", size=5) +
  annotate("text", x=4.8, y=3.0,  label=n_kenyonUp, size=5) +
  annotate("text", x=-4.8, y=-3.5, label="glia_Downregulated", fontface="bold", size=5) +
  annotate("text", x=-4.8, y=-3.0, label=n_gliaDn, size=5) +
  annotate("text", x=4.8,  y=-3.5, label="glia_Upregulated", fontface="bold", size=5) +
  annotate("text", x=4.8,  y=-3.0, label=n_gliaUp, size=5) +
  
  geom_text_repel(
    data = plot.data1 %>% filter(Gene %in% top_genes),
    aes(label = Gene),
    size = 3.4,
    box.padding = 0.35
  )+
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black", size = 0.6),
    axis.ticks = element_line(size = 0.6),
    legend.position = "top",
    legend.justification = "center",
    legend.background = element_blank(),
    legend.key = element_rect(fill = NA),
    plot.margin = margin(5.5, 60, 5.5, 5.5)
  )

p

ggsave("/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/figure_numbered/Figure2_Fig09_four_quadrant.pdf", p, width=6, height=6)
write.csv(plot.data1,"/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/data/Figure2_result10_four_quadrant.csv")


# 其他细胞类型组合的四象限图
# 逻辑与 Kenyon vs Glia 完全一致：0.58 阈值、±10 坐标、四类状态、指定基因标注。
plot_quadrant_pair <- function(x_name, y_name, x_short, y_short,
                               x_file, y_file,
                               label_genes, fig_no, csv_file) {
  x_deg <- fread(x_file, sep = "\t", header = TRUE,
                 data.table = FALSE, check.names = FALSE)
  y_deg <- fread(y_file, sep = "\t", header = TRUE,
                 data.table = FALSE, check.names = FALSE)

  x_col <- paste0(x_name, "_log2FoldChange")
  y_col <- paste0(y_name, "_log2FoldChange")

  pair_df <- x_deg %>%
    dplyr::select(Gene, !!x_col := log2FoldChange,
                  !!paste0(x_name, "_padj") := padj) %>%
    inner_join(
      y_deg %>%
        dplyr::select(Gene, !!y_col := log2FoldChange,
                      !!paste0(y_name, "_padj") := padj),
      by = "Gene"
    ) %>%
    filter(is.finite(.data[[x_col]]) & is.finite(.data[[y_col]])) %>%
    mutate(
      status = case_when(
        .data[[x_col]] >  0.58 & .data[[y_col]] >  0.58 ~ paste0(x_short, "_Up"),
        .data[[x_col]] >  0.58 & .data[[y_col]] < -0.58 ~ paste0(y_short, "_Up"),
        .data[[x_col]] < -0.58 & .data[[y_col]] >  0.58 ~ paste0(x_short, "_Down"),
        .data[[x_col]] < -0.58 & .data[[y_col]] < -0.58 ~ paste0(y_short, "_Down"),
        TRUE ~ "No-change"
      )
    )

  counts <- pair_df %>%
    dplyr::count(status) %>%
    pivot_wider(names_from = status, values_from = n, values_fill = 0)

  get_count <- function(df, name) if (name %in% colnames(df)) df[[name]] else 0

  n_xUp <- get_count(counts, paste0(x_short, "_Up"))
  n_xDn <- get_count(counts, paste0(x_short, "_Down"))
  n_yUp <- get_count(counts, paste0(y_short, "_Up"))
  n_yDn <- get_count(counts, paste0(y_short, "_Down"))

  my_colors <- setNames(
    c("#D9CCE3", "#9E6A97", "#D6DDF7", "#C789C9", "grey75"),
    c(paste0(x_short, "_Up"), paste0(x_short, "_Down"),
      paste0(y_short, "_Up"), paste0(y_short, "_Down"),
      "No-change")
  )

  p <- ggplot(pair_df, aes(x = .data[[x_col]], y = .data[[y_col]],
                           color = status)) +
    geom_point(alpha = 0.78, size = 2.1) +
    scale_color_manual(values = my_colors, name = "Regulation Status") +
    guides(color = guide_legend(nrow = 2, byrow = TRUE, title = "Regulation")) +
    geom_vline(xintercept = c(-0.58, 0.58), linetype = "dashed", linewidth = 0.5) +
    geom_hline(yintercept = c(-0.58, 0.58), linetype = "dashed", linewidth = 0.5) +
    coord_cartesian(xlim = c(-10, 10), ylim = c(-10, 10)) +
    labs(
      x = bquote(log[2] * " Fold Change in " * .(x_name)),
      y = bquote(log[2] * " Fold Change in " * .(y_name)),
      title = paste0(x_name, " vs ", y_name)
    ) +
    theme_minimal(base_size = 14) +
    theme(
      panel.grid = element_blank(),
      axis.line = element_line(linewidth = 0.6, color = "black"),
      axis.ticks = element_line(linewidth = 0.6),
      legend.position = "top",
      legend.justification = "center",
      legend.background = element_blank(),
      legend.key = element_rect(fill = NA),
      legend.text = element_text(size = 8.5),
      legend.title = element_text(size = 9),
      plot.margin = margin(5.5, 5, 5.5, 5)
    ) +
    annotate("text", x = -4.8, y = 3.5,
             label = paste0(x_short, "_Down (n=", n_xDn, ")"),
             fontface = "bold", size = 4.2) +
    annotate("text", x =  4.8, y = 3.5,
             label = paste0(x_short, "_Up (n=", n_xUp, ")"),
             fontface = "bold", size = 4.2) +
    annotate("text", x = -4.8, y = -3.5,
             label = paste0(y_short, "_Down (n=", n_yDn, ")"),
             fontface = "bold", size = 4.2) +
    annotate("text", x =  4.8, y = -3.5,
             label = paste0(y_short, "_Up (n=", n_yUp, ")"),
             fontface = "bold", size = 4.2) +
    geom_text_repel(
      data = pair_df %>% filter(Gene %in% unique(label_genes)),
      aes(label = Gene),
      size = 3.4,
      box.padding = 0.35
    )

  ggsave(
    file.path(
      "/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/figure_numbered",
      sprintf("Figure2_Fig%02d_%s_vs_%s_four_quadrant.pdf",
              fig_no, x_name, y_name)
    ),
    p, width = 7, height = 6.5
  )

  write.csv(pair_df, csv_file, row.names = FALSE)
}

quad_pairs <- list(
  list(
    x_name = "Cholinergic", y_name = "GABAergic",
    x_short = "Chol", y_short = "GABA",
    x_file = "/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/data/Figure2_data05_Cholinergic_DESeq2_pseudobulk_all.txt",
    y_file = "/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/data/Figure2_data06_GABAergic_DESeq2_pseudobulk_all.txt",
    genes = c("ACJ6", "GAD1", "VGAT", "RDL", "NACHRBETA1"),
    fig_no = 19,
    csv_file = "/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/data/Figure2_result11_four_quadrant_Cholinergic_vs_GABAergic.csv"
  ),
  list(
    x_name = "Glutamatergic", y_name = "GABAergic",
    x_short = "Glu", y_short = "GABA",
    x_file = "/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/data/Figure2_data07_Glutamatergic_DESeq2_pseudobulk_all.txt",
    y_file = "/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/data/Figure2_data06_GABAergic_DESeq2_pseudobulk_all.txt",
    genes = c("VGLUT", "EAAT1", "GAD1", "VGAT", "DLG1", "NMDAR1"),
    fig_no = 20,
    csv_file = "/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/data/Figure2_result12_four_quadrant_Glutamatergic_vs_GABAergic.csv"
  ),
  list(
    x_name = "Monoaminergic", y_name = "Neuropeptidergic",
    x_short = "Mono", y_short = "Neuro",
    x_file = "/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/data/Figure2_data08_Monoaminergic_DESeq2_pseudobulk_all.txt",
    y_file = "/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/data/Figure2_data09_Neuropeptidergic_DESeq2_pseudobulk_all.txt",
    genes = c("VMAT", "DAT", "FMRFA", "SNPF", "SERT", "DOP2R"),
    fig_no = 21,
    csv_file = "/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/data/Figure2_result13_four_quadrant_Monoaminergic_vs_Neuropeptidergic.csv"
  )
)

for (cfg in quad_pairs) {
  plot_quadrant_pair(
    x_name = cfg$x_name, y_name = cfg$y_name,
    x_short = cfg$x_short, y_short = cfg$y_short,
    x_file = cfg$x_file, y_file = cfg$y_file,
    label_genes = cfg$genes, fig_no = cfg$fig_no,
    csv_file = cfg$csv_file
  )
}

##################9、普通火山图(挑选经典 marker / 生物学意义基因差异基因)----
merged <- readRDS("/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/data/Figure2_data02_all_combined_filtered.rds")
table(merged$celltype_major)
unique(merged$Species)
#1. 设置参数
cell_types <- c("Cholinergic", "GABAergic", "Glia", "Glutamatergic", "Kenyon",
                "Monoaminergic","Neuropeptidergic","Poxn")
comparisons <- c("Mosquito", "Drosophila")

# 定义阈值
logFC.cutoff <- 0.25
padjvalue.cutoff <- 0.05

# 定义关注的基因（可以根据需要修改）
# 每种细胞类型展示的“明星/生物学意义”基因（按文献 marker + 本课题对比结果整理）
label_genes <- list(
  Cholinergic = c("NACHRBETA1", "NACHRALPHA6", "VACHT", "ACJ6", "ACE"),
  GABAergic = c("RDL", "GAD1", "VGAT", "GABA-B-R3", "LCCH3"),
  Glia = c("HNF4", "REPO", "NRG", "EAAT1", "MFAS"),
  Glutamatergic = c("VGLUT", "NMDAR1", "DLG1", "EAAT2"),
  Kenyon = c("PKA-C1", "RUT", "DNC", "EY", "NEP1"),
  Monoaminergic = c("VMAT", "DDC", "DAT", "PLE", "DOP2R"),
  Neuropeptidergic = c("FMRFA", "DH31", "ASTC", "SNPF", "PDF"),
  Poxn = c("POXN", "PROS", "SOXN", "NVY", "USP")
)

# 定义颜色
change_colors <- c("UP" = "#E64B35", "DOWN" = "#3182BD", "NOT" = "gray80")

# 设置输出目录
outdir <- path.expand("/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/figure_numbered/")
volcano_fig <- c(
  Cholinergic = "Figure2_Fig11_volcano_cholinergic.pdf",
  GABAergic = "Figure2_Fig12_volcano_gabaergic.pdf",
  Glia = "Figure2_Fig13_volcano_glia.pdf",
  Glutamatergic = "Figure2_Fig14_volcano_glutamatergic.pdf",
  Kenyon = "Figure2_Fig15_volcano_kenyon.pdf",
  Monoaminergic = "Figure2_Fig16_volcano_monoaminergic.pdf",
  Neuropeptidergic = "Figure2_Fig17_volcano_neuropeptidergic.pdf",
  Poxn = "Figure2_Fig18_volcano_poxn.pdf"
)

# 读取汇总结果
library(data.table)
all_deg <- fread(
  "/data/home/caojt/SIBE_2/final_verified/Figure2-DEG/data/Figure2_data01_All_celltypes_DESeq2_pseudobulk.txt",
  sep         = "\t",
  header      = TRUE,
  data.table  = FALSE,
  check.names = FALSE
)
# 阈值（与 DESeq2 分析保持一致）
padj_cutoff <- 0.05
lfc_cutoff  <- 0.25

# 画单个细胞类型的火山图
plot_volcano <- function(df, ct_name,
                         padj_cutoff = 0.05,
                         lfc_cutoff  = 0.25,
                         label_genes = NULL) {
  
  df <- df %>%
    dplyr::mutate(
      neg_log10_padj = -log10(padj),
      # 处理 padj = 0 的情况，避免 Inf
      neg_log10_padj = ifelse(is.infinite(neg_log10_padj),
                              max(neg_log10_padj[is.finite(neg_log10_padj)]) + 5,
                              neg_log10_padj),
      Label = factor(Label, levels = c("Up", "Down", "Not"))
    )
  
  # 挑选用于标注的基因：Top Up + Top Down
  if (!is.null(label_genes) && length(label_genes) > 0) {
    # 只展示指定的细胞类型 marker / 课题相关基因
    label_df <- df %>%
      dplyr::filter(toupper(Gene) %in% toupper(label_genes),
                    Label != "Not")
  } else {
    # 兜底：如果没有指定列表，仍展示 Top Up + Top Down
    top_up <- df %>%
      dplyr::filter(Label == "Up") %>%
      dplyr::arrange(dplyr::desc(log2FoldChange)) %>%
      dplyr::slice_head(n = 10)
    top_down <- df %>%
      dplyr::filter(Label == "Down") %>%
      dplyr::arrange(log2FoldChange) %>%
      dplyr::slice_head(n = 10)
    label_df <- dplyr::bind_rows(top_up, top_down)
  }
  
  n_up   <- sum(df$Label == "Up",   na.rm = TRUE)
  n_down <- sum(df$Label == "Down", na.rm = TRUE)
  
  p <- ggplot(df, aes(x = log2FoldChange, y = neg_log10_padj)) +
    geom_point(aes(color = Label), size = 0.8, alpha = 0.7) +
    scale_color_manual(
      values = c("Up" = "#D7263D", "Down" = "#1B6CA8", "Not" = "grey75"),
      name = NULL
    ) +
    geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff),
               linetype = "dashed", color = "grey40", linewidth = 0.3) +
    geom_hline(yintercept = -log10(padj_cutoff),
               linetype = "dashed", color = "grey40", linewidth = 0.3) +
    geom_text_repel(
      data = label_df,
      aes(label = Gene),
      size = 2.45,
      max.overlaps = 50,
      box.padding = 0.35,
      segment.size = 0.25,
      min.segment.length = 0
    ) +
    labs(
      title = paste0(ct_name, "  (Up = ", n_up, ", Down = ", n_down, ")"),
      subtitle = "Mosquito vs Drosophila",
      x = expression(log[2]~"Fold Change (Mosquito / Drosophila)"),
      y = expression(-log[10]~"(padj)")
    ) +
    theme_bw(base_size = 11) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", size = 11),
      plot.subtitle = element_text(size = 9, color = "grey30")
    )
  
  return(p)
}

# 对每个细胞类型画图并保存
celltype_list <- unique(all_deg$Cell_type)
volcano_plot_list <- list()

for (ct in celltype_list) {
  df_ct <- all_deg %>% dplyr::filter(Cell_type == ct)
  if (nrow(df_ct) == 0) next
  
  p <- plot_volcano(df_ct, ct, label_genes = label_genes[[ct]])
  volcano_plot_list[[ct]] <- p
  
  ggsave(
    filename = file.path(outdir, volcano_fig[ct]),
    plot = p, width = 5, height = 4.5, device = "pdf"
  )
}


