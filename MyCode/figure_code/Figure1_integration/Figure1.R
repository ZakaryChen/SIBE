#### Load packages ----
library(Seurat)
library(tidyverse)
library(patchwork)
library(ggplot2)
library(SeuratData)
library(dplyr) 
options(device = function(...) grDevices::pdf(file.path(tempdir(), "fig1_implicit_device.pdf")))
setwd("/data/home/caojt/SIBE_2/")
outdir <- "/data/home/caojt/SIBE_2/final_verified/Figure1-分群/figure_numbered/"

merged<-readRDS("/data/home/caojt/SIBE_2/final_verified/Figure1-分群/data/Figure1_data01_integrate.nf2000_dims40.rds")
clusters_to_remove <- c( "Unannotated")

# 使用 subset 函数排除这些 cluster
merged_filtered <- subset(merged, idents = setdiff(levels(merged), clusters_to_remove))
table(Idents(merged_filtered))

saveRDS(merged_filtered,'/data/home/caojt/SIBE_2/final_verified/Figure1-分群/data/Figure1_result01_integrate.nf2000_dims40_filtered.rds')


####============== Umap图  ===================
merged<-readRDS("/data/home/caojt/SIBE_2/final_verified/Figure1-分群/data/Figure1_result01_integrate.nf2000_dims40_filtered.rds")

#### 比例  
df = data.frame(clu=names(table(merged$celltype_major)),
                per=sprintf("%1.2f%%", 100*table(merged$celltype_major)/length(merged$celltype_major)))

merged$type_per = df[match(merged$celltype_major,df$clu),2]
merged$type_per = paste0(merged$celltype_major," (",merged$type_per,")")
table(merged$type_per)
# Acinar cells (31.31%) Acinar-to-Ductal cells (8.00%)               B cells (22.61%)            CD4+T cells (8.91%) 
# 33953                           8675                          24518                           9663 
# CD8+T cells (5.98%)          DC-like cells (0.74%)        Dendritic Cells (0.20%)           Ductal cells (5.86%) 
# 6489                            806                            214                           6360 
# EMT-like cells (2.00%)        Endocrine cells (0.39%)      Endothelial cells (1.93%)            Fibroblasts (1.03%) 
# 2171                            427                           2097                           1121 
# Innate lymphoid cells (1.05%)            Macrophages (3.80%) Natural Killer T cells (0.33%)                    pDC (0.36%) 
# 1137                           4123                            361                            387 
# Plasma cells (3.14%)  Proliferating T cells (0.10%)          Schwann cells (1.92%)         Stellate cells (0.33%) 
# 3408                            113                           2080                            355 


####UMAP----
# 获取每个cell的UMAP坐标和分类
df1=merged@reductions$umap@cell.embeddings %>%
  as.data.frame() %>%
  cbind(cluster=merged$type_per)
head(df1)
# 计算每个类的坐标重心
df2=sapply( split(df1[, 1:2], df1$cluster), function(x){ apply(x,2,mean) }) %>%
  t() %>% as.data.frame() #%>% rename( 'UMAP_1'='UMAP 1', 'UMAP_2'='UMAP 2' )
df2$cluster=rownames(df2)
df2
head(df2)


type_colors=c(# 自定义颜色分配
  "Cholinergic"        = "#B5DEB5",  # 浅绿
  "Kenyon"             = "#9BC4E2",  # 天蓝
  "Glutamatergic"      = "#A895CF",  # 浅桃
  "Monoaminergic"      = "#E8A09A",  # 珊瑚粉
  "Neuropeptidergic"   = "#4DBBD5FF",  # 中绿
  "GABAergic"          = "#F4C95D",  # 芥末黄
  "Clock"              = "#E0913C",  # 琥珀橙
  "Glia"               = "#8FBF8F",  # 苔绿
  "Poxn"               = "#F1E6A8",  # 浅黄
  "Mechanosensory"     = "#C6B8DE",  # 薰衣草紫
  "OPN"                = "#FFC1C1",  # 灰橄榄
  "fru"                = "#F7D9C4"  # 中紫
)


# type_colors=c("#9ACBDE","#F47892","#64AE59","#6DCCDD",
#               "#ad6593","#F6A395","#C4A5DE","#B9C984",
#               "#F8AD77","#FF6347","#EDC6DD")

p1 <- DimPlot(merged, reduction = "umap",
              split.by = "Species",
              raster = FALSE, cols = type_colors,
              pt.size = 0.00025) +    # 添加这一行，数值越小点越小
  theme_bw() +
  labs(x = "UMAP 1", y = "UMAP 2", title = "") +
  theme(panel.grid = element_blank(), aspect.ratio = 1)


ggsave(file.path(outdir,'Figure1_Fig01_umap_group_split.pdf'),
       p1,
       height=15,
       width=30)


outdir <- "/data/home/caojt/SIBE_2/final_verified/Figure1-分群/figure_numbered/"
px <- DimPlot(merged, reduction = "umap",
              raster = FALSE, cols = type_colors,
              label = TRUE, label.box = TRUE, label.size = 4, repel = TRUE,
              pt.size = 0.01) +    # 添加这一行，数值越小点越小
  theme_bw() +
  labs(x = "UMAP 1", y = "UMAP 2", title = "") +
  theme(panel.grid = element_blank(), aspect.ratio = 1)

ggsave(file.path(outdir,'Figure1_Fig02_umap_labeled.pdf'),
       px,
       height=16,
       width=24)


####============== 全部细胞类型 物种 填充 ===================
Sample_origincolors <- c("#F47892","#6DCCDD")
merged$Sample_origin <- factor(merged$Species, levels = c("Mosquito","Drosophila"))

# 获取每个cell的UMAP坐标和分类
df1=merged@reductions$umap@cell.embeddings %>%
  as.data.frame() %>%
  cbind(cluster=merged$Species)
head(df1)

# 计算每个类的坐标重心
df2=sapply( split(df1[, 1:2], df1$cluster), function(x){ apply(x,2,mean) }) %>%
  t() %>% as.data.frame() %>%
  rename( x=umap_1, y=umap_2 )
df2$cluster=rownames(df2)
df2

p1 <- ggplot(df1, aes(umap_1, umap_2, color=cluster))+
  geom_point(size = 0.001 , alpha = 1)+
  coord_fixed()+ #使x和y轴比例尺一致
  guides(fill = guide_legend(override.aes = list(size = 3)))+ #放大图例的点
  scale_color_manual(values= Sample_origincolors)+ #donor_colors  group_colors  type_colors
  geom_segment(aes(x = min(df1$umap_1) , y = min(df1$umap_2) -2 ,
                   xend = min(df1$umap_1) +3, yend = min(df1$umap_2) -2  ),
               colour = "black", size=0.5,arrow = arrow(length = unit(0.3,"cm")))+ 
  geom_segment(aes(x = min(df1$umap_1)  , y = min(df1$umap_2) -2  ,
                   xend = min(df1$umap_1) , yend = min(df1$umap_2) +1 ),
               colour = "black", size=0.5,arrow = arrow(length = unit(0.3,"cm"))) +
  annotate("text", x = min(df1$umap_1) +1.5, y = min(df1$umap_2) -3, label = "UMAP 1",
           color="black",size = 2 ) + #, fontface="bold"
  annotate("text", x = min(df1$umap_1) -1, y = min(df1$umap_2) -1, label = "UMAP 2",
           color="black",size = 2 ,angle=90) + #, fontface="bold"
  scale_y_continuous(breaks = NULL)+
  guides(color=guide_legend(title = " ",override.aes = list(size=4,alpha=1)))+ #设置图例标题,点的大小
  theme(panel.grid.major = element_blank(), #主网格线
        panel.grid.minor = element_blank(), #次网格线
        panel.border = element_blank(), #边框
        axis.title = element_blank(),  #轴标题
        axis.text = element_blank(), # 文本
        axis.ticks = element_blank(),
        legend.key = element_rect(fill = "white"),
        # plot.background=element_rect(fill="white"),
        panel.background = element_rect(fill = 'white') #图片背景色
  )

p1
ggsave(file.path(outdir,'Figure1_Fig03_umap_sample_origin.pdf'),
       p1,
       height=5.6,
       width=5.6)



############ marker 气泡图-----
DefaultAssay(merged) <- "RNA"
# 关键：合并 layers
merged[["RNA"]] <- JoinLayers(merged[["RNA"]])
merged <- NormalizeData(merged)
merged <- SetIdent(merged, value = "celltype_major")
markers <- FindAllMarkers(
  merged,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)
write.table(markers,
            '/data/home/caojt/SIBE_2/final_verified/Figure1-分群/data/Figure1_result02_all.markers.csv',
            quote = F,
            sep = ",",
            row.names = F)
###载入标签
markers_dotplot <- list(
  Cholinergic = c("ChAT", "VAChT"),
  Clock = c("cry","Dh44","PVRAP"),
  fru = c("Ms","fru", "tei"),
  GABAergic = c("VGAT","AAEL027106","Gad1"),
  Glia = c( "Gs2","Eaat1", "Gat"),
  Glutamatergic = c("VGlut"),
  Kenyon = c("crb", "CG32204", "Pka-C1"),
  Mechanosensory=c("AAEL025342","AAEL002192","AAEL025041"),
  Monoaminergic = c("ple","DAT","Vmat"),
  Neuropeptidergic=c("FMRFa",  "CCHa2","AAEL011702"),
  OPN = c("otp","SiaT", "acj6"),
  Poxn=c("CG14687","Poxn","Pde6")
  
)
major_markers_core <- markers_dotplot
major_markers_core <- lapply(major_markers_core, toupper)

####基因顺序：按 list 定义顺序去重
feat_vec <- unique(unlist(major_markers_core, use.names = FALSE))

library(RColorBrewer)

####细胞类型：按首字母排序并设为 factor
sorted_celltypes <- sort(unique(as.character(merged$celltype_major)))

merged$celltype_major <- factor(
  merged$celltype_major,
  levels = sorted_celltypes
)

Idents(merged) <- "celltype_major"

p_dot <- DotPlot(
  merged,
  features = feat_vec,
  group.by = "celltype_major",
  col.min = -3
) +
  RotatedAxis() +
  scale_x_discrete("", limits = feat_vec) +
  scale_y_discrete("", limits = rev(levels(merged$celltype_major))) +
  scale_size_continuous(range = c(2, 8)) +
  scale_color_gradientn(
    colors = rev(brewer.pal(n = 11, name = "RdYlBu")),
    values = scales::rescale(c(0, 0.1,0.2, 0.4, 0.6, 0.8,0.9, 1)),  # 深色区间拉宽
    name = "Average Expression"
  )
#dev.new()
print(p_dot)
dev.new()
####保存图片
ggsave(
  filename = file.path(outdir, "Figure1_Fig04_dotplot_all.pdf"),
  plot = p_dot,
  width = 14,
  height = 6,
  units = "in",
  dpi = 300
)

#######物种单独气泡图
library(Seurat)
print(table(merged$Species)) 

# 提取果蝇 (Drosophila) 对象
fly_seurat <- subset(merged, subset = Species == "Drosophila")
# 提取蚊子 (Mosquito) 对象
mos_seurat <- subset(merged, subset = Species == "Mosquito")
rm(merged)
gc() 
#分别保存为 RDS 文件
saveRDS(fly_seurat, file = "/data/home/caojt/SIBE_2/final_verified/Figure1-分群/data/Figure1_result04_fly_seurat.rds")
saveRDS(mos_seurat, file = "/data/home/caojt/SIBE_2/final_verified/Figure1-分群/data/Figure1_result05_mos_seurat.rds")

outdir <- "/data/home/caojt/SIBE_2/final_verified/Figure1-分群/figure_numbered/"
merged<-fly_seurat
DefaultAssay(merged) <- "RNA"
# 关键：合并 layers
merged[["RNA"]] <- JoinLayers(merged[["RNA"]])
merged <- NormalizeData(merged)
merged <- SetIdent(merged, value = "celltype_major")
markers <- FindAllMarkers(
  merged,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)
write.table(markers,
            '/data/home/caojt/SIBE_2/final_verified/Figure1-分群/data/Figure1_result06_fly.markers.csv',
            quote = F,
            sep = ",",
            row.names = F)
###载入标签
markers_dotplot <- list(
  Cholinergic = c("ChAT", "VAChT"),
  Clock = c("tim", "Dh44", "Per"),
  fru = c("fru","FKH"),
  GABAergic = c("Gad1", "VGAT"),
  Glia = c( "Eaat1", "axo", "Gs2"),
  Glutamatergic = c("VGlut"),
  Kenyon = c("crb", "CG32204", "Pka-C1"),
  Monoaminergic = c("Vmat", "ple", "DAT"),
  Neuropeptidergic = c( "FMRFa","CCHa2", "Tk"),
  OPN = c("SiaT", "otp", "acj6"),
  Poxn = c("Poxn", "CG14687", "pde6")
)
major_markers_core <- markers_dotplot
major_markers_core <- lapply(major_markers_core, toupper)

####基因顺序：按 list 定义顺序去重
feat_vec <- unique(unlist(major_markers_core, use.names = FALSE))

library(RColorBrewer)

####细胞类型：按首字母排序并设为 factor
sorted_celltypes <- sort(unique(as.character(merged$celltype_major)))

merged$celltype_major <- factor(
  merged$celltype_major,
  levels = sorted_celltypes
)

Idents(merged) <- "celltype_major"

p_dot <- DotPlot(
  merged,
  features = feat_vec,
  group.by = "celltype_major",
  col.min = -3
) +
  RotatedAxis() +
  scale_x_discrete("", limits = feat_vec) +
  scale_y_discrete("", limits = rev(levels(merged$celltype_major))) +
  scale_size_continuous(range = c(2, 8)) +
  scale_color_gradientn(
    colors = rev(brewer.pal(n = 11, name = "RdYlBu")),
    values = scales::rescale(c(0, 0.1,0.2, 0.4, 0.6, 0.8,0.9, 1)),  # 深色区间拉宽
    name = "Average Expression"
  )
#dev.new()
print(p_dot)
dev.new()
####保存图片
ggsave(
  filename = file.path(outdir, "Figure1_Fig05_dotplot_fly.pdf"),
  plot = p_dot,
  width = 10,
  height = 5,
  units = "in",
  dpi = 300
)


######mos
merged<-mos_seurat
DefaultAssay(merged) <- "RNA"
# 关键：合并 layers
merged[["RNA"]] <- JoinLayers(merged[["RNA"]])
merged <- NormalizeData(merged)
merged <- SetIdent(merged, value = "celltype_major")
markers <- FindAllMarkers(
  merged,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)
write.table(markers,
            '/data/home/caojt/SIBE_2/final_verified/Figure1-分群/data/Figure1_result03_mosmarkers.csv',
            quote = F,
            sep = ",",
            row.names = F)
###载入标签
markers_dotplot <- list(
  Cholinergic = c("ChAT", "VAChT","CG31221"),
  Clock = c("PDF", "cry","CYP305A1"),
  GABAergic = c( "VGAT","Gad1","CG14989"),
  Glia = c( "repo", "EAAT1","AAEL021576"),
  Glutamatergic = c("VGlut"),
  Kenyon = c("CG32204","Pka-C1","AAEL013959"),
  Mechanosensory = c("AAEL025342","AAEL002192","AAEL025041"),
  Monoaminergic = c( "ple", "DAT","TBH"),
  Neuropeptidergic = c("AAEL006644","TUP"),
  Poxn = c("Poxn", "CG14687", "pde6")
)
major_markers_core <- markers_dotplot
major_markers_core <- lapply(major_markers_core, toupper)

####基因顺序：按 list 定义顺序去重
feat_vec <- unique(unlist(major_markers_core, use.names = FALSE))

library(RColorBrewer)

####细胞类型：按首字母排序并设为 factor
sorted_celltypes <- sort(unique(as.character(merged$celltype_major)))

merged$celltype_major <- factor(
  merged$celltype_major,
  levels = sorted_celltypes
)

Idents(merged) <- "celltype_major"

p_dot <- DotPlot(
  merged,
  features = feat_vec,
  group.by = "celltype_major",
  col.min = -3
) +
  RotatedAxis() +
  scale_x_discrete("", limits = feat_vec) +
  scale_y_discrete("", limits = rev(levels(merged$celltype_major))) +
  scale_size_continuous(range = c(2, 8)) +
  scale_color_gradientn(
    colors = rev(brewer.pal(n = 11, name = "RdYlBu")),
    values = scales::rescale(c(0, 0.1,0.2, 0.4, 0.6, 0.8,0.9, 1)),  # 深色区间拉宽
    name = "Average Expression"
  )
#dev.new()
print(p_dot)
dev.new()
####保存图片
ggsave(
  filename = file.path(outdir, "Figure1_Fig06_dotplot_mosquito.pdf"),
  plot = p_dot,
  width = 10,
  height = 5,
  units = "in",
  dpi = 300
)



####============== Cell number 图  ===================
####cell type参考下列
merged<-readRDS("/data/home/caojt/SIBE_2/final_verified/Figure1-分群/data/Figure1_result01_integrate.nf2000_dims40_filtered.rds")
type_colors=c(
    "Cholinergic"        = "#A8D5BA",  # 柔和薄荷绿
    "Kenyon"             = "#9CC3E0",  # 灰蓝
    "Glutamatergic"      = "#F5D6B8",  # 浅杏色
    "Monoaminergic"      = "#E8A6A0",  # 灰粉
    "Mechanosensory"     = "#7FB88A",  # 中绿
    "GABAergic"          = "#F2C66D",  # 柔黄
    "Clock"              = "#D99B5C",  # 焦糖橙
    "Glia"               = "#A9CFA3",  # 灰绿
    "Poxn"               = "#EFE3A8",  # 浅黄
    "Neuropeptidergic"   = "#C9BCDD",  # 灰紫
    "OPN"                = "#B7C9A8",  # 橄榄灰绿
    "fru"                = "#B5A6D4"   # 灰紫（比 Mechanosensory 深一点）
  )



metadata <- merged@meta.data
p <- as.data.frame.table(table(metadata$celltype_major)) |>
  dplyr::mutate(Var1 = forcats::fct_reorder(Var1, Freq, .desc = TRUE)) |>
  ggplot(aes(x = Freq, y = Var1, fill = Var1)) +
  geom_bar(stat = "identity", width = 0.8, show.legend = FALSE) +
  scale_y_discrete(limits = rev) +   # rev 反转y轴，让最大的在顶上
  theme(axis.title.y = element_blank()) +
  scale_fill_manual(values = type_colors) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Cell number")
p
table(merged$celltype_major)
# T cells          Plasma cells           Neutrophils  Natural killer cells           Macrophages       Dendritic cells 
# 13588                  3149                  1937                  1513                  2461                  1202 
# Monocytes               B cells Innate lymphoid cells                   pDC 
# 1812                  1082                   499                    60 
ggsave(
  file.path(outdir, "Figure1_Fig07_cell_number.pdf"),
  plot = p,
  height = 3.75,
  width = 3.5
)



####============== 组别用细胞类型填充  ===================
seurat <- merged
outdir <- "/data/home/caojt/SIBE_2/final_verified/Figure1-分群/figure_numbered/"

#### 各疾病细胞比例计算
# 查看整体每个细胞类型的数量
table(Idents(seurat))
# 计算整体每个细胞类型所占百分比
prop.table(table(Idents(seurat))) * 100

# 查看各个分组每个细胞类型数量
table(Idents(seurat), seurat$Species)
# 计算各个分组每个细胞类型所占百分比
prop.table(table(Idents(seurat), seurat$Species), margin = 2) * 100
#### 可视化 
meta <- seurat@meta.data


p2 <- ggplot(data = meta, 
             aes(x = factor(Species, levels=c("Mosquito",
                                              "Drosophila")),
                 fill = celltype_major)) +
  geom_bar(position = "fill",
           width = 0.7,
           size = 0.3,
           color = "black")  +
  labs(title = "", x = "", y = "Precentage of cells(%)") +
  scale_fill_manual(values = type_colors) +
  theme(
    legend.position = "right",#"right","left","top"
    legend.text = element_text(size = 10),
    legend.title = element_blank(),
    legend.background = element_blank(),
    plot.margin = margin(4, 4, 5, 0, "mm"),
    axis.title.x = element_text(size = 9),
    axis.line.x = element_line(size = 0.5),
    axis.ticks.x = element_line(size = 0.5, colour = "black"),
    axis.ticks.length = unit(.5, "lines"),
    axis.ticks.y = element_blank(),
    axis.text = element_text(size = 10, colour = "black"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    plot.title = element_text(hjust = 0.5, size = 9),
    strip.background = element_rect(color = "white", fill = "white"),
    strip.text.y = element_text(size = 9)
  ) +
  scale_y_continuous(expand = c(0, 0)) +
  theme(panel.border = element_rect(fill=NA,color="black", size=0.5, linetype="solid"))



p2

ggsave(
  file.path(outdir, "Figure1_Fig08_ratio_by_species.pdf"),
  plot = p2,
  height = 5.5,
  width = 6.25
)

######各物种填充细胞类型----
seurat <- merged
# 查看整体每个细胞类型的数量
table(Idents(seurat))
# 计算整体每个细胞类型所占百分比
prop.table(table(Idents(seurat))) * 100

# 查看各个分组每个细胞类型数量
table(Idents(seurat), seurat$Species)
# 计算各个分组每个细胞类型所占百分比
prop.table(table(Idents(seurat), seurat$Species), margin = 2) * 100
#### 可视化 
meta <- seurat@meta.data
allcolour<-c("#9CC3E0","#E8A6A0")
meta2 <- subset(meta, meta$celltype_major == c( "Cholinergic",
                                                "Clock" ,
                                                "fru",
                                                "GABAergic",
                                                "Glia",
                                                "Glutamatergic" ,
                                                "Kenyon",
                                                "Mechanosensory",
                                                "Monoaminergic",
                                                "Neuropeptidergic",
                                                "OPN",
                                                "Poxn"))
p <- ggplot(data = meta, aes(x = celltype_major, fill = Species)) +
  geom_bar(position = "fill",
           width = 0.7,
           size = 0.3,
           color = "black") +
  labs(title = "Disease", x = "", y = "Fraction of Cell") +
  theme(
    legend.position = "right",                    # 图例放在右边
    legend.text = element_text(size = 8),
    legend.title = element_blank(),
    legend.background = element_blank(),
    axis.title.x = element_text(size = 8),
    axis.line.x = element_line(size = 0.5),
    axis.ticks.x = element_line(size = 0.5, colour = "black"),
    axis.ticks.length = unit(.5, "lines"),
    axis.ticks.y = element_blank(),
    axis.text = element_text(size = 8, colour = "black"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    plot.title = element_text(hjust = 0.5, size = 8),
    strip.background = element_rect(color = "white", fill = "white"),
    strip.text.y = element_text(size = 8)
  ) +
  scale_y_continuous(expand = c(0, 0)) +
  scale_fill_manual(values = allcolour) +
  theme(panel.border = element_rect(fill=NA, color="black", size=0.5, linetype="solid")) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)) +
  guides(fill = guide_legend(ncol = 1))           # 图例竖着排，一列

ggsave(
  file.path(outdir, "Figure1_Fig09_ratio_group2.pdf"),
  plot = p,
  height = 6,
  width = 4.5
)

######单独比例图-----------
library(Seurat)
library(ggplot2)
library(dplyr)

# 请根据你的实际 meta.data 列名修改下面两个变量
group_col <- "Species"      # 组别列名，取值应为 "A" 和 "B"
celltype_col <- "celltype_major" # 细胞类型列名

meta <- merged@meta.data

# 统计每个组别内各细胞类型的数量和比例
library(dplyr)

library(dplyr)
library(ggplot2)

df <- meta %>%
  dplyr::select(group = all_of(group_col), celltype = all_of(celltype_col)) %>%
  filter(group %in% c("Mosquito", "Drosophila")) %>%
  group_by(group, celltype) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(group) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup()

# 颜色可以用英文名、十六进制，或 RColorBrewer / ggsci 调色板
my_colors <- c(
    "Cholinergic"        = "#A8D5BA",  # 柔和薄荷绿
    "Kenyon"             = "#9CC3E0",  # 灰蓝
    "Glutamatergic"      = "#F5D6B8",  # 浅杏色
    "Monoaminergic"      = "#E8A6A0",  # 灰粉
    "Mechanosensory"   = "#7FB88A",  # 中绿
    "GABAergic"          = "#F2C66D",  # 柔黄
    "Clock"              = "#D99B5C",  # 焦糖橙
    "Glia"               = "#A9CFA3",  # 灰绿
    "Poxn"               = "#EFE3A8",  # 浅黄
    "Neuropeptidergic"     = "#C9BCDD",  # 灰紫
    "OPN"                = "#B7C9A8",  # 橄榄灰绿
    "fru"                = "#B5A6D4"   # 灰紫（比 Mechanosensory 深一点）
  )


p1 <- ggplot(df, aes(x = group, y = prop, fill = celltype)) +
  geom_col(width = 0.7) +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_manual(values = my_colors) +     # ← 指定颜色
  labs(x = "Group", y = "Proportion", fill = "Cell type") +
  theme_bw() +
  theme(panel.grid = element_blank())

p2 <- ggplot(df, aes(x = celltype, y = prop, fill = celltype)) +
  geom_col(width = 0.7) +
  facet_wrap(~ group, nrow = 1) +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_manual(values = my_colors) +     # ← 指定颜色
  labs(x = "Cell type", y = "Proportion") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank(),
        legend.position = "none")

print(p1)
print(p2)

ggsave(file.path(outdir, "Figure1_Fig10_prop_barplot.pdf"), p1, width = 6, height = 5)
ggsave(file.path(outdir, "Figure1_Fig11_prop_facet.pdf"), p2, width = 10, height = 5)

#######比例桑基图------
table(Idents(seurat))
# 计算整体每个细胞类型所占百分比
prop.table(table(Idents(seurat))) * 100

# 查看各个分组每个细胞类型数量
table(Idents(seurat), seurat$Species)
# 计算各个分组每个细胞类型所占百分比
prop.table(table(Idents(seurat), seurat$Species), margin = 2) * 100
#### 可视化 
meta <- seurat@meta.data

library(ggplot2)
library(gtools)
library(ggalluvial)
df$celltype = factor(df$celltype, levels = unique(df$celltype))
df$group = factor(df$group, levels = mixedsort(unique(df$group)))
p <- ggplot(as.data.frame(df), 
            aes(x = group, y = prop, 
                fill = celltype, stratum = celltype, alluvium = celltype)) + 
  geom_flow(width = 0.5, alpha = 0.3, 
            knot.pos=0, color = 'white') +  
  geom_col(width = 0.5, color = 'white') +  
  scale_y_continuous(expand = c(0, 0)) +   
  scale_fill_manual(values = c("Cholinergic"        = "#A8D5BA",  # 柔和薄荷绿
                               "Kenyon"             = "#9CC3E0",  # 灰蓝
                               "Glutamatergic"      = "#F5D6B8",  # 浅杏色
                               "Monoaminergic"      = "#E8A6A0",  # 灰粉
                               "Mechanosensory"   = "#7FB88A",  # 中绿
                               "GABAergic"          = "#F2C66D",  # 柔黄
                               "Clock"              = "#D99B5C",  # 焦糖橙
                               "Glia"               = "#A9CFA3",  # 灰绿
                               "Poxn"               = "#EFE3A8",  # 浅黄
                               "Neuropeptidergic"     = "#C9BCDD",  # 灰紫
                               "OPN"                = "#B7C9A8",  # 橄榄灰绿
                               "fru"                = "#B5A6D4"  )) +  
  xlab("") + ylab("Cell proportion") +  
  theme_classic() +  
  theme(axis.text.x = element_text(angle = 75, hjust = 1, size = 20, face='bold'),    
        axis.text.y = element_text(size = 20, face='bold'),    
        axis.title.y = element_text(size = 24, face='bold'),  
        legend.text=element_text(size=20),    
        legend.title=element_text(size=24))

ggsave(file.path(outdir, "Figure1_Fig12_sankey.pdf"), p, width = 10, height = 8)

#######密度图-----
sub_seurat_obj <- merged
DefaultAssay(sub_seurat_obj) <- 'RNA'
#BiocManager::install("Nebulosa")
library(Nebulosa)
p1 <- plot_density(sub_seurat_obj, "VGLUT",pal = "magma",
                   reduction = "umap")#Olfm1,Macf1,Mdk
outdir<-"/data/home/caojt/SIBE_2/final_verified/Figure1-分群/figure_numbered/"
ggsave(file.path(outdir,'Figure1_Fig13_VGLUT_plot_density.pdf'),
       p1,
       height=3,
       width=4.1)



#####VACHT
p1 <- plot_density(sub_seurat_obj, "VACHT",pal = "magma",
                   reduction = "umap")
ggsave(file.path(outdir,'Figure1_Fig13_VACHT_plot_density.pdf'),
       p1,
       height=3,
       width=4.1)


