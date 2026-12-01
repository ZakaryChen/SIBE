#################rawdata处理----
setwd("~/SIBE_2/data-final/rawdata/mos/")
list.files()
library(Seurat)
library(ggplot2)
##  读取表达矩阵与 metadata
counts <- ReadMtx(
  mtx = "matrix.mtx.gz",
  cells = "barcodes.tsv.gz",
  features = "features.tsv.gz"
)

meta.data <- read.delim(
  "meta.tsv",
  header = TRUE,
  row.names = 1,
  check.names = FALSE
)

## 保证 metadata 与表达矩阵顺序一致
meta.data <- meta.data[colnames(counts), , drop = FALSE]

## 创建 Seurat 对象
sce <- CreateSeuratObject(
  counts = counts,
  meta.data = meta.data,
  project = "Aedes_aegypti"
)


## 读取 UMAP / tSNE 
umap <- read.delim(
  "UMAP.coords.tsv.gz",
  header = FALSE,
  row.names = 1,
  check.names = FALSE
)

tsne <- read.delim(
  "tSNE.coords.tsv.gz",
  header = FALSE,
  row.names = 1,
  check.names = FALSE
)

colnames(umap) <- c("UMAP_1", "UMAP_2")
colnames(tsne) <- c("tSNE_1", "tSNE_2")


umap <- umap[colnames(sce), , drop = FALSE]
tsne <- tsne[colnames(sce), , drop = FALSE]

stopifnot(
  identical(rownames(umap), colnames(sce)),
  identical(rownames(tsne), colnames(sce))
)


## 添加降维结果##
sce[["umap"]] <- CreateDimReducObject(
  embeddings = as.matrix(umap),
  key = "UMAP_",
  assay = DefaultAssay(sce)
)

sce[["tsne"]] <- CreateDimReducObject(
  embeddings = as.matrix(tsne),
  key = "tSNE_",
  assay = DefaultAssay(sce)
)


sce
dim(sce)
dim(sce@meta.data)
Reductions(sce)

saveRDS(sce,"Aedes_aegypti_mosquito.rds")

table(sce@meta.data[["annotation"]])
#以下比较重要
# annotation
# sample
# sex
# predicted_doublet
# mito_frac
# nFeature_RNA
# nCount_RNA

##########fly

setwd("~/SIBE_2/data-final/rawdata/fly/")
list.files()
list.files("brain", recursive = TRUE)
library(Seurat)
final_obj <- readRDS("/data/home/shimw/SIBE_2/copy/Drosophila_fly/TrioBrain.integrated_slim_labeled_final.rds")
table(final_obj@active.ident)
DefaultAssay(final_obj) <- "RNA"

####

Final_idents <- as.character(unique(Idents(final_obj)))
exclude <- c(Final_idents[grep('Unanno', Final_idents)], 0:100)

Anno_idents <- setdiff(Final_idents,exclude)

TrioBrain.integrated_slim_labeled_final_anno_only <- subset(final_obj, idents = Anno_idents)

####
DimPlot(TrioBrain.integrated_slim_labeled_final_anno_only, label=T, reduction='tsne') + NoAxes() + NoLegend()

Dmel_obj <- subset(TrioBrain.integrated_slim_labeled_final_anno_only, subset = grepl("^Dmel_", orig.ident))

table(Dmel_obj@meta.data[["orig.ident"]])

saveRDS(Dmel_obj, file = "Comparative_fly.rds")




########映射-----
library(Seurat)
library(Matrix)
library(dplyr)
library(tibble)
library(ggplot2)
library(UpSetR)

options(future.globals.maxSize = 50000 * 1024^2)  # 50GB
set.seed(123)
setwd("~/SIBE_2/data-final/process/")

# 1. 读入数据
fly_file      <- "~/SIBE_2/data-final/rawdata/fly/Comparative_fly.rds"
mosquito_file <- "~/SIBE_2/data-final/rawdata/mos/Aedes_aegypti_mosquito.rds"
ortholog_file <- "~/SIBE_2/data-final/rawdata/mart_export_mq.txt"

data_fly      <- readRDS(fly_file)
data_mosquito <- readRDS(mosquito_file)


# 2. 读入 ortholog 表
ortho <- read.table(ortholog_file,
                    sep = "\t",
                    header = TRUE,
                    stringsAsFactors = FALSE,
                    quote = "",
                    check.names = FALSE)


colnames(ortho) <- c("mosquito_gene_id", "mosquito_gene_name",
                     "fly_gene_id", "fly_gene_name",
                     "homology_type")

# 只保留 1:1 直系同源
ortho_1to1 <- ortho[ortho$homology_type == "ortholog_one2one", ]
ortho_1to1 <- ortho_1to1[ortho_1to1$fly_gene_name != "", ]
ortho_1to1$fly_gene_name <- toupper(ortho_1to1$fly_gene_name)


# 3. 蚊子基因名映射到果蝇基因名
genes_mosquito <- rownames(data_mosquito)
names(genes_mosquito) <- genes_mosquito

ortho_mosquito <- ortho_1to1[ortho_1to1$mosquito_gene_id %in% as.character(genes_mosquito), ]
dim(ortho_mosquito)

rownames(ortho_mosquito) <- ortho_mosquito$mosquito_gene_id
genes_mosquito[rownames(ortho_mosquito)] <- ortho_mosquito$fly_gene_name

# 处理重复基因名
dup_mosquito <- unique(as.character(genes_mosquito[duplicated(genes_mosquito)]))
genes_mosquito[genes_mosquito %in% dup_mosquito] <-
  names(genes_mosquito[genes_mosquito %in% dup_mosquito])

sum(duplicated(genes_mosquito))



# 4. 蚊子 meta 精简 + 注释映射 + 剔除 Doublets + 重建对象

meta_mosquito <- data_mosquito@meta.data
meta_mosquito$Species <- "Mosquito"

# --- 4.1 精确映射表（一一对应）
mosquito_annotation_map <- c(
  # Kenyon cells
  "Neuron, Kenyon cells"                        = "Kenyon",
  "Neuron, Kenyon cells, GPRCAL1"               = "Kenyon",
  "Neuron, Kenyon cells, mamo"                  = "Kenyon",
  "Neuron, Kenyon cells, GPRCAL1, Imp1"         = "Kenyon",
  # 胆碱能
  "Neuron, ChAT, unspecified"                   = "Cholinergic",
  "Neuron, ChAT, Gad1, unspecified"             = "Cholinergic",
  # 谷氨酸能
  "Neuron, VGlut, unspecified"                  = "Glutamatergic",
  "Neuron, VGlut, Gad1, coe3"                   = "Glutamatergic",
  # GABA 能
  "Neuron, Gad1, unspecified"                   = "GABAergic",
  # 单胺能
  "Neuron, Tbh, Tdc2"                           = "Monoaminergic",
  "Neuron, Tbh, sNPF"                           = "Monoaminergic",
  "Neuron, Tbh, bsh"                            = "Monoaminergic",
  "Neuron, Tbh"                                 = "Monoaminergic",
  "Neuron, Tbh, sNPF, bsh"                      = "Monoaminergic",
  "Neuron, Tbh, bsh, AAEL011837"                = "Monoaminergic",
  "Neuron, dopamine"                            = "Monoaminergic",
  "Neuron, SerT, SVP, Oaz, coe3"                = "Monoaminergic",
  "Neuron, SerT, AAEL009541, GPRNNA9, GPRNPR3"  = "Monoaminergic",
  # 神经肽能
  "Neuron, sNPF"                                = "Neuropeptidergic",
  "Neuron, sNPF, AAEL019432"                    = "Neuropeptidergic",
  "Neuron, sNPF, Dll"                           = "Neuropeptidergic",
  "Neuron, sNPF, DIP-iota"                      = "Neuropeptidergic",
  "Neuron, sNPF, AAEL006069"                    = "Neuropeptidergic",
  "Neuron, sNPF, SVP, DIP-iota"                 = "Neuropeptidergic",
  "Neuron, sNPF, SVP, Dll"                      = "Neuropeptidergic",
  "Neuron, sNPF, GPRNNA9, GPRNPR3"              = "Neuropeptidergic",
  "Neuron, Tk, Shaw"                            = "Neuropeptidergic",
  "Neuron, Tk, sNPF"                            = "Neuropeptidergic",
  "Neuron, Tk, Shaw, sNPF"                      = "Neuropeptidergic",
  "Neuron, Tk, DIP-beta, GPRNNA9, SVP"          = "Neuropeptidergic",
  "Neuron, Dh31"                                = "Neuropeptidergic",
  "Neuron, CCHa1"                               = "Neuropeptidergic",
  "Neuron, CCHa1, AAEL023100"                   = "Neuropeptidergic",
  "Neuron, DIP-beta, RYa"                       = "Neuropeptidergic",
  "Neuron, DIP-beta, RYa, bsh"                  = "Neuropeptidergic",
  "Neuron, RYa, bsh"                            = "Neuropeptidergic",
  "Neuron, DIP-beta"                    = "Neuropeptidergic",
  "Neuron, DIP-theta"                   = "Neuropeptidergic",
  "Neuron, DIP-theta, dmrt99B"          = "Neuropeptidergic",
  "Neuron, DIP-beta, GPRNNA9"           = "Neuropeptidergic",
  "Neuron, GPRDMS, Dh31, GPRNNA9"       = "Neuropeptidergic",
  "Neuron, GPRALS3, sNPF"               = "Neuropeptidergic",
  "Neuron, Nlg2, acj6, sNPF, pros"      = "Neuropeptidergic",
  
  # Poxn
  "Neuron, Poxn"                                = "Poxn",
  # Clock
  "Neuron, Clock cells"                         = "Clock",
  # 机械感受
  "Neuron, mechanosensory"                      = "Mechanosensory",
  # 胶质
  "Glia, Eaat, Ptr"                             = "Glia",
  "Glia, SVP"                                   = "Glia",
  "Glia, AdoR"                                  = "Glia",
  "Glia, AdoR, AAEL026837"                      = "Glia",
  "Glia, AAEL011275"                            = "Glia",
  # 疑似双细胞
  "Likely doublets, repo, Syt1"                 = "Doublets"
)

# --- 4.2 一一对应匹配（一次完成）
anno_vec_mosquito <- trimws(as.character(meta_mosquito$annotation))
idx_mosquito      <- match(anno_vec_mosquito, names(mosquito_annotation_map))

meta_mosquito$mos_annotation_major <- ifelse(
  is.na(idx_mosquito),
  "Unannotated",
  unname(mosquito_annotation_map[idx_mosquito])
)

# --- 4.3 检查 
table(meta_mosquito$mos_annotation_major, useNA = "ifany")

# --- 4.4 剔除 Doublets 细胞
cells_drop <- rownames(meta_mosquito)[
  meta_mosquito$mos_annotation_major == "Doublets"
]
cat("将剔除的 Doublets 细胞数:", length(cells_drop), "\n")

meta_mosquito <- meta_mosquito[
  !rownames(meta_mosquito) %in% cells_drop, , drop = FALSE
]

cells_keep_mosquito <- rownames(meta_mosquito)

# --- 4.5 检查映射结果
cat("原始类别数:", length(unique(anno_vec_mosquito)), "\n")
cat("映射后类别数:", length(unique(meta_mosquito$mos_annotation_major)), "\n\n")
table(meta_mosquito$mos_annotation_major, useNA = "ifany")

# --- 4.6 精简 meta
keep_mosquito <- c(
  "orig.ident", "nCount_RNA", "nFeature_RNA", "Species", "annotation",
  "mos_annotation_major"
)
meta_mosquito <- meta_mosquito[, keep_mosquito, drop = FALSE]

colnames(meta_mosquito) <- c(
  "orig.ident", "nCount_RNA", "nFeature_RNA", "Species", "mosquito_annotation",
  "mosquito_major_annotation"
)

# --- 4.7 重建蚊子对象（counts 同步子集)
count_mosquito <- LayerData(data_mosquito, assay = "RNA", layer = "counts")
count_mosquito <- count_mosquito[, cells_keep_mosquito]
rownames(count_mosquito) <- as.character(genes_mosquito)

seudt_mosquito <- CreateSeuratObject(counts = count_mosquito,
                                     project = "Mosquito",
                                     meta.data = meta_mosquito)

head(seudt_mosquito@meta.data)
colnames(seudt_mosquito@meta.data)


# 果蝇 meta 精简 + 注释映射 + 重建对象
count_fly <- LayerData(data_fly, assay = "RNA", layer = "counts")

genes_fly <- toupper(rownames(count_fly))
dup_fly <- unique(genes_fly[duplicated(genes_fly)])
genes_fly[genes_fly %in% dup_fly] <- rownames(count_fly)[genes_fly %in% dup_fly]
rownames(count_fly) <- genes_fly


# 6. 果蝇 meta 精简 + 注释映射 + 重建对象
meta_fly <- data_fly@meta.data


data_fly$annotation <- sub("_[0-9]+$", "", data_fly@active.ident)
unique(data_fly$annotation)
# [1] "Glu"             "γ-KC"            "Ach"             "αβ-KC"           "GABA"            "CTX"            
# [7] "OPN"             "DOP"             "ENS"             "DOP/SER"         "fru"             "sNPF"           
# [13] "CCHa2"           "Mip"             "Dh31"            "Poxn"            "OCTY"            "Tk"             
# [19] "AST"             "PRN"             "sNPF_CCHa2_AstC" "Clock"           "α'β'-KC"         "Tbh"            
# [25] "NPF_Dh31"        "NPF_AstA"        "SUB"             "RYa"             "SER"             "AstC_FMRFa"     
# [31] "TY"              "Tk_Mip_RYa"      "FMRFa_Dh44"      "MS"              "Tk_sNPF"         "sNPF_Dh44"      
# [37] "FMRFa"  
data_fly@active.ident <- as.factor(data_fly@meta.data[["orig.ident"]])
unique(data_fly@active.ident)
meta_fly <- data_fly@meta.data

# --- 6.2 果蝇注释映射表
fly_annotation_map <- c(
  CTX = "Glia", ENS = "Glia", PRN = "Glia", AST = "Glia", SUB = "Glia",
  
  `γ-KC` = "Kenyon", `αβ-KC` = "Kenyon", `α'β'-KC` = "Kenyon",
  
  DOP = "Monoaminergic", SER = "Monoaminergic", `DOP/SER` = "Monoaminergic",
  OCTY = "Monoaminergic", Tbh = "Monoaminergic", TY = "Monoaminergic",
  
  Clock = "Clock",
  OPN = "OPN",
  Poxn = "Poxn",
  fru = "fru",
  
  sNPF = "Neuropeptidergic",
  CCHa2 = "Neuropeptidergic",
  Mip = "Neuropeptidergic",
  Dh31 = "Neuropeptidergic",
  Tk = "Neuropeptidergic",
  sNPF_CCHa2_AstC = "Neuropeptidergic",
  NPF_Dh31 = "Neuropeptidergic",
  NPF_AstA = "Neuropeptidergic",
  RYa = "Neuropeptidergic",
  AstC_FMRFa = "Neuropeptidergic",
  Tk_Mip_RYa = "Neuropeptidergic",
  FMRFa_Dh44 = "Neuropeptidergic",
  MS = "Neuropeptidergic",
  Tk_sNPF = "Neuropeptidergic",
  sNPF_Dh44 = "Neuropeptidergic",
  FMRFa = "Neuropeptidergic",
  
  Ach = "Cholinergic",
  Glu = "Glutamatergic",
  GABA = "GABAergic"
)

unique(meta_fly$annotation)
meta_fly$Species <- "Drosophila"

# --- 6.3 映射
anno_vec_fly <- trimws(as.character(meta_fly$annotation))
idx_fly <- match(anno_vec_fly, names(fly_annotation_map))
meta_fly$fly_annotation_major <- unname(fly_annotation_map[idx_fly])

meta_fly$fly_annotation_major[is.na(meta_fly$fly_annotation_major)] <- "Unannotated"

table(meta_fly$fly_annotation_major, useNA = "ifany")

# --- 6.4 精简 meta
keep_fly <- c(
  "orig.ident", "nCount_RNA", "nFeature_RNA", "Species","annotation",
  "fly_annotation_major")

meta_fly <- meta_fly[, keep_fly, drop = FALSE]

colnames(meta_fly) <- c(
  "orig.ident", "nCount_RNA", "nFeature_RNA", "Species","fly_annotation",
  "fly_major_annotation")

# --- 6.5 重建果蝇对象
seudt_fly <- CreateSeuratObject(counts = count_fly,
                                project = "Drosophila",
                                meta.data = meta_fly)

head(seudt_fly@meta.data)
colnames(seudt_fly@meta.data)


saveRDS(seudt_fly,"/data/home/caojt/SIBE_2/data-final/process/seudt_fly.rds")
saveRDS(seudt_mosquito,"/data/home/caojt/SIBE_2/data-final/process/seudt_mosquito.rds")


# 7. 拆分、标准化、HVG
unique(seudt_mosquito$orig.ident)
unique(seudt_fly$orig.ident)

mosquito_list <- SplitObject(seudt_mosquito, split.by = "orig.ident")
mosquito_list <- lapply(mosquito_list, function(x) {
  x <- NormalizeData(x, verbose = FALSE)
  x <- FindVariableFeatures(x, selection.method = "vst",
                            nfeatures = 2000, verbose = FALSE)
  x
})

fly_list <- SplitObject(seudt_fly, split.by = "orig.ident")
fly_list <- lapply(fly_list, function(x) {
  x <- NormalizeData(x, verbose = FALSE)
  x <- FindVariableFeatures(x, selection.method = "vst",
                            nfeatures = 2000, verbose = FALSE)
  x
})

# 整合前检查
genes_mosquito_final <- rownames(seudt_mosquito)
genes_fly_final      <- rownames(seudt_fly)

cat("Mosquito genes:", length(genes_mosquito_final), "\n")
cat("Drosophila genes:", length(genes_fly_final), "\n")
cat("Common genes:", length(intersect(genes_mosquito_final, genes_fly_final)), "\n")

saveRDS(seudt_mosquito, file = "mosquito_converted.rds")
saveRDS(seudt_fly,      file = "Drosophila_fly_converted.rds")


############################整合---------------
library(Seurat)
library(Matrix)
library(dplyr)
library(tibble)
library(ggplot2)
library(UpSetR)

setwd("~/SIBE_2/data-final/process/")
options(future.globals.maxSize = 50 * 1024^3)  # 50 GiB

seudt_fly      <- readRDS("~/SIBE_2/data-final/process/seudt_fly.rds")
seudt_mosquito <- readRDS("~/SIBE_2/data-final/process/seudt_mosquito.rds")


# 颜色表
color_ct <- c(
  "Kenyon"           = "#4C72B0",
  "Cholinergic"      = "#2E5E6E",
  "Glutamatergic"    = "#5BA3A0",
  "GABAergic"        = "#7FB069",
  "Monoaminergic"    = "#E07A5F",
  "Neuropeptidergic" = "#E8A33D",
  "Clock"            = "#F2C14E",
  "OPN"              = "#C77DA8",
  "Poxn"             = "#9B6A9E",
  "fru"              = "#B5525C",
  "Glia"             = "#8C9E7A",
  "Other neurons"    = "#A0A0C0",
  "Mechanosensory"   = "#C0A080",
  "Unannotated"      = "#B0B0B0"
)


# 蚊子大类 -> 果蝇大类映射
mosquito2fly_major <- c(
  "Kenyon cells"          = "Kenyon",
  "Cholinergic neurons"   = "Cholinergic",
  "Glutamatergic neurons" = "Glutamatergic",
  "GABAergic neurons"     = "GABAergic",
  "Monoaminergic"         = "Monoaminergic",
  "Neuropeptidergic"      = "Neuropeptidergic",
  "Clock"                 = "Clock",
  "Glia"                  = "Glia",
  "Poxn"                  = "Poxn",
  "Other neurons"         = "Other neurons",
  "Mechanosensory"        = "Mechanosensory"
)


# 循环参数
seudt_mosquito<-readRDS("~/SIBE_2/data-final/process/seudt_mosquito.rds")
seudt_fly<-readRDS("~/SIBE_2/data-final/process/seudt_fly.rds")
setwd("~/SIBE_2/data-final/process/")

#######读取数据
nfeatures_vec <- c(2000)
dims_vec      <- c(40)
set.seed(666)
for (nf in nfeatures_vec) {
  for (nd in dims_vec) {
    
    tag <- paste0("nf", nf, "_dims", nd)
    message("===== Running: ", tag, " =====")
    
    # ---------- 1. 拆分、标准化、HVG
    mosquito_list <- SplitObject(seudt_mosquito, split.by = "orig.ident")
    mosquito_list <- lapply(mosquito_list, function(x) {
      x <- NormalizeData(x, verbose = FALSE)
      x <- FindVariableFeatures(x, selection.method = "vst",
                                nfeatures = nf, verbose = FALSE)
      x
    })
    
    fly_list <- SplitObject(seudt_fly, split.by = "orig.ident")
    fly_list <- lapply(fly_list, function(x) {
      x <- NormalizeData(x, verbose = FALSE)
      x <- FindVariableFeatures(x, selection.method = "vst",
                                nfeatures = nf, verbose = FALSE)
      x
    })
    
    # ---------- 2. 选整合特征
    all_list <- c(mosquito_list, fly_list)
    all_features <- SelectIntegrationFeatures(object.list = all_list,
                                              nfeatures = nf)
    write.table(all_features,
                paste0("integrateFeatures.", tag, ".txt"),
                sep = "\t", quote = FALSE, col.names = FALSE, row.names = FALSE)
    
    # ---------- 3. Scale + PCA
    all_list <- lapply(all_list, function(x) {
      x <- ScaleData(x, features = all_features, verbose = FALSE)
      x <- RunPCA(x, features = all_features, verbose = FALSE)
      x
    })
    
    # ---------- 4. RPCA 整合
    all_anchors <- FindIntegrationAnchors(object.list = all_list,
                                          anchor.features = all_features,
                                          reduction = "rpca",
                                          verbose = FALSE)
    
    all_combined <- IntegrateData(anchorset = all_anchors, verbose = FALSE)
    DefaultAssay(all_combined) <- "integrated"
    
    # ---------- 5. Scale + PCA + UMAP
    all_combined <- ScaleData(all_combined, verbose = FALSE)
    all_combined <- RunPCA(all_combined, npcs = max(dims_vec), verbose = FALSE)
    all_combined <- RunUMAP(all_combined, reduction = "pca", dims = 1:nd)
    all_combined <- RunTSNE(all_combined, reduction = "pca", dims = 1:nd)
    
    all_combined <- FindNeighbors(all_combined, reduction = "pca", dims = 1:nd)
    
    # ---------- 6. 合并注释
    # annotation：蚊子用 mosquito_annotation，果蝇用 fly_annotation
    all_combined$annotation <- ifelse(
      all_combined$Species == "Mosquito",
      as.character(all_combined$mosquito_annotation),
      as.character(all_combined$fly_annotation)
    )
    
    
    all_combined$major_annotation <- ifelse(
      all_combined$Species == "Mosquito",
      as.character(all_combined$mosquito_major_annotation),
      as.character(all_combined$fly_major_annotation)
    )
    
    all_combined$celltype_major=all_combined$major_annotation
    
    # all_combined@meta.data$celltype_major <- factor(
    #   all_combined@meta.data$celltype_major,
    #   levels = intersect(names(color_ct),
    #                      unique(all_combined@meta.data$celltype_major)),
    #   ordered = TRUE
    # )
    
    all_combined <- SetIdent(all_combined, value = "celltype_major")
    
    # ---------- 7. 保存 RDS
    saveRDS(all_combined, file = paste0("integrate.", tag, ".rds"))
    
    # ---------- 8. 清理内存
    rm(all_list, all_anchors, all_combined,
       mosquito_list, fly_list)
    gc()
  }
}



#########################################注释------------------
###nfeature=2000 dims=40
library(Seurat)
library(tidyverse)
library(patchwork)
library(ggplot2)
library(SeuratData)
library(dplyr) 
setwd("/data/home/caojt/SIBE_2/data-final/process/")

merged<-readRDS("~/SIBE_2/data-final/process/integrate.nf2000_dims40.rds")
my_colors <- c(
  "Kenyon"            = "#E41A1C",
  "Cholinergic"       = "#377EB8",
  "Glutamatergic"     = "#4DAF4A",
  "GABAergic"         = "#984EA3",
  "Monoaminergic"     = "#FF7F00",
  "Neuropeptidergic"  = "#FFFF33",
  "Clock"             = "#A65628",
  "OPN"               = "#F781BF",
  "Poxn"              = "#999999",
  "fru"               = "#66C2A5",
  "Glia"              = "#FC8D62",
  "Unannotated"       = "#8DA0CB",
  "Mechanosensory"    = "#E78AC3"
)

p1 <- DimPlot(
  merged,
  reduction = "umap",
  label = TRUE,
  pt.size = 0.005,
  group.by = "major_annotation"   # 明确指定按哪一列着色
) +
  scale_color_manual(values = my_colors)
p1
#merged<-all_combined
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
  Poxn=c("CG14687","Poxn","Pde6"),
  Unannotated =c("AAEL009541", "AAEL005633")
  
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
dev.new()
print(p_dot)

####保存图片
ggsave(
  filename = "DotPlot_celltype_major_sorted.pdf",
  plot = p_dot,
  width = 14,
  height = 6,
  units = "in",
  dpi = 300
)

saveRDS(merged,"~/SIBE_2/data-final/process/分群/integrate.nf2000_dims40.rds")


#####提取comon基因
all_combined <- readRDS("~/SIBE_2/data-final/process/分群/integrate.nf2000_dims40.rds")
all_combined[["RNA"]] <- JoinLayers(all_combined[["RNA"]])
# 取 counts（消除多 layer 警告）
rna_counts <- LayerData(all_combined, assay = "RNA", layer = "counts")
# 获取两个物种的细胞
mosquito_cells <- colnames(all_combined)[all_combined$Species == "Mosquito"]
fly_cells      <- colnames(all_combined)[all_combined$Species == "Drosophila"]
# 分别筛出在各自物种里有表达的基因
mosquito_genes <- rownames(rna_counts)[
  Matrix::rowSums(rna_counts[, mosquito_cells, drop = FALSE] > 0) > 0
]

fly_genes <- rownames(rna_counts)[
  Matrix::rowSums(rna_counts[, fly_cells, drop = FALSE] > 0) > 0
]

# 取两个物种均有表达的基因交集
genes_use <- intersect(mosquito_genes, fly_genes)

length(genes_use)
head(genes_use)

all_combined_common <- subset(
  all_combined,
  features = genes_use
)

# 检查结果
dim(all_combined_common)
length(rownames(all_combined_common[["RNA"]]))

# 保存
saveRDS(all_combined_common, file = "~/SIBE_2/data-final/process/分群/all_combined_common_genes.rds")

#########绘图代码：~/SIBE_2/final_verified/Figure1-分群/code/Figure1.R
###使用~/SIBE_2/data-final/process/分群/integrate.nf2000_dims40.rds绘制Figure1


