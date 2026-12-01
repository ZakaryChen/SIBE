setwd("~/SIBE_2/data-final/process/cellchat/")
select <- dplyr::select
library(devtools)
# install_github("FullStackGoogler/FlyPhoneDB2", force = TRUE)
library(FlyPhone)
library(dplyr)
library(Seurat)

# 查看已安装包的路径
pkg_path <- system.file(package = "FlyPhone")
pkg_path

# 查看包内数据库文件
list.files(
  file.path(pkg_path, "data"),
  recursive = TRUE,
  full.names = TRUE
)

# 查看包提供的数据集名称
data(package = "FlyPhone")
# Data sets in package ‘FlyPhone’:
#   
#   V1                                 FlyPhone Ligand-Receptor Pairs Version 1 - 2021
# V2A                                FlyPhone Ligand-Receptor Pairs Version 2.5 - 2025
# V2H                                FlyPhone Ligand-Receptor Pairs Version 2.5 - 2025
# V2HM                               FlyPhone Ligand-Receptor Pairs Version 2.5 - 2025
# example_seurat_obj                 Sample data: example_seurat_obj
# pathway_components_v1              Pathway Core Components Version 1 - 2021
# pathway_components_v2              Pathway Core Components Version 2.5 - 2025

# 1. 加载数据库
data("V2A", "V2H", "V2HM", package = "FlyPhone")

# 2. 获取表达矩阵基因名
all_combined <- readRDS("~/SIBE_2/data-final/process/分群/all_combined_common_genes.rds")
library(Seurat)

all_combined <- readRDS("~/SIBE_2/data-final/process/分群/all_combined_common_genes.rds")
clusters_to_remove <- c( "Unannotated")
all_combined <- subset(all_combined, idents = setdiff(levels(all_combined), clusters_to_remove))
table(Idents(all_combined))
saveRDS(all_combined,'~/SIBE_2/data-final/process/cellchat/all_combined_filtered.rds')


DefaultAssay(all_combined) <- "RNA"
expr_genes <- toupper(rownames(all_combined))

# 3. 转换并筛选数据库
prepare_cellchat_db <- function(db, version) {
  db %>%
    mutate(
      ligand = toupper(trimws(Gene_secreted)),
      receptor = toupper(trimws(Gene_receptor)),
      pathway_name = ifelse(
        is.na(Pathway_receptor) |
          trimws(Pathway_receptor) == "" |
          tolower(trimws(Pathway_receptor)) == "other",
        "Other",
        Pathway_receptor
      ),
      interaction_name_2 = paste(ligand, receptor, sep = " - "),
      agonist = "",
      antagonist = "",
      co_A_receptor = "",
      co_I_receptor = "",
      evidence = ifelse(is.na(Source), "FlyPhoneDB2", Source),
      annotation = "FlyPhoneDB2",
      DB_version = version
    ) %>%
    filter(
      !is.na(ligand), ligand != "",
      !is.na(receptor), receptor != "",
      ligand %in% expr_genes,
      receptor %in% expr_genes
    ) %>%
    distinct(ligand, receptor, pathway_name, .keep_all = TRUE) %>%
    mutate(interaction_name = paste0(
      "FlyPhone_", version, "_", row_number()
    )) %>%
    select(
      interaction_name, pathway_name, ligand, receptor,
      agonist, antagonist, co_A_receptor, co_I_receptor,
      evidence, annotation, interaction_name_2, DB_version,
      Pair_ID, FBgn_secreted, FBgn_receptor, rank, Version,
      Source, Interaction, Ligand_annotation,
      Receptor_annotation, Pathway_receptor, More_information
    )
}

# 4. 分别转换并保存
db_list <- list(V2A = V2A, V2H = V2H, V2HM = V2HM)

for (nm in names(db_list)) {
  result <- prepare_cellchat_db(db_list[[nm]], nm)
  
  outfile <- if (nm == "V2A") {
    "interaction_input_CellChatDB.csv"
  } else {
    paste0("interaction_input_CellChatDB_", nm, ".csv")
  }
  
  write.csv(result, outfile, row.names = FALSE, na = "")
  cat(nm, ":", nrow(result), "interactions saved to", outfile, "\n")
}
# V2A : 279 interactions saved to interaction_input_CellChatDB.csv 
# V2H : 75 interactions saved to interaction_input_CellChatDB_V2H.csv 
# V2HM : 200 interactions saved to interaction_input_CellChatDB_V2HM.csv 


##geneInfo####
library(Seurat)
library(dplyr)

# 读取果蝇 Seurat 对象
# 根据实际 assay 和对象检查基因名
genes <- rownames(all_combined[["RNA"]])

# 检查基因名
length(genes)
head(genes, 20)
sum(duplicated(genes))

# 3. 去重、去除空值
genes <- unique(genes)
genes <- genes[!is.na(genes) & genes != ""]

# 4. 建立最小基因注释表
geneInfo <- data.frame(
  Symbol = unique(genes),
  stringsAsFactors = FALSE
)

rownames(geneInfo) <- geneInfo$Symbol

# 5. 检查
dim(geneInfo)
head(geneInfo)


########FLY-----
# 1. 加载数据并构建自定义数据库

library(Seurat)
library(CellChat)
library(dplyr)

# 1. 读取数据
all_combined <- readRDS("~/SIBE_2/data-final/process/cellchat/all_combined_filtered.rds")

# 仅保留果蝇，排除未注释细胞
obj_fly <- subset(
  all_combined,
  subset = Species == "Drosophila" &
    !is.na(major_annotation) &
    major_annotation != "Unannotated"
)

# 检查细胞类型及细胞数量
print(table(obj_fly$major_annotation))


# 2. 读取 FlyPhone V2A 数据库

db_file <- paste0(
  "~/SIBE_2/data-final/process/cellchat/",
  "interaction_input_CellChatDB.csv"
)

interaction_input <- read.csv(
  db_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# 检查必要字段
stopifnot(
  all(c(
    "interaction_name",
    "ligand",
    "receptor",
    "pathway_name"
  ) %in% colnames(interaction_input))
)

stopifnot(
  !anyNA(interaction_input$interaction_name),
  !anyNA(interaction_input$ligand),
  !anyNA(interaction_input$receptor)
)

# 检查 interaction_name 是否唯一
if (anyDuplicated(interaction_input$interaction_name)) {
  stop("interaction_name 存在重复，请先检查数据库。")
}


# 3. 构建 geneInfo

# 使用果蝇表达矩阵中的基因名
genes <- rownames(obj_fly[["RNA"]])

genes <- unique(
  genes[!is.na(genes) & genes != ""]
)

# 以 CellChat 自带数据库为结构模板
geneInfo_template <- CellChatDB.human$geneInfo

geneInfo <- as.data.frame(
  matrix(
    NA_character_,
    nrow = length(genes),
    ncol = ncol(geneInfo_template)
  ),
  stringsAsFactors = FALSE
)

colnames(geneInfo) <- colnames(geneInfo_template)
geneInfo$Symbol <- genes
rownames(geneInfo) <- genes

stopifnot(!anyDuplicated(geneInfo$Symbol))


# 4. 组装自定义 CellChatDB

CellChatDB <- CellChatDB.human

# 替换为 FlyPhone V2A 相互作用表
CellChatDB$interaction <- interaction_input

# 当前不使用复合物及辅助因子表
CellChatDB$complex <- CellChatDB$complex[0, , drop = FALSE]
CellChatDB$cofactor <- CellChatDB$cofactor[0, , drop = FALSE]

CellChatDB$geneInfo <- geneInfo

# 检查数据库
print(dim(CellChatDB$interaction))
print(dim(CellChatDB$geneInfo))

# 检查配体和受体与果蝇表达矩阵的匹配
fly_genes <- rownames(obj_fly[["RNA"]])

fly_lr_genes <- unique(c(
  CellChatDB$interaction$ligand,
  CellChatDB$interaction$receptor
))

cat(
  "表达矩阵与 LR 数据库匹配的基因数：",
  length(intersect(fly_genes, fly_lr_genes)),
  "\n"
)

cat(
  "数据库配体/受体基因总数：",
  length(fly_lr_genes),
  "\n"
)


# 2. 创建 CellChat 对象并识别候选通讯
# 5. 创建果蝇 CellChat 对象
cellchat_fly <- createCellChat(
  object = obj_fly,
  group.by = "major_annotation",
  assay = "RNA"
)

cellchat_fly@DB <- CellChatDB

# 6. 提取信号基因
cellchat_fly <- subsetData(cellchat_fly)

cat(
  "信号基因矩阵维度：",
  paste(dim(cellchat_fly@data.signaling), collapse = " x "),
  "\n"
)

# 7. 识别过表达基因
cellchat_fly <- identifyOverExpressedGenes(
  cellchat_fly
)

cat(
  "过表达基因数量：",
  length(cellchat_fly@var.features$features),
  "\n"
)

# 8. 识别过表达配体-受体相互作用
cellchat_fly <- identifyOverExpressedInteractions(
  cellchat_fly
)

cat(
  "候选 LR 记录数：",
  nrow(cellchat_fly@LR$LRsig),
  "\n"
)

# 保存计算通讯概率前的中间对象
saveRDS(
  cellchat_fly,
  "cellchat_fly_preprob_FlyPhone_V2A.rds"
)


# 3. 计算通讯概率并汇总网络

# 9. 计算通讯概率
cellchat_fly <- computeCommunProb(
  cellchat_fly,
  type = "triMean",
  population.size = FALSE,
  distance.use = FALSE,
  nboot = 1000,
  seed.use = 1
)

# 10. 过滤细胞数量过少的细胞群
cellchat_fly <- filterCommunication(
  cellchat_fly,
  min.cells = 10
)

cellchat_fly <- computeCommunProbPathway(cellchat_fly)

# 11. 汇总整体通讯网络
cellchat_fly <- aggregateNet(cellchat_fly)

# 保存结果
saveRDS(
  cellchat_fly,
  "cellchat_fly_FlyPhone_V2A.rds"
)


# 4. 检查结果

# 各细胞群之间的通讯数量和权重
dim(cellchat_fly@net$count)
dim(cellchat_fly@net$weight)

# 总通讯数量和总权重
sum(cellchat_fly@net$count)
sum(cellchat_fly@net$weight)

# 提取通讯结果
df.net.fly <- subsetCommunication(cellchat_fly)

# 查看结果
head(df.net.fly)
nrow(df.net.fly)


################MOS-------------
# 1. 加载数据并构建自定义数据库（蚊子版）
library(Seurat)
library(CellChat)
library(dplyr)

# 1. 读取数据
all_combined <- readRDS("~/SIBE_2/data-final/process/cellchat/all_combined_filtered.rds")

# 仅保留蚊子，排除未注释细胞
obj_mosq <- subset(
  all_combined,
  subset = Species == "Mosquito" &
    !is.na(major_annotation) &
    major_annotation != "Unannotated"
)

# 检查细胞类型及细胞数量
print(table(obj_mosq$major_annotation))

# 2. 读取蚊子 LR 数据库
db_file <- paste0(
  "~/SIBE_2/data-final/process/cellchat/",
  "interaction_input_CellChatDB.csv"
)

interaction_input <- read.csv(
  db_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# 检查必要字段
stopifnot(
  all(c(
    "interaction_name",
    "ligand",
    "receptor",
    "pathway_name"
  ) %in% colnames(interaction_input))
)

stopifnot(
  !anyNA(interaction_input$interaction_name),
  !anyNA(interaction_input$ligand),
  !anyNA(interaction_input$receptor)
)

if (anyDuplicated(interaction_input$interaction_name)) {
  stop("interaction_name 存在重复，请先检查数据库。")
}

# 3. 构建 geneInfo

# 使用蚊子表达矩阵中的基因名
genes <- rownames(obj_mosq[["RNA"]])
genes <- unique(genes[!is.na(genes) & genes != ""])

# 以 CellChat 自带数据库为结构模板
geneInfo_template <- CellChatDB.human$geneInfo

geneInfo <- as.data.frame(
  matrix(
    NA_character_,
    nrow = length(genes),
    ncol = ncol(geneInfo_template)
  ),
  stringsAsFactors = FALSE
)

colnames(geneInfo) <- colnames(geneInfo_template)
geneInfo$Symbol <- genes
rownames(geneInfo) <- genes

stopifnot(!anyDuplicated(geneInfo$Symbol))

# 4. 组装自定义 CellChatDB

CellChatDB <- CellChatDB.human

# 替换为蚊子相互作用表
CellChatDB$interaction <- interaction_input

# 不使用复合物及辅助因子表
CellChatDB$complex  <- CellChatDB$complex[0, , drop = FALSE]
CellChatDB$cofactor <- CellChatDB$cofactor[0, , drop = FALSE]

CellChatDB$geneInfo <- geneInfo

print(dim(CellChatDB$interaction))
print(dim(CellChatDB$geneInfo))

# 检查配体和受体与蚊子表达矩阵的匹配
mosq_genes <- rownames(obj_mosq[["RNA"]])

mosq_lr_genes <- unique(c(
  CellChatDB$interaction$ligand,
  CellChatDB$interaction$receptor
))

cat(
  "表达矩阵与 LR 数据库匹配的基因数：",
  length(intersect(mosq_genes, mosq_lr_genes)),
  "\n"
)

cat(
  "数据库配体/受体基因总数：",
  length(mosq_lr_genes),
  "\n"
)

# 2. 创建 CellChat 对象并识别候选通讯

# 5. 创建蚊子 CellChat 对象
cellchat_mosq <- createCellChat(
  object = obj_mosq,
  group.by = "major_annotation",
  assay = "RNA"
)

cellchat_mosq@DB <- CellChatDB

# 6. 提取信号基因
cellchat_mosq <- subsetData(cellchat_mosq)

cat(
  "信号基因矩阵维度：",
  paste(dim(cellchat_mosq@data.signaling), collapse = " x "),
  "\n"
)

# 7. 识别过表达基因
cellchat_mosq <- identifyOverExpressedGenes(cellchat_mosq)

cat(
  "过表达基因数量：",
  length(cellchat_mosq@var.features$features),
  "\n"
)

# 8. 识别过表达配体-受体相互作用
cellchat_mosq <- identifyOverExpressedInteractions(cellchat_mosq)

cat(
  "候选 LR 记录数：",
  nrow(cellchat_mosq@LR$LRsig),
  "\n"
)

# 保存计算通讯概率前的中间对象
saveRDS(
  cellchat_mosq,
  "cellchat_mosq_preprob_MosquitoDB.rds"
)

# 3. 计算通讯概率并汇总网络
# 9. 计算通讯概率
cellchat_mosq <- computeCommunProb(
  cellchat_mosq,
  type = "triMean",
  population.size = FALSE,
  distance.use = FALSE,
  nboot = 1000,
  seed.use = 1
)

# 10. 过滤细胞数量过少的细胞群
cellchat_mosq <- filterCommunication(
  cellchat_mosq,
  min.cells = 10
)

cellchat_mosq <- computeCommunProbPathway(cellchat_mosq)

# 11. 汇总整体通讯网络
cellchat_mosq <- aggregateNet(cellchat_mosq)

# 保存结果
saveRDS(
  cellchat_mosq,
  "cellchat_mosq_MosquitoDB.rds"
)

# 4. 检查结果

dim(cellchat_mosq@net$count)
dim(cellchat_mosq@net$weight)

sum(cellchat_mosq@net$count)
sum(cellchat_mosq@net$weight)

df.net.mosq <- subsetCommunication(cellchat_mosq)

head(df.net.mosq)
nrow(df.net.mosq)


