###############prepare-----
library(CellChat)
library(ComplexHeatmap)
library(ggplot2)
library(patchwork)
library(circlize)
library(grid)
library(dplyr)
library(tidyr)
library(scales)
# 路径与全局设置
#   输入：results/cellchat/V1/data 下的两个物种 CellChat 对象
#   输出：results/cellchat/github_style/test
ROOT       <- "/data/home/caojt/SIBE_2/final_verified/Figure4-cellchat/"
INPUT_DIR  <- "/data/home/caojt/SIBE_2/final_verified/Figure4-cellchat/data"
OUT_ROOT   <- "/data/home/caojt/SIBE_2/final_verified/Figure4-cellchat/figure"

FIG_PART1 <- file.path(OUT_ROOT, "part1_comparison")
FIG_PART2 <- file.path(OUT_ROOT, "part2_single_species")
FIG_PART3 <- file.path(OUT_ROOT, "part3_glia_deg")
FIG_PART4 <- file.path(OUT_ROOT, "part4_pathway")
FIG_NUMBERED <- "/data/home/caojt/SIBE_2/final_verified/Figure4-cellchat/figure_numbered"
TABLE_DIR <- "/data/home/caojt/SIBE_2/final_verified/Figure4-cellchat/data"
outdir    <- FIG_NUMBERED
part2_ids <- list(
  fly  = c(network = 6,  by = 7,  heat = 8,  roles = 9,  sender = 14),
  mosq = c(network = 10, by = 11, heat = 12, roles = 13, sender = 15)
)

for (d in c(FIG_NUMBERED, TABLE_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}
setwd(ROOT)

SPECIES <- c("Drosophila", "Mosquito")
SPECIES_COLORS <- c(Drosophila = "#4DBBD5", Mosquito = "#E64B35")
PATHWAYS_SHOW <- c(
  "Slit-Robo signaling pathway",
  "TGF beta signaling pathway",
  "WNT signaling pathway"
)
FOCAL_CELL <- "Glia"

# 通用工具函数
save_pdf <- function(path, width, height, expr) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  grDevices::pdf(path, width = width, height = height)
  on.exit({ if (grDevices::dev.cur() > 1) grDevices::dev.off() }, add = TRUE)
  force(expr)
}

save_gg <- function(plot, path, width, height) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(path, plot, width = width, height = height,
                  units = "in", dpi = 300, bg = "white", limitsize = FALSE)
}

write_csv_safe <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(x, path, row.names = FALSE, na = "")
}

# 修复 CellChat 2.2.0 的 LR 键错配
fix_lr_keys <- function(object) {
  if (identical(object@options$mode, "merged")) {
    for (i in seq_along(object@LR)) {
      if (!is.null(object@LR[[i]]$LRsig)) {
        object@LR[[i]]$LRsig$interaction_name <- rownames(object@LR[[i]]$LRsig)
      }
    }
  } else if (!is.null(object@LR$LRsig)) {
    object@LR$LRsig$interaction_name <- rownames(object@LR$LRsig)
  }
  object
}

cell_group <- function(idents) {
  grp <- setNames(rep("Neurons", length(idents)), idents)
  grp[idents == "Glia"]   <- "Glia"
  grp[idents == "Kenyon"] <- "Kenyon"
  grp
}

# CellChat 2.2.0 uses -atan(y/x) / pi - atan(y/x) for self-loop angles; at x == 0
# this points inward.  Use -atan2(y, x) so every loop points outward.
.fixed_diff_circle <- CellChat::netVisual_diffInteraction
.b <- body(.fixed_diff_circle)
.loop_i <- which(vapply(.b, function(e) {
  grepl("loop.angle <- ifelse", paste(deparse(e), collapse = " "), fixed = TRUE)
}, logical(1)))
.plot_i <- which(vapply(.b, function(e) {
  grepl("^plot\\(g", paste(deparse(e), collapse = " "))
}, logical(1)))
stopifnot(length(.loop_i) == 1L, length(.plot_i) == 1L)
.b[[.loop_i]] <- quote(
  loop.angle <- -atan2(
    coords_scale[igraph::V(g), 2],
    coords_scale[igraph::V(g), 1]
  )
)
.pc <- .b[[.plot_i]]
.pc$loop.size <- 1.2
.b[[.plot_i]] <- .pc
body(.fixed_diff_circle) <- .b
netVisual_diffInteraction <- .fixed_diff_circle
rm(.fixed_diff_circle, .b, .loop_i, .plot_i, .pc)

# 防止个别 CellChat / circlize 调用在没有设备时生成工作目录下的 Rplots.pdf
options(device = function(...) {
  grDevices::pdf(file.path(tempdir(), "cellchat_implicit_device.pdf"))
})

# 读取对象、修复键
cellchat_fly  <- readRDS(file.path(INPUT_DIR, "Figure4_data01_cellchat_fly_FlyPhone_V2A.rds"))
cellchat_mosq <- readRDS(file.path(INPUT_DIR, "Figure4_data02_cellchat_mosq_MosquitoDB.rds"))
cellchat_fly  <- fix_lr_keys(cellchat_fly)
cellchat_mosq <- fix_lr_keys(cellchat_mosq)

# 共享细胞类型 + centrality + merged 对象
#   Part 1/3/4/5 的跨物种比较必须使用共享细胞类型；
#   centrality 要在 merge 之前按数据集分别计算。
common_types <- Reduce(intersect, lapply(
  list(cellchat_fly, cellchat_mosq), function(x) levels(x@idents)
))
message("Shared cell types: ", paste(common_types, collapse = ", "))

common_objects <- lapply(list(cellchat_fly, cellchat_mosq), function(x) {
  y <- subsetCellChat(x, idents.use = common_types)
  netAnalysis_computeCentrality(y, slot.name = "netP")
})
names(common_objects) <- SPECIES
objects <- common_objects

merged <- mergeCellChat(objects, add.names = SPECIES, cell.prefix = TRUE)
merged <- fix_lr_keys(merged)

idents  <- levels(objects[[1]]@idents)
others  <- setdiff(idents, FOCAL_CELL)
group.cellType <- cell_group(idents)
print(group.cellType)

# ---------------------------------------------------------------------------
# 每 1,000 个细胞的归一化
#
# 原脚本直接对 net$count / net$weight / netP$prob 求和，而果蝇 28,427 个细胞、
# 蚊 44,053 个细胞，总量天然不可比。这里按每个数据集的总细胞数统一缩放：
#   count_per_1000  = count * 1000 / n_cells
#   weight_per_1000 = weight * 1000 / n_cells
# 只缩放 count / weight / netP$prob；net$prob 保持原值，因为气泡图展示的是
# communication probability，不是细胞数总量。
# ---------------------------------------------------------------------------
n_cells <- sapply(objects, function(x) ncol(x@data))
scale_factor <- 1000 / n_cells

norm_objects <- lapply(seq_along(objects), function(i) {
  object_norm <- objects[[i]]
  object_norm@net$count  <- object_norm@net$count  * scale_factor[i]
  object_norm@net$weight <- object_norm@net$weight * scale_factor[i]
  object_norm@netP$prob  <- object_norm@netP$prob  * scale_factor[i]

  # 缩放后重新计算 centrality，保证 3.2 的角色强度也是每千细胞口径
  netAnalysis_computeCentrality(object_norm, slot.name = "netP")
})
names(norm_objects) <- SPECIES

merged_norm <- mergeCellChat(norm_objects, add.names = SPECIES, cell.prefix = TRUE)
merged_norm <- fix_lr_keys(merged_norm)

# 记录原始值、缩放系数和归一化后的总量，方便复核
norm_table <- data.frame(
  dataset = SPECIES,
  n_cells = as.numeric(n_cells),
  scale_factor_per_1000 = as.numeric(scale_factor),
  raw_count_total = sapply(objects, function(x) sum(x@net$count)),
  raw_weight_total = sapply(objects, function(x) sum(x@net$weight)),
  count_per_1000 = sapply(norm_objects, function(x) sum(x@net$count)),
  weight_per_1000 = sapply(norm_objects, function(x) sum(x@net$weight)),
  stringsAsFactors = FALSE
)
write_csv_safe(norm_table, file.path(TABLE_DIR, "Figure4_result01_per1000_scale_factors.csv"))
print(norm_table)

# ---------------------------------------------------------------------------
# 原始交互总数（不按每 1,000 个细胞归一化）
# 直接展示两个物种 CellChat 推断出的 interactions 总数。
# ---------------------------------------------------------------------------
raw_total_df <- data.frame(
  dataset = factor(SPECIES, levels = SPECIES),
  total_interactions = as.numeric(norm_table$raw_count_total),
  stringsAsFactors = FALSE
)

p_raw_total <- ggplot(
  raw_total_df,
  aes(x = dataset, y = total_interactions, fill = dataset)
) +
  geom_col(width = 0.6, colour = NA) +
  geom_text(aes(label = total_interactions), vjust = -0.35, size = 3.6) +
  scale_fill_manual(
    values = c(Drosophila = "#F8766D", Mosquito = "#00BFC4"),
    guide = "none"
  ) +
  scale_y_continuous(
    limits = c(0, max(raw_total_df$total_interactions) * 1.12),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    x = NULL,
    y = "Number of inferred interactions"
  ) +
  theme_classic(base_size = 9) +
  theme(
    axis.text.x = element_text(size = 9, colour = "black"),
    axis.text.y = element_text(size = 8, colour = "black"),
    axis.title.y = element_text(size = 9),
    axis.line = element_line(linewidth = 0.6, colour = "black"),
    axis.ticks = element_line(linewidth = 0.5, colour = "black"),
    plot.margin = margin(8, 8, 8, 8)
  )

save_gg(
  p_raw_total,
  file.path(FIG_NUMBERED, "Figure4_Fig01b_p1_0_raw_interaction_totals.pdf"),
  width = 3.2, height = 4.5
)
write_csv_safe(
  raw_total_df,
  file.path(TABLE_DIR, "Figure4_result01b_raw_interaction_totals.csv")
)

# 单物种函数
export_communications <- function(cellchat, species) {
  df.net <- subsetCommunication(cellchat)
  write.csv(df.net,
            file.path(TABLE_DIR, sprintf("Figure4_result%02d_%s_communications.csv", ifelse(species == "Drosophila", 9, 10), tolower(species))),
            row.names = FALSE)
  cat("\n=====", species, "=====\n")
  cat("通讯记录数：", nrow(df.net), "\n")
  cat("唯一配体-受体对数：", n_distinct(df.net$interaction_name), "\n")
  print(summary(df.net$pval))
  df.net
}

plot_global_network <- function(cellchat, species) {
  net_count  <- cellchat@net$count
  net_weight <- cellchat@net$weight
  group_size <- as.numeric(table(cellchat@idents)[rownames(net_count)])

  pdf(file.path(outdir, sprintf("Figure4_Fig%02d_p2_%s_network.pdf", part2_ids[[species]]["network"], species)),
      width = 14, height = 7)
  par(mfrow = c(1, 2), xpd = TRUE)
  netVisual_circle(net_count, vertex.weight = group_size,
                   weight.scale = TRUE, label.edge = FALSE,
                   title.name = "Number of interactions")
  netVisual_circle(net_weight, vertex.weight = group_size,
                   weight.scale = TRUE, label.edge = FALSE,
                   title.name = "Interaction strength")
  dev.off()

  pdf(file.path(outdir, sprintf("Figure4_Fig%02d_p2_%s_network_by_celltype.pdf", part2_ids[[species]]["by"], species)),
      width = 10, height = 10)
  par(mfrow = c(3, 4), xpd = TRUE)
  for (i in seq_len(nrow(net_weight))) {
    mat2 <- matrix(0,
                   nrow = nrow(net_weight), ncol = ncol(net_weight),
                   dimnames = dimnames(net_weight))
    mat2[i, ] <- net_weight[i, ]
    netVisual_circle(mat2, vertex.weight = group_size,
                     weight.scale = TRUE, arrow.width = 0.2,
                     edge.weight.max = max(net_weight),
                     title.name = rownames(net_weight)[i])
  }
  dev.off()
}

plot_heatmap <- function(cellchat, species) {
  pdf(file.path(outdir, sprintf("Figure4_Fig%02d_p2_%s_heatmap.pdf", part2_ids[[species]]["heat"], species)),
      width = 12, height = 6)
  p1 <- netVisual_heatmap(cellchat, measure = "count")
  p2 <- netVisual_heatmap(cellchat, measure = "weight")
  print(p1 + p2)
  dev.off()
}

plot_signaling_roles <- function(cellchat, species, title, rds_name) {
  cellchat <- netAnalysis_computeCentrality(cellchat)
  saveRDS(cellchat, file.path(TABLE_DIR, ifelse(species == "fly", "Figure4_result19_fly_cellchat.rds", "Figure4_result20_mosq_cellchat.rds")))
  p <- netAnalysis_signalingRole_scatter(cellchat, title = title)
  ggsave(file.path(outdir, sprintf("Figure4_Fig%02d_p2_%s_roles.pdf", part2_ids[[species]]["roles"], species)),
         plot = p, width = 7, height = 6)
  cellchat
}

summarise_lr_and_roles <- function(df.net, species) {
  df.top <- df.net %>%
    arrange(desc(prob)) %>%
    select(source, target, ligand, receptor, prob, pval,
           interaction_name_2, pathway_name)
  write.csv(df.top,
            file.path(TABLE_DIR, sprintf("Figure4_result%02d_%s_ranked_interactions.csv", ifelse(species == "fly", 11, 12), species)),
            row.names = FALSE)

  sender_summary <- df.net %>%
    count(source, name = "n_interactions") %>% arrange(desc(n_interactions))
  receiver_summary <- df.net %>%
    count(target, name = "n_interactions") %>% arrange(desc(n_interactions))

  write.csv(sender_summary,
            file.path(TABLE_DIR, sprintf("Figure4_result%02d_%s_sender_summary.csv", ifelse(species == "fly", 13, 14), species)),
            row.names = FALSE)
  write.csv(receiver_summary,
            file.path(TABLE_DIR, sprintf("Figure4_result%02d_%s_receiver_summary.csv", ifelse(species == "fly", 15, 16), species)),
            row.names = FALSE)

  list(top = df.top, sender = sender_summary, receiver = receiver_summary)
}


##########Part 1 ------------
# 1.1 比较相互作用总数与总强度（每千细胞口径）
totals <- bind_rows(lapply(SPECIES, function(sp) {
  comm <- subsetCommunication(objects[[sp]])
  data.frame(
    dataset = sp,
    n_cells = n_cells[[sp]],
    n_records = nrow(comm),
    n_lr = dplyr::n_distinct(comm$interaction_name),
    total_weight = sum(comm$prob, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}))
totals <- totals %>%
  mutate(
    records_per_1000 = n_records / n_cells * 1000,
    weight_per_1000  = total_weight / n_cells * 1000
  )
write_csv_safe(totals, file.path(TABLE_DIR, "Figure4_result02_per1000_interaction_totals.csv"))

# Fig01 使用与 Fig01b 相同的配色：Drosophila 鲑红，Mosquito 青色
total_colors <- c(Drosophila = "#F8766D", Mosquito = "#00BFC4")

p_count <- ggplot(totals, aes(x = dataset, y = records_per_1000, fill = dataset)) +
  geom_col(width = 0.65) +
  geom_text(aes(label = sprintf("%.1f", records_per_1000)), vjust = -0.35, size = 3.3) +
  scale_fill_manual(values = total_colors, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  theme_classic(base_size = 11) +
  labs(title = "Significant LR records", x = NULL,
       y = "Records per 1,000 cells")

p_weight <- ggplot(totals, aes(x = dataset, y = weight_per_1000, fill = dataset)) +
  geom_col(width = 0.65) +
  geom_text(aes(label = sprintf("%.2f", weight_per_1000)), vjust = -0.35, size = 3.3) +
  scale_fill_manual(values = total_colors, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  theme_classic(base_size = 11) +
  labs(title = "Communication strength", x = NULL,
       y = "Weight per 1,000 cells")

save_gg(
  (p_count + p_weight) +
    plot_annotation(title = "Interactions normalised by cell number",
                    theme = theme(plot.title = element_text(face = "bold"))),
  file.path(FIG_NUMBERED, "Figure4_Fig01_p1_1_per1000_totals.pdf"),
  width = 6, height = 4.5
)

# 1.2 组间差异网络
#     红色 = 第二个数据集（Mosquito）更高，蓝色 = 第一个数据集（Drosophila）更高
#     使用归一化后的 merged_norm，因此差异是“每千细胞”的差异
save_pdf(
  file.path(FIG_NUMBERED, "Figure4_Fig02_p1_2_per1000_diff_circle.pdf"),
  width = 6.5, height = 6.5,
  {
    par(mfrow = c(1, 1), xpd = TRUE)
    netVisual_diffInteraction(
      merged_norm, measure = "count", weight.scale = TRUE, label.edge = FALSE,
      edge.width.max = 4.7, alpha.edge = 0.82, edge.curved = 0.15,
      arrow.width = 1.2, arrow.size = 0.28, vertex.label.cex = 1.05,
      title.name = "Differential number of interactions per 1,000 cells"
    )
    netVisual_diffInteraction(
      merged_norm, measure = "weight", weight.scale = TRUE, label.edge = FALSE,
      edge.width.max = 4.7, alpha.edge = 0.82, edge.curved = 0.15,
      arrow.width = 1.2, arrow.size = 0.28, vertex.label.cex = 1.05,
      title.name = "Differential interaction strength per 1,000 cells"
    )
  }
)

diff_count  <- merged_norm@net[[2]]$count  - merged_norm@net[[1]]$count
diff_weight <- merged_norm@net[[2]]$weight - merged_norm@net[[1]]$weight
write_csv_safe(
  cbind(source = rownames(diff_count), as.data.frame(diff_count)),
  file.path(TABLE_DIR, "Figure4_result03_diff_count_Mosquito_minus_Drosophila.csv")
)
write_csv_safe(
  cbind(source = rownames(diff_weight), as.data.frame(diff_weight)),
  file.path(TABLE_DIR, "Figure4_result04_diff_weight_Mosquito_minus_Drosophila.csv")
)

# 1.3 组间差异热图（每千细胞口径）
gg_heat_count  <- netVisual_heatmap(
  merged_norm, measure = "count",
  title.name = "Differential interactions per 1,000 cells"
)
gg_heat_weight <- netVisual_heatmap(
  merged_norm, measure = "weight",
  title.name = "Differential strength per 1,000 cells"
)
save_pdf(
  file.path(FIG_NUMBERED, "Figure4_Fig03_p1_3_per1000_diff_heatmap.pdf"),
  width = 11, height = 6.5,
  ComplexHeatmap::draw(gg_heat_count + gg_heat_weight,
                       ht_gap = grid::unit(0.5, "cm"))
)

# 1.4 单数据集互作数量圆图（每千细胞口径）
weight.max <- getMaxWeight(norm_objects, attribute = c("idents", "count"))
print(weight.max)
save_pdf(
  file.path(FIG_NUMBERED, "Figure4_Fig04_p1_4_per1000_count_circle.pdf"),
  width = 11, height = 6.5,
  {
    par(mfrow = c(1, 2), xpd = TRUE)
    for (i in seq_along(norm_objects)) {
      netVisual_circle(
        norm_objects[[i]]@net$count,
        weight.scale = TRUE,
        label.edge = FALSE,
        edge.weight.max = weight.max[2],
        edge.width.max = 12, vertex.label.cex = 0.7,
        title.name = paste0("Interactions per 1,000 cells - ",
                            names(norm_objects)[i])
      )
    }
  }
)

# 1.6 单数据集互作强度圆图（每千细胞口径）
weight.max <- getMaxWeight(norm_objects, attribute = c("idents", "weight"))
print(weight.max)

save_pdf(
  file.path(FIG_NUMBERED, "Figure4_Fig05_p1_6_per1000_weight_circle.pdf"),
  width = 11, height = 6.5,
  {
    par(mfrow = c(1, 2), xpd = TRUE)
    for (i in seq_along(norm_objects)) {
      netVisual_circle(
        norm_objects[[i]]@net$weight,
        weight.scale = TRUE,
        label.edge = FALSE,
        edge.weight.max = weight.max[2],
        edge.width.max = 12,
        vertex.label.cex = 0.7,
        title.name = paste0("Interaction strength per 1,000 cells - ",
                            names(norm_objects)[i])
      )
    }
  }
)

###############Part 2-------------
#####单物种整体图与发送/接收统计
#果蝇
df.net_fly <- export_communications(cellchat_fly, "Drosophila")
plot_global_network(cellchat_fly, "fly")
plot_heatmap(cellchat_fly, "fly")
cellchat_fly <- plot_signaling_roles(
  cellchat_fly, "fly",
  "Drosophila brain cell communication",
  "cellchat_fly_FlyPhone_V2A.rds"
)
res_fly <- summarise_lr_and_roles(df.net_fly, "fly")

#蚊子
df.net_mosq <- export_communications(cellchat_mosq, "Mosquito")
plot_global_network(cellchat_mosq, "mosq")
plot_heatmap(cellchat_mosq, "mosq")
cellchat_mosq <- plot_signaling_roles(
  cellchat_mosq, "mosq",
  "Mosquito brain cell communication",
  "cellchat_mosq_MosquitoDB.rds"
)
res_mosq <- summarise_lr_and_roles(df.net_mosq, "mosq")

plot_sender_receiver <- function(cellchat, species_name) {
  df_sig <- subsetCommunication(cellchat) %>%
    filter(!is.na(pval), pval < 0.05)

  plot_df <- bind_rows(
    df_sig %>% count(source, name = "N") %>%
      transmute(CellType = source, N, Role = "Sender"),
    df_sig %>% count(target, name = "N") %>%
      transmute(CellType = target, N, Role = "Receiver")
  )

  p <- ggplot(plot_df, aes(x = reorder(CellType, N), y = N, fill = Role)) +
    geom_col(position = "dodge", width = 0.75) +
    coord_flip() +
    facet_wrap(~Role, scales = "free_x") +
    theme_classic(base_size = 12) +
    labs(title = paste0(species_name, ": sender and receiver summary"),
         x = NULL, y = "Number of significant LR records") +
    theme(legend.position = "none")

  ggsave(file.path(outdir, sprintf("Figure4_Fig%02d_p2_%s_sender_receiver.pdf", ifelse(species_name == "Drosophila", 14, 15), ifelse(species_name == "Drosophila", "fly", "mosq"))),
         p, width = 12, height = 6)
  write.csv(plot_df,
            file.path(TABLE_DIR, sprintf("Figure4_result%02d_%s_sender_receiver_summary.csv", ifelse(species_name == "Drosophila", 17, 18), ifelse(species_name == "Drosophila", "fly", "mosq"))),
            row.names = FALSE)
  p
}

p_roles_fly  <- plot_sender_receiver(cellchat_fly, "Drosophila")
p_roles_mosq <- plot_sender_receiver(cellchat_mosq, "Mosquito")

##############Part 3--------
####胶质细胞气泡图
##3.1a 焦点细胞作为接收者
# ---------------------------------------------------------------------------
# 自定义 LR 顺序（保留你原来的写法即可）
# ---------------------------------------------------------------------------
my_LR_order <- c(
  ### FLY
  "KUZ − SIDE−VIII",
  "GALPHAS − DOP1R1",
  "SLI − SDC",
  ### MOS
  "PVF1 – PVR",
  "WNT5_ARR",
  "WNT5_FZ2",
  "DLP – DALLY",
  "SEMA2A – PLEXA",
  "GALPHAS − AC13E",
  ### COMMON
  "CADN2 − IF",
  "KUZ − TSP5D",
  "APPL_TSP5D",
  "CAM − INR",
  "MMD − IF"
)

# 只保留字母数字做匹配，忽略空格、-、–、—、−、_ 的差异
lr_key <- function(x) toupper(gsub("[^A-Za-z0-9]", "", x))

# merged@LR 是 list；取一个数据集的 LRsig 即可（这两个物种的键一致）
lr_sig <- merged@LR[[1]]$LRsig

actual_lr <- unique(as.character(lr_sig$interaction_name_2))
idx <- match(lr_key(my_LR_order), lr_key(actual_lr))
canonical_order <- actual_lr[idx]   # 数据库里的标准写法，如 "KUZ - SIDE-VIII"

# 用 canonical 名字取数字键
key_map <- setNames(as.character(lr_sig$interaction_name),
                    as.character(lr_sig$interaction_name_2))
keys <- unname(key_map[canonical_order])
if (anyNA(keys)) {
  stop("这些 LR 缺少 interaction_name 键: ",
       paste(canonical_order[is.na(keys)], collapse = ", "))
}

pairLR.use <- data.frame(interaction_name = keys, stringsAsFactors = FALSE)

b_target <- netVisual_bubble(
  merged,
  sources.use   = others,
  targets.use   = FOCAL_CELL,
  comparison    = c(1, 2),
  pairLR.use    = pairLR.use,
  angle.x       = 45,
  remove.isolate = TRUE,
  title.name    = "Selected LRs: other cells -> Glia",
  return.data   = TRUE
)

# 强制 y 轴顺序：rev() 让 my_LR_order 的第一项显示在最上面
b_gg <- b_target$gg.obj +
  ggplot2::scale_y_discrete(limits = rev(canonical_order))

save_gg(
  b_gg,
  file.path(FIG_NUMBERED, "Figure4_Fig16_p3_1b_glia_target.pdf"),
  width = 10, height = 4.5
)

# 3.1b 焦点细胞作为发送者
p_source <- netVisual_bubble(
  merged,
  sources.use = FOCAL_CELL,
  targets.use = others,
  comparison = c(1, 2),
  angle.x = 45
)
save_gg(p_source, file.path(FIG_NUMBERED, "Figure4_Fig17_p3_1b_glia_source.pdf"),
        width = 9, height = 10)


# 3.1c 上调 / 下调信号
#     max.dataset = 2：第二个数据集（Mosquito）更高
#     max.dataset = 1：第一个数据集（Drosophila）更高
p_up <- netVisual_bubble(
  merged,
  targets.use = FOCAL_CELL,
  comparison = c(1, 2),
  max.dataset = 2,
  title.name = "Increased signaling in Mosquito",
  angle.x = 45, remove.isolate = TRUE
)
p_down <- netVisual_bubble(
  merged,
  targets.use = FOCAL_CELL,
  comparison = c(1, 2),
  max.dataset = 1,
  title.name = "Increased signaling in Drosophila",
  angle.x = 45, remove.isolate = TRUE
)
save_pdf(
  file.path(FIG_NUMBERED, "Figure4_Fig18_p3_1c_up_down.pdf"),
  width = 16, height = 10,
  print(p_up + p_down)
)

# 3.1d 果蝇 OPN 作为接收者 / 发送者的全部配受体气泡图
#
# 只在果蝇中画，使用完整果蝇对象（11 类细胞，包含 OPN）。
# 不传 pairLR.use，也不按 pathway 过滤，因此展示所有显著配受体对。
if (!"OPN" %in% levels(cellchat_fly@idents)) {
  warning("果蝇对象中没有 OPN 细胞类型，跳过 3.1d")
} else {
  fly_cell_types <- levels(cellchat_fly@idents)
  fly_other_cells <- setdiff(fly_cell_types, "OPN")

  p_opn_target <- netVisual_bubble(
    cellchat_fly,
    sources.use = fly_other_cells,
    targets.use = "OPN",
    angle.x = 45,
    remove.isolate = TRUE,
    title.name = "Drosophila: other cells -> OPN (all LRs)",
    return.data = TRUE
  )

  p_opn_source <- netVisual_bubble(
    cellchat_fly,
    sources.use = "OPN",
    targets.use = fly_other_cells,
    angle.x = 45,
    remove.isolate = TRUE,
    title.name = "Drosophila: OPN -> other cells (all LRs)",
    return.data = TRUE
  )

  # 两个方向各一页；高度根据 LR 行数自动调整，避免标签挤在一起
  n_target_lr <- 0
  n_source_lr <- 0
  if (!is.null(p_opn_target$communication) && nrow(p_opn_target$communication) > 0) {
    n_target_lr <- length(unique(p_opn_target$communication$interaction_name_2))
  }
  if (!is.null(p_opn_source$communication) && nrow(p_opn_source$communication) > 0) {
    n_source_lr <- length(unique(p_opn_source$communication$interaction_name_2))
  }
  bubble_height <- max(10, 0.35 * max(n_target_lr, n_source_lr) + 4)

  save_pdf(
    file.path(FIG_NUMBERED, "Figure4_Fig19_p3_1d_opn.pdf"),
    width = 10, height = bubble_height,
    {
      print(p_opn_target$gg.obj)
      print(p_opn_source$gg.obj)
    }
  )

  write_csv_safe(
    p_opn_target$communication,
    file.path(TABLE_DIR, "Figure4_result05_OPN_target_bubble_data.csv")
  )
  write_csv_safe(
    p_opn_source$communication,
    file.path(TABLE_DIR, "Figure4_result06_OPN_source_bubble_data.csv")
  )
}

####二维图
# 3.2 两个数据集的 signaling role 散点（每千细胞口径）
#     使用 norm_objects：centrality 已按 1000/n_cells 重新计算
num.link <- sapply(norm_objects, function(x) {
  rowSums(x@net$count) + colSums(x@net$count) - diag(x@net$count)
})
weight.MinMax <- c(min(num.link), max(num.link))
print(weight.MinMax)

gg <- lapply(SPECIES, function(sp) {
  netAnalysis_signalingRole_scatter(
    norm_objects[[sp]], title = sp, weight.MinMax = weight.MinMax,
    xlabel = "Outgoing interaction strength per 1,000 cells",
    ylabel = "Incoming interaction strength per 1,000 cells"
  )
})
save_gg(
  patchwork::wrap_plots(plots = gg),
  file.path(FIG_NUMBERED, "Figure4_Fig20_p3_2_per1000_roles.pdf"),
  width = 10, height = 5
)

# 3.3 差异表达分析（上/下调 LR 气泡图的前置步骤）
pos.dataset   <- "Mosquito"
features.name <- paste0(pos.dataset, ".merged")

merged_deg <- identifyOverExpressedGenes(
  merged,
  group.dataset = "datasets",
  pos.dataset = pos.dataset,
  features.name = features.name,
  only.pos = FALSE,
  thresh.pc = 0.1,
  thresh.fc = 0.05,
  thresh.p = 0.05,
  group.DE.combined = FALSE
)

net <- netMappingDEG(merged_deg, features.name = features.name, variable.all = TRUE)
net.up <- subsetCommunication(merged_deg, net = net, datasets = "Mosquito",
                              ligand.logFC = 0.05, receptor.logFC = NULL)
net.down <- subsetCommunication(merged_deg, net = net, datasets = "Drosophila",
                                ligand.logFC = -0.05, receptor.logFC = NULL)
message("net.up rows: ", nrow(net.up), "; net.down rows: ", nrow(net.down))

# Fig22 只展示文章中讨论到的代表性 LR 对；否则 chord 图过于拥挤。
fig22_pairs <- c(
  "DLP - DALLY", "WNT5 - FZ2", "WNT5 - ARR",
  "SEMA1A - PLEXA", "SEMA2A - PLEXA",
  "GRK - EGFR", "PVF1 - PVR",
  "TIMP - MEW", "TIMP - PLEXA", "TIMP - ABL",
  "CADN2 - IF",
  "MAV - BABO"
)
net.up.sel <- net.up[
  net.up$target == FOCAL_CELL &
    net.up$interaction_name_2 %in% fig22_pairs,
  ,
  drop = FALSE
]

##### 3.3 上 / 下调 LR 气泡图
pairLR.use.up <- net.up[, "interaction_name", drop = FALSE]
pairLR.use.down <- net.down[, "interaction_name", drop = FALSE]

gg1 <- netVisual_bubble(
  merged,
  pairLR.use = pairLR.use.up,
  targets.use = FOCAL_CELL,
  comparison = c(1, 2), angle.x = 90,
  remove.isolate = TRUE,
  title.name = paste0("Up-regulated signaling in ", names(objects)[2])
)
gg2 <- netVisual_bubble(
  merged,
  pairLR.use = pairLR.use.down,
  targets.use = FOCAL_CELL,
  comparison = c(1, 2), angle.x = 90,
  remove.isolate = TRUE,
  title.name = paste0("Down-regulated signaling in ", names(objects)[2])
)
save_pdf(
  file.path(FIG_NUMBERED, "Figure4_Fig21_p3_3_deg_bubble.pdf"),
  width = 14, height = 9,
  print(gg1 + gg2)
)

# 3.4 上 / 下调信号和弦图
save_pdf(
  file.path(FIG_NUMBERED, "Figure4_Fig22_p3_4_chord_up.pdf"),
  width = 10.5, height = 9.5,
  {
    par(xpd = TRUE, mar = c(2, 2, 2, 2))
    netVisual_chord_gene(
      objects[[2]], targets.use = FOCAL_CELL,
      slot.name = "net", net = net.up.sel, lab.cex = 1.0,
      small.gap = 2.5, big.gap = 8,
      title.name = paste0(
        "Up-regulated signaling to Glia in mosquito\n",
        "selected WNT, semaphorin, RTK, ECM/adhesion and TGF-beta pairs"
      )
    )
  }
)

save_pdf(
  file.path(FIG_NUMBERED, "Figure4_Fig23_p3_4_chord_down.pdf"),
  width = 14, height = 12,
  {
    par(xpd = TRUE, mar = c(2, 2, 2, 2))
    netVisual_chord_gene(
      objects[[1]], targets.use = FOCAL_CELL,
      slot.name = "net", net = net.down, lab.cex = 0.9,
      small.gap = 4,
      title.name = paste0("Down-regulated signaling in ", names(objects)[2])
    )
  }
)

######################Part 4-----------
###特定通路比较
#     注意：WNT 只在蚊中存在显著记录（果蝇 netP 中没有 WNT 通路），
#     因此当某条通路只在一个物种中存在时，自动画单面板并在标题里注明。
for (pathway in PATHWAYS_SHOW) {
  pw_slug  <- gsub("[^A-Za-z0-9]+", "_", pathway)
  pw_label <- sub(" signaling pathway$", "", pathway)
  pw_idx   <- match(pathway, PATHWAYS_SHOW) - 1
  pw_short <- c("Slit-Robo signaling pathway" = "slit",
                "TGF beta signaling pathway" = "tgf",
                "WNT signaling pathway" = "wnt")[[pathway]]

  has_pathway <- vapply(objects, function(x) pathway %in% x@netP$pathways,
                        logical(1))
  if (!any(has_pathway)) {
    message("Skip ", pathway, ": not present in any dataset")
    next
  }

  objs_raw_use  <- objects[has_pathway]
  objs_norm_use <- norm_objects[has_pathway]
  ds_use        <- names(objs_raw_use)
  ds_missing    <- setdiff(names(objects), ds_use)
  note <- if (length(ds_missing) > 0) {
    paste0(" [", paste(ds_missing, collapse = ", "), ": no significant records]")
  } else ""
  n_panel <- length(objs_raw_use)

  # 4.1 圆图比较：保留原始值
  #     归一化后的通路 prob 很小、边很多，weight.scale=TRUE 会把圆图糊成色块；
  #     因此圆图继续用原始值看拓扑，强度对比放在 4.2 热图 / 4.3 chord。
  weight.max_raw <- getMaxWeight(
    objs_raw_use, slot.name = "netP", attribute = pathway
  )
  message("  raw weight.max = ", paste(weight.max_raw, collapse = ", "))

  save_pdf(
    file.path(FIG_NUMBERED, sprintf("Figure4_Fig%02d_p4_1_%s_circle.pdf", 24 + pw_idx, pw_short)),
    width = if (n_panel == 1) 7 else 8, height = 6,
    {
      par(mfrow = c(1, n_panel), xpd = TRUE)
      for (i in seq_along(objs_raw_use)) {
        netVisual_aggregate(
          objs_raw_use[[i]], signaling = pathway, layout = "circle",
          edge.weight.max = weight.max_raw[1], edge.width.max = 10,
          signaling.name = paste0(pw_label, " - ", ds_use[i], note)
        )
      }
    }
  )

  # 4.2 热图比较（每千细胞口径）
  weight.max_norm <- getMaxWeight(
    objs_norm_use, slot.name = "netP", attribute = pathway
  )
  message("  per-1k weight.max = ", paste(weight.max_norm, collapse = ", "))

  ht <- lapply(seq_along(objs_norm_use), function(i) {
    netVisual_heatmap(
      objs_norm_use[[i]], signaling = pathway, color.heatmap = "Reds",
      title.name = paste0(pathway, " per 1,000 cells - ", ds_use[i], note)
    )
  })
  save_pdf(
    file.path(FIG_NUMBERED, sprintf("Figure4_Fig%02d_p4_2_%s_heatmap.pdf", 27 + pw_idx, pw_short)),
    width = if (n_panel == 1) 6 else 8, height = 4,
    if (n_panel == 1) {
      ComplexHeatmap::draw(ht[[1]])
    } else {
      ComplexHeatmap::draw(ht[[1]] + ht[[2]], ht_gap = grid::unit(0.5, "cm"))
    }
  )

  # 4.3 chord 比较（每千细胞口径）
  #     thresh = 0：归一化后的 prob 很小，默认 0.05 会把所有边过滤掉
  save_pdf(
    file.path(FIG_NUMBERED, sprintf("Figure4_Fig%02d_p4_3_%s_chord.pdf", 30 + pw_idx, pw_short)),
    width = if (n_panel == 1) 10 else 16, height = 10,
    {
      par(mfrow = c(1, n_panel), xpd = TRUE)
      for (i in seq_along(objs_norm_use)) {
        netVisual_aggregate(
          objs_norm_use[[i]], signaling = pathway, layout = "chord",
          thresh = 0,
          signaling.name = ds_use[i]
        )
      }
    }
  )

  # 4.4 分组 chord（Glia / Kenyon / Neurons，每千细胞口径）
  save_pdf(
    file.path(FIG_NUMBERED, sprintf("Figure4_Fig%02d_p4_4_%s_grouped.pdf", 33 + pw_idx, pw_short)),
    width = if (n_panel == 1) 9 else 14, height = 7,
    {
      par(mfrow = c(1, n_panel), xpd = TRUE, mar = c(2, 2, 2, 2))
      for (i in seq_along(objs_norm_use)) {
        netVisual_chord_cell(
          objs_norm_use[[i]], signaling = pathway,
          group = group.cellType,
          title.name = paste0(pathway, " (per 1,000 cells) - ",
                              ds_use[i], note),
          lab.cex = 1.2, small.gap = 3, big.gap = 6
        )
      }
    }
  )
}


#####基因表达
# 4.5 所有发送者 -> 焦点细胞的 chord_gene
#     注意：参考代码这里没有按通路筛选，画的是全部显著 LR。
save_pdf(
  file.path(FIG_NUMBERED, "Figure4_Fig36_p4_5_all_to_glia.pdf"),
  width = 18, height = 8,
  {
    par(mfrow = c(1, 2), xpd = TRUE)
    for (i in seq_along(objects)) {
      netVisual_chord_gene(
        objects[[i]], targets.use = FOCAL_CELL,
        lab.cex = 0.6,
        title.name = paste0("Signaling to Glia - ", names(objects)[i])
      )
    }
  }
)

# 4.6 通路层级 chord_gene
save_pdf(
  file.path(FIG_NUMBERED, "Figure4_Fig37_p4_6_pathways_to_glia.pdf"),
  width = 18, height = 8,
  {
    par(mfrow = c(1, 2), xpd = TRUE)
    for (i in seq_along(objects)) {
      netVisual_chord_gene(
        objects[[i]], targets.use = FOCAL_CELL, slot.name = "netP",
        title.name = paste0("Pathways received by Glia - ", names(objects)[i]),
        legend.pos.x = 10
      )
    }
  }
)

####通路基因
for (pathway in PATHWAYS_SHOW) {
  pw_slug <- gsub("[^A-Za-z0-9]+", "_", pathway)
  pw_idx <- match(pathway, PATHWAYS_SHOW) - 1
  pw_short <- c("Slit-Robo signaling pathway" = "slit",
                "TGF beta signaling pathway" = "tgf",
                "WNT signaling pathway" = "wnt")[[pathway]]
  message("Part 4: ", pathway)

  p <- plotGeneExpression(
    merged,
    signaling = pathway,
    split.by = "datasets",
    type = "violin"
  )
  p <- p + plot_annotation(
    caption = paste0("Red: ", SPECIES[1], "   |   Blue: ", SPECIES[2]),
    theme = theme(plot.caption = element_text(hjust = 0.5, size = 10))
  )

  save_pdf(
    file.path(FIG_NUMBERED, sprintf("Figure4_Fig%02d_p4_7_%s_violin.pdf", 38 + pw_idx, pw_short)),
    width = 16, height = 7,
    print(p)
  )
}

# ---------------------------------------------------------------------------
# 4.8 LR 层级的 Glia 相关和弦图
#
# 这里不再复制 subset 目录里的现成 PDF，而是直接从 CellChat 对象重新计算：
#   1) 取 3.1a/3.1b 下游筛出的 20 个经典脑组织 LR；
#   2) 对每个 LR，取两个物种中 Glia 作为 source 或 target 的显著记录；
#   3) 用这些记录构建 source × target 概率矩阵；
#   4) 按“Glia -> other”和“other -> Glia”两个方向分别画 chord。
#
# 这样得到的图和 subset 分析口径一致，但不依赖 subset 目录是否存在。
# ---------------------------------------------------------------------------
selected_LR_info <- data.frame(
  LR = c(
    "SLI - SDC",
    "SEMA1A - PLEXA",
    "N - ALK",
    "MMP2 - SDC",
    "TIMP - PLEXA",
    "TIMP - ABL",
    "FAS1 - FAS1",
    "CADN2 - IF",
    "APPL - TSP5D",
    "GALPHAI - DOP2R",
    "SEMA2A - PLEXA",
    "DLP - DALLY",
    "WNT5 - FZ2",
    "WNT5 - ARR",
    "MAV - BABO",
    "GRK - EGFR",
    "PVF1 - PVR",
    "TIMP - MEW",
    "TIMP - SDC",
    "TIMP - MMP2"
  ),
  module = c(
    "Slit-Robo",
    "Semaphorin-Plexin",
    "Notch",
    "ECM-TIMP",
    "ECM-TIMP",
    "ECM-TIMP",
    "Adhesion",
    "Adhesion",
    "Synapse-APP",
    "Dopamine",
    "Semaphorin-Plexin",
    "WNT",
    "WNT",
    "WNT",
    "TGF-beta-BMP",
    "EGFR",
    "PVR-PDGF-VEGF",
    "ECM-TIMP",
    "ECM-TIMP",
    "ECM-TIMP"
  ),
  stringsAsFactors = FALSE
)

# 先确认这些 LR 在当前数据库里都存在，避免后面出现空图
missing_LR <- setdiff(selected_LR_info$LR, actual_lr)
if (length(missing_LR) > 0) {
  stop("以下 LR 不在数据库里: ", paste(missing_LR, collapse = ", "))
}

# 单 LR 的 source × target 概率矩阵
build_lr_matrix <- function(records, cell_types) {
  mat <- matrix(0, length(cell_types), length(cell_types),
                dimnames = list(cell_types, cell_types))
  for (k in seq_len(nrow(records))) {
    source_cell <- as.character(records$source[k])
    target_cell <- as.character(records$target[k])
    mat[source_cell, target_cell] <- mat[source_cell, target_cell] + records$prob[k]
  }
  mat
}

chord_dir <- FIG_NUMBERED
dir.create(chord_dir, recursive = TRUE, showWarnings = FALSE)

lr_summary_rows <- list()

for (i in seq_len(nrow(selected_LR_info))) {
  lr_name <- selected_LR_info$LR[i]
  module  <- selected_LR_info$module[i]
  lr_slug <- gsub("[^A-Za-z0-9]+", "_", lr_name)

  # 统计两个物种中该 LR 的 Glia 相关显著记录
  stats_rows <- list()
  for (sp in SPECIES) {
    comm_sp <- subsetCommunication(objects[[sp]])
    comm_sp <- comm_sp[comm_sp$interaction_name_2 == lr_name, , drop = FALSE]
    comm_sp <- comm_sp[comm_sp$source == FOCAL_CELL | comm_sp$target == FOCAL_CELL, , drop = FALSE]

    stats_rows[[sp]] <- data.frame(
      LR = lr_name,
      module = module,
      species = sp,
      n_records = nrow(comm_sp),
      n_out = sum(comm_sp$source == FOCAL_CELL),
      n_in = sum(comm_sp$target == FOCAL_CELL),
      stringsAsFactors = FALSE
    )
  }
  lr_stats <- bind_rows(stats_rows)

  n_fly <- lr_stats$n_records[lr_stats$species == "Drosophila"]
  n_mos <- lr_stats$n_records[lr_stats$species == "Mosquito"]

  if (n_fly > 0 && n_mos > 0) {
    category <- "shared"
  } else if (n_mos > 0) {
    category <- "mosquito-only"
  } else if (n_fly > 0) {
    category <- "fly-only"
  } else {
    category <- "no Glia signaling"
  }

  lr_summary_rows[[length(lr_summary_rows) + 1]] <- data.frame(
    LR = lr_name,
    module = module,
    category = category,
    Drosophila_records = n_fly,
    Drosophila_out = lr_stats$n_out[lr_stats$species == "Drosophila"],
    Drosophila_in = lr_stats$n_in[lr_stats$species == "Drosophila"],
    Mosquito_records = n_mos,
    Mosquito_out = lr_stats$n_out[lr_stats$species == "Mosquito"],
    Mosquito_in = lr_stats$n_in[lr_stats$species == "Mosquito"],
    stringsAsFactors = FALSE
  )

  # 组装该 LR 的页面：每个方向 × 每个物种一页
  pages <- list()
  for (sp in SPECIES) {
    comm_sp <- subsetCommunication(objects[[sp]])
    comm_sp <- comm_sp[comm_sp$interaction_name_2 == lr_name, , drop = FALSE]
    comm_sp <- comm_sp[comm_sp$source == FOCAL_CELL | comm_sp$target == FOCAL_CELL, , drop = FALSE]
    if (nrow(comm_sp) == 0) {
      next
    }

    cell_types <- levels(objects[[sp]]@idents)
    other_cells <- setdiff(cell_types, FOCAL_CELL)
    lr_matrix <- build_lr_matrix(comm_sp, cell_types)

    if (sum(comm_sp$source == FOCAL_CELL) > 0) {
      pages[[length(pages) + 1]] <- list(
        species = sp,
        direction = "Glia_to_other",
        n_records = sum(comm_sp$source == FOCAL_CELL),
        other_cells = other_cells,
        matrix = lr_matrix
      )
    }
    if (sum(comm_sp$target == FOCAL_CELL) > 0) {
      pages[[length(pages) + 1]] <- list(
        species = sp,
        direction = "other_to_Glia",
        n_records = sum(comm_sp$target == FOCAL_CELL),
        other_cells = other_cells,
        matrix = lr_matrix
      )
    }
  }

  if (length(pages) == 0) {
    next
  }

  save_pdf(
    file.path(chord_dir, sprintf("Figure4_Fig%02d_p4_8_%s_chord.pdf", 40 + i, tolower(lr_slug))),
    width = 8.5, height = 8.5,
    {
      for (page in pages) {
        par(mfrow = c(1, 1), mar = c(1, 1, 3, 1), xpd = TRUE)

        # 按方向把不需要的边置零：
        #   Glia -> other：只留 Glia 发出的边，去掉 Glia 自环；
        #   other -> Glia：只留进入 Glia 的边。
        matrix_dir <- page$matrix
        if (page$direction == "Glia_to_other") {
          matrix_dir[page$other_cells, ] <- 0
          matrix_dir[FOCAL_CELL, FOCAL_CELL] <- 0
          direction_label <- "Glia -> other cells"
        } else {
          matrix_dir[FOCAL_CELL, ] <- 0
          direction_label <- "other cells -> Glia"
        }

        if (sum(matrix_dir) == 0) {
          plot.new()
          title(main = paste0(lr_name, " | ", direction_label, " | ",
                              page$species, " (n=", page$n_records, ")"))
          text(0.5, 0.5, "only self-interaction; no cross-cell edge",
               cex = 0.9, col = "grey30")
        } else {
          netVisual_chord_cell(
            objects[[page$species]],
            net = matrix_dir,
            lab.cex = 1.0,
            small.gap = 3,
            big.gap = 6,
            title.name = paste0(lr_name, " | ", direction_label, " | ",
                                page$species, " (n=", page$n_records, ")")
          )
        }
      }
    }
  )
}

lr_summary_df <- bind_rows(lr_summary_rows)
write_csv_safe(
  lr_summary_df,
  file.path(TABLE_DIR, "Figure4_result07_LR_chord_summary.csv")
)

# 4.8b LR 类别 × 方向的汇总热图（对应 Figure 4C）
#     10 shared / 8 mosquito-only / 2 fly-only；数值 = 显著 LR records。
lr_heat_order <- c(
  # shared
  "CADN2 - IF", "FAS1 - FAS1", "GALPHAI - DOP2R", "MMP2 - SDC",
  "TIMP - ABL", "TIMP - PLEXA", "N - ALK", "SEMA1A - PLEXA",
  "SLI - SDC", "APPL - TSP5D",
  # mosquito-only
  "TIMP - MEW", "GRK - EGFR", "PVF1 - PVR", "SEMA2A - PLEXA",
  "MAV - BABO", "DLP - DALLY", "WNT5 - ARR", "WNT5 - FZ2",
  # fly-only
  "TIMP - MMP2", "TIMP - SDC"
)

lr_heat_df <- lr_summary_df %>%
  filter(LR %in% lr_heat_order) %>%
  mutate(
    category = factor(category, levels = c("shared", "mosquito-only", "fly-only")),
    LR = factor(LR, levels = rev(lr_heat_order))
  ) %>%
  select(LR, category, Drosophila_out, Drosophila_in, Mosquito_out, Mosquito_in) %>%
  pivot_longer(
    cols = c(Drosophila_out, Drosophila_in, Mosquito_out, Mosquito_in),
    names_to = "direction", values_to = "records"
  ) %>%
  mutate(
    direction = recode(
      direction,
      Drosophila_out = "Fly\nout", Drosophila_in = "Fly\nin",
      Mosquito_out = "Mosq\nout", Mosquito_in = "Mosq\nin"
    ),
    direction = factor(
      direction, levels = c("Fly\nout", "Fly\nin", "Mosq\nout", "Mosq\nin")
    )
  )

p_lr_heat <- ggplot(lr_heat_df, aes(x = direction, y = LR, fill = records)) +
  geom_tile(color = "white", linewidth = 1) +
  geom_text(
    aes(label = ifelse(records > 0, records, ""),
        color = records >= 4),
    size = 4.0, fontface = "bold"
  ) +
  scale_color_manual(values = c(`FALSE` = "grey20", `TRUE` = "white"), guide = "none") +
  geom_vline(xintercept = 2.5, linetype = "dashed", color = "grey30", linewidth = 0.7) +
  facet_grid(category ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_x_discrete(position = "top") +
  scale_fill_gradient(low = "#F7F7F7", high = "#B2182B", name = "LR records") +
  labs(
    title = "Selected Glia-related LR pairs: species and direction",
    subtitle = "10 shared, 8 mosquito-only, 2 fly-only; out = Glia as sender, in = Glia as receiver",
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    axis.text.x.top = element_text(face = "bold", size = 12, color = "black"),
    axis.text.y = element_text(size = 10.5, color = "black"),
    strip.background = element_rect(fill = "grey92", color = NA),
    strip.text.y = element_text(angle = 0, face = "bold", size = 10.5),
    strip.text.y.left = element_text(angle = 0, face = "bold", size = 10.5),
    plot.title = element_text(face = "bold", size = 15, hjust = 0),
    plot.subtitle = element_text(size = 10.5, color = "grey25"),
    legend.position = "right",
    legend.title = element_text(size = 10.5),
    legend.text = element_text(size = 9.5),
    plot.margin = margin(8, 18, 8, 8)
  )

save_gg(
  p_lr_heat,
  file.path(FIG_NUMBERED, "Figure4_Fig62_p4_10_LR_class_direction.pdf"),
  width = 13.5, height = 8
)

write_csv_safe(
  lr_heat_df %>%
    mutate(LR = as.character(LR), direction = as.character(direction)),
  file.path(TABLE_DIR, "Figure4_result21_LR_class_direction_long.csv")
)

message("4.8 完成：", nrow(selected_LR_info), " 个 LR 的和弦图在 ", chord_dir)

# ---------------------------------------------------------------------------
# 4.9 指定 LR 的配体/受体基因表达（合并 dot plot）
#
# 对应 subset/custom_LR_expression/customLR_expression_genes.pdf：
# 把 my_LR_order 涉及的 ligand + receptor 基因去重后，画在
# “9 类细胞 × 2 物种”的 dot plot 上；点大小 = 表达比例，颜色 = 基因内 z-score。
# ---------------------------------------------------------------------------
# 先整理每个 LR 的 ligand / receptor
gene_rows <- list()
for (lr_name in canonical_order) {
  lr_row <- lr_sig[lr_sig$interaction_name_2 == lr_name, , drop = FALSE][1, ]
  gene_rows[[length(gene_rows) + 1]] <- data.frame(
    LR = lr_name,
    role = "ligand",
    gene = as.character(lr_row$ligand),
    stringsAsFactors = FALSE
  )
  gene_rows[[length(gene_rows) + 1]] <- data.frame(
    LR = lr_name,
    role = "receptor",
    gene = as.character(lr_row$receptor),
    stringsAsFactors = FALSE
  )
}
gene_table <- bind_rows(gene_rows)
write_csv_safe(gene_table,
               file.path(TABLE_DIR, "Figure4_result08_customLR_gene_table.csv"))

all_genes <- unique(gene_table$gene)

# 计算每个物种 × 细胞类型 × 基因的平均表达和表达比例
expression_rows <- list()
for (sp in SPECIES) {
  object_sp <- objects[[sp]]
  genes_use <- intersect(all_genes, rownames(object_sp@data.signaling))
  if (length(genes_use) == 0) {
    next
  }

  expr_matrix <- as.matrix(object_sp@data.signaling[genes_use, , drop = FALSE])
  cell_labels <- as.character(object_sp@idents)

  for (gene_name in genes_use) {
    gene_values <- expr_matrix[gene_name, ]
    for (cell_type in idents) {
      values_ct <- gene_values[cell_labels == cell_type]
      expression_rows[[length(expression_rows) + 1]] <- data.frame(
        species = sp,
        celltype = cell_type,
        gene = gene_name,
        mean_expression = mean(values_ct, na.rm = TRUE),
        pct_expressing = 100 * mean(values_ct > 0, na.rm = TRUE),
        stringsAsFactors = FALSE
      )
    }
  }
}
expr_df <- bind_rows(expression_rows)

# 每个基因在“物种 × 细胞类型”间标准化，便于比较相对富集
expr_df <- expr_df %>%
  group_by(gene) %>%
  mutate(z = as.numeric(scale(mean_expression))) %>%
  ungroup() %>%
  mutate(z = ifelse(is.na(z), 0, z))

expr_df$gene <- factor(expr_df$gene, levels = rev(all_genes))
expr_df$celltype <- factor(expr_df$celltype, levels = idents)
expr_df$species <- factor(expr_df$species, levels = SPECIES)

p_expr <- ggplot(expr_df, aes(x = celltype, y = gene)) +
  geom_point(aes(size = pct_expressing, colour = z)) +
  geom_vline(xintercept = which(idents == FOCAL_CELL),
             linetype = "dashed", colour = "grey45", linewidth = 0.4) +
  facet_wrap(~species, nrow = 1) +
  scale_colour_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                         midpoint = 0, limits = c(-2, 2), oob = squish,
                         name = "Scaled mean\nexpression") +
  scale_size_continuous(range = c(0.3, 5), limits = c(0, 100),
                        name = "% expressing") +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "grey94", colour = NA),
    strip.text = element_text(face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    axis.text.y = element_text(size = 8)
  ) +
  labs(title = "Selected ligand-receptor genes",
       subtitle = "Dashed line = Glia; dot size = % expressing; colour = z-scored mean",
       x = NULL, y = NULL)

save_gg(
  p_expr,
  file.path(FIG_NUMBERED, "Figure4_Fig61_p4_9_selected_lr_expression.pdf"),
  width = 12,
  height = max(4, 0.32 * length(all_genes) + 2)
)
