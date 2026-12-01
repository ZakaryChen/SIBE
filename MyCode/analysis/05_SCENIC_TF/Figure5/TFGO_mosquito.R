# 补充用户 R 包路径
user_lib <- path.expand("~/R/x86_64-pc-linux-gnu-library/4.4")
if (dir.exists(user_lib)) .libPaths(unique(c(user_lib, .libPaths())))

# =====================================================================
# TF 靶基因功能富集（GO-BP + KEGG）
#
# 设计说明：
#   这是一条一次性分析流水线，每一步都依赖上一步的结果，
#   因此按"数据读取 → 靶基因集合构建 → 背景定义 → 富集 → 绘图"
#   从上到下顺序执行，中间变量全部留在全局环境里，便于随时查看。
#
# 5 个靶基因集合：
#   Shared_TF_shared_target       共有 TF 的共有靶基因（最保守）
#   Shared_TF_fly_specific_target 共有 TF 在果蝇中的特异靶基因（重连）
#   Shared_TF_mosquito_specific_target 共有 TF 在蚊子中的特异靶基因（重连）
#   Fly_only_TF_target            果蝇独有 TF 的全部靶基因
#   Mosquito_only_TF_target            蚊子独有 TF 的全部靶基因
# =====================================================================

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Dm.eg.db)
  library(AnnotationDbi)
  library(data.table)
  library(stringr)
  library(ggplot2)
  library(dplyr)
})

options(mc.cores = 1)

# ---------------------------------------------------------------------
# 0. 路径与参数
# ---------------------------------------------------------------------
# 直接 source _common.R 获取 DATASETS / OF_DIR / save_plot 等工具。
table_dir <- "/data/home/caojt/SIBE_2/final_verified/Figure5-TFGO_repro/tables"
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

# 9 个两物种共有的细胞群（来自 Figure5 RSS）
groups <- c(
  "Cholinergic", "GABAergic", "Glia", "Glutamatergic",
  "Kenyon", "Monoaminergic", "Neuropeptidergic", "Poxn", "Clock"
)

save_plot <- function(plot, stem, width, height) {
  ggplot2::ggsave(file.path(table_dir, paste0(stem, ".pdf")),
                  plot, width = width, height = height, units = "in")
  ggplot2::ggsave(file.path(table_dir, paste0(stem, ".png")),
                  plot, width = width, height = height, units = "in", dpi = 300)
}

min_genes    <- 5
max_set_size <- 500
scope_name   <- "All_shared_groups"

# ---------------------------------------------------------------------
# 1. 读取靶基因表（只保留表达矩阵里检测到的靶基因）
# ---------------------------------------------------------------------
fly_target_file <- "/data/home/caojt/SIBE_2/data-final/process/TF/TF_target_by_celltype_expressed_fly.csv"
mos_target_file <- "/data/home/caojt/SIBE_2/data-final/process/TF/TF_target_by_celltype_expressed_mosquito.csv"
if (!file.exists(fly_target_file)) stop("缺少文件: ", fly_target_file)
if (!file.exists(mos_target_file)) stop("缺少文件: ", mos_target_file)

fly_targets <- data.table::fread(fly_target_file, data.table = FALSE)
mos_targets <- data.table::fread(mos_target_file, data.table = FALSE)

# 只保留 Target_in_matrix == TRUE 的行；否则靶基因检测不到，做 ORA 没意义。
keep_expressed <- function(x) {
  as.logical(as.character(x[["Target_in_matrix"]]))
}
fly_targets <- fly_targets[
  fly_targets$Celltype %in% groups & keep_expressed(fly_targets),
  ,
  drop = FALSE
]
mos_targets <- mos_targets[
  mos_targets$Celltype %in% groups & keep_expressed(mos_targets),
  ,
  drop = FALSE
]

# ---------------------------------------------------------------------
# 2. 区分三种 TF：共有、果蝇独有、蚊子独有
# ---------------------------------------------------------------------
shared_tfs   <- sort(intersect(unique(fly_targets$TF), unique(mos_targets$TF)))
fly_only_tfs <- sort(setdiff(unique(fly_targets$TF), unique(mos_targets$TF)))
mos_only_tfs <- sort(setdiff(unique(mos_targets$TF), unique(fly_targets$TF)))

if (length(shared_tfs) == 0L) {
  stop("两物种没有共享的 TF（有表达靶基因的）")
}

message(
  "TF 数量：shared = ", length(shared_tfs),
  ", fly-only = ", length(fly_only_tfs),
  ", mos-only = ", length(mos_only_tfs)
)

# ---------------------------------------------------------------------
# 3. 在全部 9 个共同细胞群中合并 target，构建 5 个整体靶基因集合
# ---------------------------------------------------------------------
# 先得到每个 TF 在 9 个 group 中表达过的全部 target，再比较两物种。
fly_by_tf <- split(toupper(fly_targets$Target), fly_targets$TF)
mos_by_tf <- split(toupper(mos_targets$Target), mos_targets$TF)

shared_membership       <- list()
fly_specific_membership <- list()
mos_specific_membership <- list()

for (tf in shared_tfs) {
  fly_genes <- unique(fly_by_tf[[tf]])
  mos_genes <- unique(mos_by_tf[[tf]])
  if (is.null(fly_genes)) fly_genes <- character(0)
  if (is.null(mos_genes)) mos_genes <- character(0)
  
  shared_membership[[tf]]       <- intersect(fly_genes, mos_genes)
  fly_specific_membership[[tf]] <- setdiff(fly_genes, mos_genes)
  mos_specific_membership[[tf]] <- setdiff(mos_genes, fly_genes)
}

make_long <- function(x, set_name) {
  if (length(x) == 0L || sum(lengths(x)) == 0L) return(NULL)
  data.frame(
    Scope  = scope_name,
    Set    = set_name,
    TF     = rep(names(x), lengths(x)),
    Target = unlist(x, use.names = FALSE),
    stringsAsFactors = FALSE
  )
}

set_membership <- rbind(
  make_long(shared_membership,       "Shared_TF_shared_target"),
  make_long(fly_specific_membership, "Shared_TF_fly_specific_target"),
  make_long(mos_specific_membership, "Shared_TF_mosquito_specific_target")
)

fly_only_group <- fly_targets[fly_targets$TF %in% fly_only_tfs, , drop = FALSE]
mos_only_group <- mos_targets[mos_targets$TF %in% mos_only_tfs, , drop = FALSE]

if (nrow(fly_only_group) > 0L) {
  set_membership <- rbind(
    set_membership,
    data.frame(
      Scope  = scope_name,
      Set    = "Fly_only_TF_target",
      TF     = fly_only_group$TF,
      Target = toupper(fly_only_group$Target),
      stringsAsFactors = FALSE
    )
  )
}
if (nrow(mos_only_group) > 0L) {
  set_membership <- rbind(
    set_membership,
    data.frame(
      Scope  = scope_name,
      Set    = "Mosquito_only_TF_target",
      TF     = mos_only_group$TF,
      Target = toupper(mos_only_group$Target),
      stringsAsFactors = FALSE
    )
  )
}

target_membership <- set_membership
target_sets <- lapply(
  split(target_membership$Target, target_membership$Set),
  unique
)
write.csv(
  target_membership,
  file.path(table_dir, "14_tf_target_sets_long.csv"),
  row.names = FALSE
)

# ---------------------------------------------------------------------
# 4. 定义背景基因集与符号映射
# ---------------------------------------------------------------------
# 用"两物种共有同源基因"作为 universe，避免物种间基因数不同带来的偏倚；
# 同时把所有基因名统一成 Drosophila SYMBOL，因为 enrichGO / KEGG 都用 dme 注释。
target_universe <- unique(c(fly_targets$Target, mos_targets$Target))
shared_genes <- unique(toupper(trimws(target_universe)))
shared_genes <- shared_genes[shared_genes != ""]

# 构建"大写 → 标准 SYMBOL"的唯一映射表
valid_symbols <- AnnotationDbi::keys(org.Dm.eg.db, keytype = "SYMBOL")
symbol_map <- data.frame(
  upper  = toupper(valid_symbols),
  SYMBOL = valid_symbols,
  stringsAsFactors = FALSE
) %>%
  dplyr::group_by(upper) %>%
  dplyr::filter(dplyr::n() == 1) %>%
  dplyr::ungroup()

# 把任意大小写的基因名映射回标准 SYMBOL；映射不到返回 NA
map_symbols <- function(x) {
  x <- str_trim(as.character(x))
  symbol_map$SYMBOL[match(toupper(x), symbol_map$upper)]
}

# 映射 + 去 NA + 去重；返回干净的 SYMBOL 向量
map_symbols_unique <- function(x) {
  mapped <- map_symbols(x)
  unique(mapped[!is.na(mapped) & mapped != ""])
}

# universe（SYMBOL 版）与 universe（ENTREZ 版），KEGG 需要后者
universe_symbols <- map_symbols_unique(shared_genes)
universe_entrez <- AnnotationDbi::select(
  org.Dm.eg.db,
  keys    = universe_symbols,
  columns = "ENTREZID",
  keytype = "SYMBOL"
)$ENTREZID
universe_entrez <- unique(universe_entrez[!is.na(universe_entrez)])

message(
  "背景基因数：SYMBOL = ", length(universe_symbols),
  ", ENTREZ = ", length(universe_entrez)
)

# ---------------------------------------------------------------------
# 5. 读取本地 KEGG dme 注释表（离线、可复现）
# ---------------------------------------------------------------------
kegg_dir <- "/data/home/caojt/SIBE_2/enrich_codex/KEGGdb"
kegg_terms <- list(
  term2gene = read.csv(
    file.path(kegg_dir, "KEGG_dme_term2gene.csv"),
    stringsAsFactors = FALSE
  ),
  term2name = read.csv(
    file.path(kegg_dir, "KEGG_dme_term2name.csv"),
    stringsAsFactors = FALSE
  )
)

# ---------------------------------------------------------------------
# 6. 区室偏倚过滤规则
# ---------------------------------------------------------------------
# 与 04.Enrich 最终图一致：排除核质、核糖体、线粒体、翻译、RNA/DNA 加工等
# 容易受 scRNA/snRNA 建库方式影响的条目。
# 与 Figure3 功能富集使用的 pathway_exclude 完全一致：
# 只排除 RNA/翻译、能量代谢/线粒体相关 term，不再额外排除细胞核、细胞周期、
# 蛋白酶体、泛素化等通用条目。
pathway_exclude <- paste(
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
strict_pattern <- pathway_exclude

is_non_compartment <- function(description) {
  !grepl(strict_pattern, description, ignore.case = TRUE)
}

# ---------------------------------------------------------------------
# 7. 富集辅助：GO-BP 与 KEGG 各一个函数
# ---------------------------------------------------------------------
# 这两个函数职责独立、都要被"9 个细胞群 × 5 个集合"反复调用，
# 是"确实有复用价值"的封装，保留。
# 统一构建诊断表的一行，便于排查"为什么某组没结果"
make_diag <- function(scope, set_name, collection, input_n, background_n,
                      tested_n = 0L, significant_n = 0L) {
  data.frame(
    Scope            = scope,
    Set              = set_name,
    Collection       = collection,
    InputGeneN       = input_n,
    BackgroundN      = background_n,
    TestedTerms      = tested_n,
    SignificantTerms = significant_n,
    stringsAsFactors = FALSE
  )
}

# GO-BP 富集：提前返回处理"基因数不够 / 富集失败 / 无结果"三种情况
enrich_go_bp <- function(genes, scope, set_name) {
  genes <- intersect(genes, universe_symbols)
  
  if (length(genes) < min_genes) {
    return(list(result = NULL, diag = make_diag(
      scope, set_name, "GO_BP",
      length(genes), length(universe_symbols)
    )))
  }
  
  ego <- tryCatch(
    clusterProfiler::enrichGO(
      gene          = genes,
      universe      = universe_symbols,
      OrgDb         = org.Dm.eg.db,
      keyType       = "SYMBOL",
      ont           = "BP",
      pAdjustMethod = "BH",
      pvalueCutoff  = 1,
      qvalueCutoff  = 1,
      readable      = TRUE,
      minGSSize     = min_genes,
      maxGSSize     = max_set_size
    ),
    error = function(e) NULL
  )
  
  if (is.null(ego)) {
    return(list(result = NULL, diag = make_diag(
      scope, set_name, "GO_BP",
      length(genes), length(universe_symbols)
    )))
  }
  
  full <- as.data.frame(ego)
  if (nrow(full) == 0L) {
    return(list(result = NULL, diag = make_diag(
      scope, set_name, "GO_BP",
      length(genes), length(universe_symbols)
    )))
  }
  
  full$Scope       <- scope
  full$Set         <- set_name
  full$Collection  <- "GO_BP"
  full$InputGeneN  <- length(genes)
  full$BackgroundN <- length(universe_symbols)
  
  # 先过滤区室偏倚条目，再按名义 p < 0.05 取显著
  full <- full[is_non_compartment(full$Description), , drop = FALSE]
  sig  <- full[full$pvalue < 0.05, , drop = FALSE]
  
  list(
    result = sig,
    diag   = make_diag(
      scope, set_name, "GO_BP",
      length(genes), length(universe_symbols),
      nrow(full), nrow(sig)
    )
  )
}

# KEGG 富集：KEGG 需要 ENTREZID，先 SYMBOL → ENTREZID，再取背景交集
enrich_kegg <- function(genes, scope, set_name) {
  genes <- intersect(genes, universe_symbols)
  
  if (length(genes) < min_genes) {
    return(list(result = NULL, diag = make_diag(
      scope, set_name, "KEGG",
      length(genes), length(universe_entrez)
    )))
  }
  
  gene_map <- tryCatch(
    AnnotationDbi::select(
      org.Dm.eg.db,
      keys    = genes,
      columns = "ENTREZID",
      keytype = "SYMBOL"
    ),
    error = function(e) NULL
  )
  
  if (is.null(gene_map)) {
    return(list(result = NULL, diag = make_diag(
      scope, set_name, "KEGG",
      0, length(universe_entrez)
    )))
  }
  
  genes_entrez <- intersect(
    unique(gene_map$ENTREZID[!is.na(gene_map$ENTREZID)]),
    universe_entrez
  )
  
  if (length(genes_entrez) < min_genes) {
    return(list(result = NULL, diag = make_diag(
      scope, set_name, "KEGG",
      length(genes_entrez), length(universe_entrez)
    )))
  }
  
  ekegg <- tryCatch(
    clusterProfiler::enricher(
      gene          = genes_entrez,
      universe      = universe_entrez,
      TERM2GENE     = kegg_terms$term2gene,
      TERM2NAME     = kegg_terms$term2name,
      pAdjustMethod = "BH",
      pvalueCutoff  = 1,
      qvalueCutoff  = 1,
      minGSSize     = min_genes,
      maxGSSize     = max_set_size
    ),
    error = function(e) NULL
  )
  
  if (is.null(ekegg)) {
    return(list(result = NULL, diag = make_diag(
      scope, set_name, "KEGG",
      length(genes_entrez), length(universe_entrez)
    )))
  }
  
  full <- as.data.frame(ekegg)
  if (nrow(full) == 0L) {
    return(list(result = NULL, diag = make_diag(
      scope, set_name, "KEGG",
      length(genes_entrez), length(universe_entrez)
    )))
  }
  
  full$Scope       <- scope
  full$Set         <- set_name
  full$Collection  <- "KEGG"
  full$InputGeneN  <- length(genes_entrez)
  full$BackgroundN <- length(universe_entrez)
  
  full <- full[is_non_compartment(full$Description), , drop = FALSE]
  sig  <- full[full$pvalue < 0.05, , drop = FALSE]
  
  list(
    result = sig,
    diag   = make_diag(
      scope, set_name, "KEGG",
      length(genes_entrez), length(universe_entrez),
      nrow(full), nrow(sig)
    )
  )
}

# ---------------------------------------------------------------------
# 8. 对整体 5 个集合跑富集
# ---------------------------------------------------------------------
go_results       <- list()
go_diagnostics   <- list()
kegg_results     <- list()
kegg_diagnostics <- list()

for (set_name in names(target_sets)) {
  genes <- map_symbols_unique(target_sets[[set_name]])
  
  # GO-BP
  one_go <- enrich_go_bp(genes, scope_name, set_name)
  go_diagnostics[[length(go_diagnostics) + 1]] <- one_go$diag
  if (!is.null(one_go$result) && nrow(one_go$result) > 0L) {
    go_results[[length(go_results) + 1]] <- one_go$result
  }
  
  # KEGG
  one_kegg <- enrich_kegg(genes, scope_name, set_name)
  kegg_diagnostics[[length(kegg_diagnostics) + 1]] <- one_kegg$diag
  if (!is.null(one_kegg$result) && nrow(one_kegg$result) > 0L) {
    kegg_results[[length(kegg_results) + 1]] <- one_kegg$result
  }
}

go_all    <- dplyr::bind_rows(go_results)
kegg_all  <- dplyr::bind_rows(kegg_results)
go_diag   <- dplyr::bind_rows(go_diagnostics)
kegg_diag <- dplyr::bind_rows(kegg_diagnostics)

# 这两行是给你在控制台直接看的：输入 go_all 或 kegg_all 即可浏览结果
message("GO-BP 显著条目总数：", nrow(go_all))
message("KEGG 显著条目总数：", nrow(kegg_all))

# ---------------------------------------------------------------------
# 9. 写出结果表
# ---------------------------------------------------------------------
write.csv(
  go_all,
  file.path(table_dir, "14_tf_target_GO_significant.csv"),
  row.names = FALSE
)
write.csv(
  kegg_all,
  file.path(table_dir, "14_tf_target_KEGG_significant.csv"),
  row.names = FALSE
)
write.csv(
  rbind(go_diag, kegg_diag),
  file.path(table_dir, "14_tf_target_enrichment_diagnostics.csv"),
  row.names = FALSE
)

# ---------------------------------------------------------------------
# 10. 整体靶基因集合大小摘要表 + 条形图
# ---------------------------------------------------------------------
set_summary <- dplyr::bind_rows(lapply(names(target_sets), function(set_name) {
  raw_targets    <- unique(target_sets[[set_name]])
  mapped_targets <- intersect(
    map_symbols_unique(raw_targets),
    universe_symbols
  )
  data.frame(
    Scope            = scope_name,
    Set              = set_name,
    n_targets_raw    = length(raw_targets),
    n_targets_mapped = length(mapped_targets),
    stringsAsFactors = FALSE
  )
})) %>%
  dplyr::mutate(
    Set = factor(
      Set,
      levels = c(
        "Shared_TF_shared_target",
        "Shared_TF_fly_specific_target",
        "Shared_TF_mosquito_specific_target",
        "Fly_only_TF_target",
        "Mosquito_only_TF_target"
      )
    )
  )

write.csv(
  set_summary,
  file.path(table_dir, "14_tf_target_set_summary.csv"),
  row.names = FALSE
)

p_set <- ggplot(
  set_summary,
  aes(x = Set, y = n_targets_mapped, fill = Set)
) +
  geom_col(width = 0.7, show.legend = FALSE) +
  geom_text(aes(label = n_targets_mapped), hjust = -0.2, size = 3) +
  coord_flip() +
  scale_fill_manual(
    values = c(
      Shared_TF_shared_target = "#4C72B0",
      Shared_TF_fly_specific_target = "#2C7FB8",
      Shared_TF_mosquito_specific_target = "#D98E04",
      Fly_only_TF_target = "#7FB069",
      Mosquito_only_TF_target = "#E07A5F"
    )
  ) +
  theme_bw(base_size = 9) +
  theme(
    panel.grid  = element_blank(),
    plot.title  = element_text(face = "bold")
  ) +
  labs(
    x = NULL,
    y = NULL,
    title    = "TF target-set sizes (all shared groups)",
    subtitle = "Unique expressed targets after mapping to target background"
  )
save_plot(p_set, "14_tf_target_set_summary", 8.5, 4.5)

# ---------------------------------------------------------------------
# 11. 富集结果气泡图（每个 Set 取最显著 top 10）
# ---------------------------------------------------------------------

plot_enrichment <- function(data, collection_label, stem) {
  if (nrow(data) == 0L) {
    message("没有显著条目：", collection_label, "，跳过绘图")
    return(invisible(NULL))
  }
  
  selected <- data %>%
    dplyr::group_by(Set, Description) %>%
    dplyr::summarise(min_p = min(pvalue), .groups = "drop") %>%
    dplyr::group_by(Set) %>%
    dplyr::arrange(min_p, .by_group = TRUE) %>%
    dplyr::slice_head(n = 10) %>%
    dplyr::ungroup()
  
  top_table <- data %>%
    dplyr::group_by(Set, Description) %>%
    dplyr::summarise(
      min_p        = min(pvalue),
      min_p_adjust = min(p.adjust),
      max_count    = max(Count),
      .groups      = "drop"
    ) %>%
    dplyr::group_by(Set) %>%
    dplyr::arrange(min_p, .by_group = TRUE) %>%
    dplyr::slice_head(n = 10) %>%
    dplyr::ungroup()
  
  write.csv(
    top_table,
    file.path(
      table_dir,
      paste0(
        "14_tf_target_",
        gsub("[^A-Za-z0-9]+", "_", collection_label),
        "_top10.csv"
      )
    ),
    row.names = FALSE
  )
  
  plot_data <- data %>%
    dplyr::inner_join(selected, by = c("Set", "Description")) %>%
    dplyr::mutate(
      # 将 KEGG 的 dme 编号转成标准通路名
      Description = dplyr::recode(
        Description,
        "dme04711" = "Circadian entrainment",
        "dme00511" = "Other glycan degradation",
        "dme00790" = "Folate biosynthesis",
        "dme04512" = "ECM-receptor interaction"
      ),
      # 换行处理
      Term  = stringr::str_wrap(Description, 30),
      Set_label = stringr::str_wrap(gsub("_", " ", as.character(Set)), 18),
      Set_label = factor(
        Set_label,
        levels = stringr::str_wrap(c(
          "Fly only TF target",
          "Mosquito only TF target",
          "Shared TF shared target",
          "Shared TF fly specific target",
          "Shared TF mosquito specific target"
        ), 18)
      )
    )
  
  p <- ggplot(
    plot_data,
    aes(x = 1, y = Term, size = Count, colour = -log10(pvalue))
  ) +
    geom_point() +
    facet_wrap(~ Set_label, scales = "free_y", ncol = 5) +
    scale_colour_gradient(low = "#FDBF6F", high = "#B2182B",
                          name = "-log10(P)") +
    scale_size_continuous(name = "Target genes", range = c(2, 5)) +
    scale_x_continuous(limits = c(0.5, 1.5), breaks = NULL) +
    theme_bw(base_size = 8) +
    theme(
      axis.text.x       = element_blank(),
      axis.ticks.x      = element_blank(),
      panel.grid        = element_blank(),
      plot.title        = element_text(face = "bold"),
      legend.position   = "bottom",
      legend.box        = "horizontal",
      strip.background  = element_blank(),
      strip.text        = element_text(face = "bold", size = 6, colour = "black"),
      strip.clip        = "off",
      
      panel.border      = element_rect(colour = "black", fill = NA, linewidth = 0.5),
      plot.margin       = margin(t = 5, r = 20, b = 5, l = 5, unit = "pt")
    ) +
    labs(
      x = NULL,
      y = NULL,
      title    = paste0(collection_label, " enrichment of TF target sets"),
      subtitle = "Top 10 terms per target set (or all available); nominal P < 0.05"
    )
  
  save_plot(
    p,
    stem,
    width  = 10,
    height = 4
  )
}

plot_enrichment(go_all,   "GO-BP", "14_tf_target_GO_BP_enrichment")
plot_enrichment(kegg_all, "KEGG",  "14_tf_target_KEGG_enrichment")

message("TF 靶基因富集完成，结果已写入 ", table_dir)
