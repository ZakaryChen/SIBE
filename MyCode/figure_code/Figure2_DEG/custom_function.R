#### Construct_metacells ----
cat_construct_metacells <-
  function(seurat_obj,
           k,
           name,
           min_cells = 50,
           max_shared = 10,
           assay = "RNA") {
    if ("cell_type" %in% colnames(seurat_obj@meta.data) &
        "donor" %in% colnames(seurat_obj@meta.data)) {
      set.seed(717)
      #### Set up Seurat object for WGCNA ----
      seurat_obj <- hdWGCNA::SetupForWGCNA(
        seurat_obj,
        gene_select = "fraction",
        # the gene selection approach
        fraction = 0.05,
        # fraction of cells that a gene needs to be expressed in order to be included
        wgcna_name = name # the name of the hdWGCNA experiment
      )
      
      #### Construct metacells ----
      # construct metacells  in each group
      seurat_obj <- hdWGCNA::MetacellsByGroups(
        seurat_obj = seurat_obj,
        group.by = c("cell_type", "donor"),
        # specify the columns in seurat_obj@meta.data to group by
        k = k,
        min_cells = min_cells,
        max_shared = max_shared,
        mode = "sum",
        assay = assay,
        # nearest-neighbors parameter
        ident.group = "cell_type" # set the Idents of the metacell seurat object
      )
      # normalize metacell expression matrix:
      seurat_obj <- hdWGCNA::NormalizeMetacells(seurat_obj)
      return(seurat_obj)
    }
    stop(
      "The column name of cell_type or donor does not exist in the meta.data of your Seurat object, please add it!"
    )
  }
#### Correlation ----
compute_correlation <-
  function(adata,
           feature_x,
           feature_y,
           method = "pearson",
           orientation = "column") {
    # 按照列的方向做
    if (orientation == "column") {
      cor.test.res <-
        cor.test(adata[, feature_x],
                 adata[, feature_y],
                 method = method)
      p.value <- cor.test.res$p.value
      estimate <- cor.test.res$estimate
      return(
        data.frame(
          feature_x = feature_x,
          feature_y = feature_y,
          p_value = p.value,
          estimate = estimate,
          num = nrow(adata),
          method = method
        )
      )
    }
    # 按照行的方向做
    if (orientation == "row") {
      cor.test.res <-
        cor.test(as.numeric(adata[feature_x,]),
                 as.numeric(adata[feature_y,]),
                 method = method)
      p.value <- cor.test.res$p.value
      estimate <- cor.test.res$estimate
      return(
        data.frame(
          feature_x = feature_x,
          feature_y = feature_y,
          p_value = p.value,
          estimate = estimate,
          num = ncol(adata),
          method = method
        )
      )
    }
  }

cat_correlation <- function(seurat_obj,
                            feature_x,
                            feature_y = NULL,
                            cell_types = NULL,
                            score_method = "aucell",
                            correlation_method = "pearson",
                            species = "human",
                            ncores = 10,
                            outdir = NULL) {
  if (!is.null(cell_types) & length(cell_types) == 1) {
    seurat_obj <- subset(seurat_obj, cell_type %in% cell_types)
  }
  data_matrix <-
    as.data.frame(Seurat::GetAssayData(seurat_obj, slot = "data", assay = "RNA"))
  # 计算features与feature_y的相关性
  if (all(feature_y %in% rownames(seurat_obj)) &
      length(feature_y) >= 10) {
    temp_adata <- tidyr::crossing(feature_x, feature_y)
    x <- temp_adata$feature_x
    y <- temp_adata$feature_y
    library(foreach)
    library(doSNOW)
    library(tcltk)
    cls <- makeSOCKcluster(ncores)
    registerDoSNOW(cls)
    pb <- txtProgressBar(max = length(x),
                         style = 3,
                         char = "*")
    progress <- function(n) {
      setTxtProgressBar(pb, n)
    }
    opts <- list(progress = progress)
    genes_cor_res <- foreach(
      x = x,
      y = y,
      .combine = "rbind",
      .export = "compute_correlation",
      .packages = c("stats", "base", "sp"),
      .options.snow = opts
    ) %dopar% compute_correlation(
      adata = data_matrix,
      feature_x = x,
      feature_y = y,
      method = correlation_method,
      orientation = "row"
    )
    close(pb)
    stopCluster(cls)
    return(genes_cor_res)
  } else if (length(feature_y) == 1) {
    # 计算features与通路打分的相关性
    if (feature_y != "proportions") {
      scores_matrix <-
        cat_score(
          seurat_obj,
          category = feature_y,
          method = score_method,
          species = species,
          ncores = ncores
        )
      if (!is.null(outdir)) {
        colnames(x = scores_matrix) <-
          gsub(
            pattern = "\\.",
            replacement = "#",
            x = colnames(x = scores_matrix)
          )
        saveRDS(scores_matrix, file.path(outdir, paste0(feature_y, ".scores.rds")))
      }
      data_matrix <- data_matrix[feature_x,]
      if (any(grepl(pattern = "#", x = colnames(data_matrix))) ||
          any(grepl(pattern = "#", x = rownames(scores_matrix)))) {
        warning(
          "Cell id cannot have hashtag ('#'), replacing with dot ('.')",
          call. = FALSE,
          immediate. = TRUE
        )
        colnames(x = data_matrix) <-
          gsub(
            pattern = "#",
            replacement = "\\.",
            x = colnames(x = data_matrix)
          )
        colnames(x = scores_matrix) <- gsub(
          pattern = "#",
          replacement = "\\.",
          x = colnames(x = scores_matrix)
        )
      }
      if (identical(colnames(data_matrix), colnames(scores_matrix))) {
        data_matrix <- rbind(data_matrix, scores_matrix)
        feature_y <- rownames(scores_matrix)
        temp_adata <- tidyr::crossing(feature_x, feature_y)
        x <- temp_adata$feature_x
        y <- temp_adata$feature_y
        library(foreach)
        library(doSNOW)
        library(tcltk)
        cls <- makeSOCKcluster(ncores)
        registerDoSNOW(cls)
        pb <- txtProgressBar(max = length(x),
                             style = 3,
                             char = "*")
        progress <- function(n) {
          setTxtProgressBar(pb, n)
        }
        opts <- list(progress = progress)
        scores_cor_res <- foreach(
          x = x,
          y = y,
          .combine = "rbind",
          .export = "compute_correlation",
          .packages = c("stats", "base", "sp"),
          .options.snow = opts
        ) %dopar% compute_correlation(
          adata = data_matrix,
          feature_x = x,
          feature_y = y,
          method = correlation_method,
          orientation = "row"
        )
        close(pb)
        stopCluster(cls)
        return(scores_cor_res)
      }
    }
    if (feature_y == "proportions" & !is.null(cell_types)) {
      x_cell <- cell_types[1]
      y_cell <- cell_types[-1]
      
      x_data <-
        AverageExpression(
          subset(seurat_obj, cell_type == x_cell),
          assays = "RNA",
          slot = "data",
          group.by = "donor",
          features = feature_x
        )[["RNA"]]
      x_data <- as.data.frame(x_data)
      sub_seurat_obj <- subset(seurat_obj, cell_type %in% y_cell)
      
      if (length(y_cell) == 1) {
        y_data <- as.data.frame.matrix(prop.table(
          table(sub_seurat_obj$cell_type, sub_seurat_obj$donor),
          margin = 1
        ))
      } else {
        y_data <- as.data.frame.matrix(prop.table(
          table(sub_seurat_obj$cell_type, sub_seurat_obj$donor),
          margin = 2
        ))
      }
      
      if (identical(colnames(x_data), colnames(y_data))) {
        adata <- rbind(x_data, y_data)
        if (!is.null(outdir)) {
          saveRDS(adata, file.path(outdir, paste0(feature_y, ".data.rds")))
        }
        feature_y <- rownames(y_data)
        temp_adata <- tidyr::crossing(feature_x, feature_y)
        x <- temp_adata$feature_x
        y <- temp_adata$feature_y
        
        cell_prop_cor_res <- foreach(
          x = x,
          y = y,
          .combine = "rbind",
          .export = "compute_correlation",
          .packages = c("stats", "base", "sp")
        ) %do% compute_correlation(
          adata = adata,
          feature_x = x,
          feature_y = y,
          method = correlation_method,
          orientation = "row"
        )
        cell_prop_cor_res$feature_x <- paste0(x_cell, "_", x)
        return(cell_prop_cor_res)
      }
    }
  }
}

#### Score ----
cat_score <-
  function(object,
           category,
           method = "aucell",
           species = "human",
           ncores = 10) {
    # 提取data expr
    if (class(object)[1] == "Seurat") {
      data_matrix <-
        as.matrix(Seurat::GetAssayData(object, assay = "RNA", slot = "data"))
    } else {
      data_matrix <- as.matrix(object)
    }
    
    # 基因集
    collections <- msigdbr::msigdbr_collections()
    gs_cat <- names(table(collections$gs_cat))
    gs_subcat <- names(table(collections$gs_subcat))[-1]
    if (all(category %in% gs_cat)) {
      gene_sets <- map_dfr(category, function(x) {
        msigdbr::msigdbr(species = species,
                         category = x) |>
          dplyr::select(gs_name, gene_symbol)
      })
    } else if (all(category %in% gs_subcat)) {
      gene_sets <- map_dfr(category, function(x) {
        msigdbr::msigdbr(species = species,
                         subcategory = x) |>
          dplyr::select(gs_name, gene_symbol)
      })
    } else {
      stop("The category name is wrong!")
    }
    gene_sets <- split(gene_sets$gene_symbol, gene_sets$gs_name)
    
    # AUCell
    if (method == "aucell") {
      cells_rankings <-
        AUCell::AUCell_buildRankings(data_matrix,
                                     nCores = ncores,
                                     plotStats = F)
      cells_AUC <- AUCell::AUCell_calcAUC(gene_sets, cells_rankings)
      score_adata <- data.frame(AUCell::getAUC(cells_AUC))
    }
    
    # ssGSEA
    if (method == "ssgsea") {
      score_adata <-
        GSVA::gsva(
          data_matrix,
          gene_sets,
          method = c("ssgsea"),
          kcdf = c("Gaussian"),
          parallel.sz = ncores
        )
      score_adata <- data.frame(score_adata)
    }
    
    # GSVA
    if (method == "gsva") {
      score_adata <-
        GSVA::gsva(
          data_matrix,
          gene_sets,
          method = c("gsva"),
          kcdf = c("Gaussian"),
          parallel.sz = ncores
        )
      score_adata <- data.frame(score_adata)
    }
    return(score_adata)
  }

# #### Differentially expressed gene analysis ----
cat_deg <- function(seurat_obj,
                    group_by,
                    control_group,
                    treatment_group,
                    cell_types = NULL,
                    test_use = "wilcox",
                    min_pct = 0.1,
                    logfc_threshold = 0.25,
                    mode = "zero",
                    ncores = NULL) {
  if (is.null(cell_types)) {
    cell_types <- names(table(seurat_obj$cell_type))
  }
  temp_adata <- tidyr::crossing(group_by, cell_types)
  colnames(temp_adata) <-
    c("selected_feature", "selected_cell_type")
  if (!is.null(ncores)) {
    if (ncores == "auto") {
      ncores <- nrow(temp_adata)
      message(paste0(ncores, " cores will be used for computation"))
    }
  }
  # 按照基因阳性阴性进行差异分析
  if (all(group_by %in% rownames(seurat_obj))) {
    if (!is.null(ncores)) {
      library(future)
      plan(multisession, workers = ncores)
    }
    res <- temp_adata |>
      furrr::future_pmap_dfr(
        .options = furrr::furrr_options(seed = 717),
        .f = function(selected_feature,
                      selected_cell_type) {
          print(c(selected_feature, selected_cell_type))
          sub_seurat_obj <-
            subset(seurat_obj, cell_type %in% selected_cell_type)
          expr <- sub_seurat_obj |>
            GetAssayData(assay = "RNA", slot = "counts")
          if (mode == "median") {
            cut_value <- median(expr[selected_feature, ])
          }
          if (mode == "zero") {
            cut_value <- 0
          }
          if (min(table(expr[selected_feature, ] > cut_value)) >= 3) {
            sub_seurat_obj[[paste0(selected_feature, "_group")]] <-
              if_else(expr[selected_feature,] > cut_value,
                      "positive", "negative")
            # 2. 计算差异基因
            library(future)
            plan(multisession, workers = 4)
            temp_deg <- FindMarkers(
              sub_seurat_obj,
              ident.1 = "positive",
              ident.2 = "negative",
              group.by = paste0(selected_feature, "_group"),
              min.pct = min_pct,
              logfc.threshold = logfc_threshold,
              test.use = test_use
            )
            # plan(sequential)
            temp_deg$change <- ifelse(
              temp_deg$p_val <= 0.05 & abs(temp_deg$avg_log2FC) >= 0.25,
              ifelse(
                temp_deg$avg_log2FC >= 0.25,
                "Upregulated",
                "Downregulated"
              ),
              "Stable"
            )
            temp_deg$gene <- rownames(temp_deg)
            rownames(temp_deg) <- NULL
            temp_deg$cell_type <- selected_cell_type
            temp_deg$group <- selected_feature
            return(temp_deg)
          }
        }
      )
    if (!is.null(ncores)) {
      plan(sequential)
    }
    return(res)
  }
  # 按照meta中的信息来
  if (group_by %in% colnames(seurat_obj@meta.data)) {
    if (!is.null(ncores)) {
      library(future)
      plan(multisession, workers = ncores)
    }
    res <- temp_adata$selected_cell_type |>
      furrr::future_map_dfr(
        .options = furrr::furrr_options(seed = 717),
        .f = function(selected_cell_type) {
          sub_seurat_obj <-
            subset(seurat_obj, cell_type %in% selected_cell_type)
          expr <- sub_seurat_obj |>
            GetAssayData(assay = "RNA", slot = "counts")
          # 2. 计算差异基因
          library(future)
          plan(multisession, workers = 4)
          temp_deg <- FindMarkers(
            sub_seurat_obj,
            ident.1 = treatment_group,
            ident.2 = control_group,
            group.by = group_by,
            min.pct = min_pct,
            logfc.threshold = logfc_threshold,
            test.use = test_use
          )
          # plan(sequential)
          temp_deg$change <- ifelse(
            temp_deg$p_val <= 0.05 & abs(temp_deg$avg_log2FC) >= 0.25,
            ifelse(
              temp_deg$avg_log2FC >= 0.25,
              "Upregulated",
              "Downregulated"
            ),
            "Stable"
          )
          temp_deg$gene <- rownames(temp_deg)
          rownames(temp_deg) <- NULL
          temp_deg$cell_type <- selected_cell_type
          temp_deg$group <- group_by
          return(temp_deg)
        }
      )
    if (!is.null(ncores)) {
      plan(sequential)
    }
    return(res)
  }
}

#### GSEA ----
cat_gsea <- function(adata,
                     arrange_by = "avg_log2FC",
                     gene_name = "gene",
                     category,
                     species = "human") {
  # 基因集
  collections <- msigdbr::msigdbr_collections()
  gs_cat <- names(table(collections$gs_cat))
  gs_subcat <- names(table(collections$gs_subcat))[-1]
  if (all(category %in% gs_cat)) {
    gene_sets <- map_dfr(category, function(x) {
      msigdbr::msigdbr(species = species,
                       category = x) |>
        dplyr::select(gs_name, gene_symbol)
    })
  } else if (all(category %in% gs_subcat)) {
    gene_sets <- map_dfr(category, function(x) {
      msigdbr::msigdbr(species = species,
                       subcategory = x) |>
        dplyr::select(gs_name, gene_symbol)
    })
  } else {
    stop("The category name is wrong!")
  }
  gene_list <- adata[[arrange_by]]
  names(gene_list) <- adata[[gene_name]]
  gene_list <- sort(gene_list, decreasing = T)
  # print(table(gene_list == 0))
  gene_list <- gene_list[gene_list != 0]
  # print(table(gene_list == 0))
  egmt <- clusterProfiler::GSEA(
    gene_list,
    TERM2GENE = gene_sets,
    # minGSSize = 1,
    pvalueCutoff = 1,
    eps = 0,
    seed = 717
  )
  return(egmt)
}

#### Function enrich ----
cat_enrich <- function(adata,
                       dbs = c('GO_Biological_Process_2021',
                               'KEGG_2021_Human',
                               "MSigDB_Hallmark_2020"),
                       gene = "gene",
                       avg_log2FC = "avg_log2FC",
                       cut_avg_log2FC = 0.25,
                       p_val = "p_val",
                       cut_p_val = 0.05,
                       group_by = NULL) {
  library(enrichR)
  # 1. 基因list
  if (is.character(adata)) {
    enriched <-
      enrichr(adata, dbs)
    enriched <- map_df(dbs, function(x) {
      temp <- enriched[[x]]
      if (!is.null(temp)) {
        if (nrow(temp) > 0) {
          temp$dbs <- x
          return(temp)
        }
      }
    })
    return(enriched)
  }
  # 2. data.frame
  if (is.data.frame(adata)) {
    adata <- adata[, c(gene, avg_log2FC, p_val)]
    colnames(adata) <- c(gene, avg_log2FC, p_val)
    adata$change <- ifelse(
      adata$p_val <= cut_p_val & abs(adata$avg_log2FC) >= cut_avg_log2FC,
      ifelse(
        adata$avg_log2FC >= cut_avg_log2FC,
        "Upregulated",
        "Downregulated"
      ),
      "Stable"
    )
    temp_res <-
      map_dfr(c("Upregulated", "Downregulated"), function(change) {
        enriched <- enrichr(adata[adata$change == change,]$gene, dbs)
        enriched <- map_df(dbs, function(x) {
          temp <- enriched[[x]]
          if (!is.null(temp)) {
            if (nrow(temp) > 0) {
              temp$dbs <- x
              return(temp)
            }
          }
        })
        enriched$change <- change
        return(enriched)
      })
    return(temp_res)
  }
}
