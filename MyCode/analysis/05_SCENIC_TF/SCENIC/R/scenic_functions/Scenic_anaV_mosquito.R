# ============================================================================
#  pySCENIC adapter : Aedes aegypti (mosquito) -> dm6 cisTarget
# ============================================================================
#  The mosquito object is already in the Drosophila one-to-one orthologue
#  namespace (BYS, PIG-B, ADP, CYP40, CG5412, ...) and keeps AAEL ids only for
#  genes without a fly orthologue.  Its RNA `counts` layer is already on a
#  continuous log scale, so it is used as-is (no second NormalizeData).
#
#  The analysis itself is the validated Drosophila implementation:
#    run_scenic_fly(genes_filtered = TRUE)
#  so that the fly, bee and mosquito runs share exactly the same steps
#  (dm6 cisTarget, 1000 trees, seed 717, AUCell).
# ============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(data.table)
})

local({
  of <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) ".")
  cand <- c(file.path(of, "Scenic_anaV_fly.R"),
            file.path(Sys.getenv("REGULON_NEW_ROOT",
                                 "/data/home/shimw/SIBE_2/regulon_new"),
                      "code/R/scenic_functions/Scenic_anaV_fly.R"))
  hit <- cand[file.exists(cand)]
  if (!length(hit)) stop("cannot locate Scenic_anaV_fly.R; set REGULON_NEW_ROOT")
  source(hit[1])
})

#' Default paths for the mosquito run.
#' @export
mosquito_scenic_defaults <- function(
    root = "/data/home/shimw/SIBE/cleanedup_version/06.Regulon",
    out_root = Sys.getenv("REGULON_NEW_ROOT",
                          "/data/home/shimw/SIBE_2/regulon_new")) {
  fly <- fly_scenic_defaults(root)
  list(
    input_rds         = "/data/home/caojt/SIBE_2/results/TF/regulon_V2_mosquito/data/seudt_mosquito_analysis_noUnannotated.rds",
    out_root          = out_root,
    out_dir           = file.path(out_root, "output_mosquito"),
    group_by          = "mosquito_major_annotation",
    major_field       = "mosquito_major_annotation",
    already_log       = TRUE,
    db_base_path      = fly$db_base_path,
    tfs_fname         = fly$tfs_fname,
    annotations_fname = fly$annotations_fname,
    database_fnames   = fly$database_fnames,
    pyscenic_path     = fly$pyscenic_path,
    python_path       = fly$python_path
  )
}

#' Load the mosquito object, join layers, drop Unannotated cells and collapse
#' duplicated upper-case feature names (keeping the most expressed copy).
#' @export
load_mosquito_object <- function(path = mosquito_scenic_defaults()$input_rds,
                                 major_field = "mosquito_major_annotation",
                                 drop_unannotated = TRUE) {
  if (!file.exists(path)) stop("Input object not found: ", path)
  obj <- readRDS(path)
  DefaultAssay(obj) <- "RNA"
  if (inherits(obj[["RNA"]], "Assay5")) {
    if (length(SeuratObject::Layers(obj[["RNA"]])) > 1L) {
      obj <- SeuratObject::JoinLayers(obj, assay = "RNA")
    }
  }
  message("Loaded: ", nrow(obj), " genes x ", ncol(obj), " cells")

  if (!major_field %in% colnames(obj@meta.data)) {
    stop("Metadata column not found: ", major_field,
         "; available: ", paste(colnames(obj@meta.data), collapse = ", "))
  }
  lab <- as.character(obj@meta.data[[major_field]])
  keep <- !is.na(lab) & nzchar(lab) & !(tolower(lab) %in% "unannotated")
  if (drop_unannotated) {
    message("Cells: ", ncol(obj), " -> ", sum(keep),
            " after dropping Unannotated (", sum(!keep), " removed)")
    if (any(!keep)) obj <- subset(obj, cells = colnames(obj)[keep])
  } else {
    message("Cells: ", ncol(obj), " kept (Unannotated not dropped)")
  }

  # --- duplicated upper-case feature names -------------------------------
  genes <- rownames(obj)
  up <- toupper(genes)
  if (any(duplicated(up))) {
    cnt <- SeuratObject::LayerData(obj, assay = "RNA", layer = "counts")
    tot <- Matrix::rowSums(cnt)
    ord <- order(-tot)
    sel <- ord[!duplicated(up[ord])]
    message("Duplicated upper-case features: ", sum(duplicated(up)),
            " -> keeping ", length(sel), " of ", length(genes))
    obj <- subset(obj, features = genes[sel])
  }

  # --- values are already log-normalised upstream ------------------------
  if (!"data" %in% SeuratObject::Layers(obj[["RNA"]])) {
    obj <- Seurat::SetAssayData(obj, assay = "RNA", layer = "data",
                                new.data = SeuratObject::LayerData(obj, assay = "RNA", layer = "counts"))
    message("No `data` layer: copied `counts` (already log-scaled, no re-normalisation)")
  }
  obj
}

#' Phase 1: filter to the dm6 ranking, write loom + canonical TF list.
#' @export
prep_scenic_mosquito <- function(seurat_obj, out_dir = mosquito_scenic_defaults()$out_dir,
                                 db_paths = NULL) {
  defs <- mosquito_scenic_defaults()
  if (is.null(db_paths)) {
    db_paths <- .get_scenic_db_paths_fly(
      db_base_path      = defs$db_base_path,
      tfs_fname         = defs$tfs_fname,
      annotations_fname = defs$annotations_fname,
      database_fnames   = defs$database_fnames
    )
  }
  db_paths$genes_txt <- .ensure_feather_genes(db_paths$database_fnames[1],
                                              defs$python_path)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  filtered <- .filter_genes_for_scenic_fly(seurat_obj, db_paths)
  tf_fname <- file.path(out_dir, "tf_list_canonical.txt")
  file.copy(filtered$tf_file, tf_fname, overwrite = TRUE)

  loom_fname <- file.path(out_dir, "expression_mtx.loom")
  if (!file.exists(loom_fname)) {
    obj <- filtered$seurat
    if (inherits(obj[["RNA"]], "Assay5") &&
        length(SeuratObject::Layers(obj[["RNA"]])) > 1L) {
      obj <- SeuratObject::JoinLayers(obj, assay = "RNA")
    }
    message("Writing loom: ", loom_fname)
    loom <- SeuratDisk::as.loom(x = obj, filename = loom_fname,
                                assay = "RNA", layer = "counts")
    loom$close_all()
  }
  message("Kept genes: ", filtered$n_genes,
          " | TFs: ", length(readLines(tf_fname, warn = FALSE)))

  list(seurat = filtered$seurat, tf_file = tf_fname,
       n_genes = filtered$n_genes, loom = loom_fname)
}

#' Phase 2/3: cisTarget -> AUCell -> tfs_target -> scenic assay.
#' The GRN adjacency file must already exist (fork pool), otherwise the
#' original pyscenic grn step would run (and hang with dask in this cluster).
#' @export
run_scenic_mosquito <- function(seurat_obj,
                                output_dir = mosquito_scenic_defaults()$out_dir,
                                group_by = "mosquito_major_annotation",
                                ncores = 96, seed = 717, force = FALSE) {
  prep <- prep_scenic_mosquito(seurat_obj, output_dir)
  sce <- run_scenic_fly(
    seurat_obj     = prep$seurat,
    output_dir     = output_dir,
    ncores         = ncores,
    seed           = seed,
    force          = force,
    genes_filtered = TRUE
  )
  sce@misc$scenic_group_by <- group_by
  sce@misc$scenic_input <- mosquito_scenic_defaults()$input_rds
  sce
}
