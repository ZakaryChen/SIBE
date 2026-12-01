# Cross-species single-cell transcriptomic comparison of *Drosophila* and mosquito brains

This repository contains the analysis pipeline and figure-generation code for a cross-species single-nucleus RNA-seq (snRNA-seq) comparison of adult *Drosophila melanogaster* and *Aedes aegypti* brains. The study integrates 75,252 cells/nuclei, defines nine shared cell types, and compares them at four levels: differential expression, functional enrichment (GO/GSEA), cell–cell communication (CellChat), and transcriptional regulation (SCENIC).

The main findings are:

- the cellular framework is conserved, but gene-expression programs within homologous cell types are extensively rewired;
- glia are a hotspot of divergence, with immune/metabolic reprogramming and a mosquito-specific expansion of WNT communication;
- HNF4 is a conserved glial regulon with species-specific target modules, linking transcriptional rewiring to communication-layer changes.

---

## Repository layout

The repository is organised into two parts: `analysis/` (data-processing pipeline) and `figure_code/` (figure generation). ASCII layout is shown below; the mapping from the original working directories is given in the table that follows.

```text
.
├── analysis/
│   ├── 01_integration/          # QC, ortholog mapping, annotation harmonisation, RPCA integration
│   ├── 02_DEG/                  # pseudobulk DESeq2
│   ├── 03_enrichment/          # GO ORA and GSEA
│   ├── 04_CellChat/            # FlyPhoneDB2 / MosquitoDB CellChat analysis
│   └── 05_SCENIC_TF/           # pySCENIC, RSS, TF-target analysis
├── figure_code/
│   ├── Figure1_integration/
│   ├── Figure2_DEG/
│   ├── Figure3_GO/
│   ├── Figure3_GSEA/
│   ├── Figure4_CellChat/
│   ├── Figure5_TF/
│   └── main_panels/
├── metadata/                   # small annotation tables, sample sheets, figure indexes
├── .gitignore
└── README.md
```


## Data sources

Both datasets are publicly available. This study uses the **brain** subset of each resource, not the complete atlases.

| Species | Source | Assay | Raw data | Processed data |
|---|---|---|---|---|
| *Drosophila melanogaster* | Lee et al., 2025, *PLoS Biology* | snRNA-seq | NCBI GEO **GSE247965** | Zenodo [10.5281/zenodo.15016454](https://doi.org/10.5281/zenodo.15016454); SCope [DmelDsimDsec_brains](https://scope.aertslab.org/#/DmelDsimDsec_brains) |
| *Aedes aegypti* | Goldman et al., 2025, *Cell* | snRNA-seq | NCBI BioProject **PRJNA1223381** | UCSC Cell Browser [mosquito.cells.ucsc.edu](https://mosquito.cells.ucsc.edu); Zenodo [10.5281/zenodo.14890012](https://doi.org/10.5281/zenodo.14890012) |

The *Drosophila* resource contains three drosophilid species; only *D. melanogaster* is used here. The *Aedes aegypti* resource is a whole-body atlas covering 19 tissues; only the brain samples are used here.

**Large processed objects are not stored in this repository.** The Seurat/SCENIC objects used during development are approximately 12 GB. They can be regenerated with the pipeline, or obtained from the source repositories / the corresponding author. See [Large files and Git LFS](#large-files-and-git-lfs).

---

## Computational requirements

### R

- R ≥ 4.4.1
- Seurat ≥ 5
- DESeq2
- clusterProfiler, org.Dm.eg.db, AnnotationDbi
- CellChat
- FlyPhoneDB2 (for the *Drosophila* ligand–receptor database)
- qs, ggplot2, patchwork, dplyr, tibble, Matrix
- ComplexHeatmap / ggplot2-based plotting packages as required by individual scripts

### Python

- Python ≥ 3.10
- pySCENIC (GRNBoost2, RcisTarget, AUCell)
- arboreto, loompy, scanpy/anndata (for `loom_to_h5.py`)

### System

- Linux
- ≥ 64 GB RAM recommended for integration and SCENIC
- The integration script sets `future.globals.maxSize` to 50 GB; reduce this if your machine has less memory.

---

## Analysis pipeline

The pipeline is sequential. Each step writes intermediate files that are read by the next step.

### 1. Data harmonisation and integration

**Script:** `analysis/01_integration/分群流程.R`

- Reads the *Aedes aegypti* snRNA-seq matrix/metadata and the preprocessed *D. melanogaster* Seurat object.
- Maps mosquito genes to *Drosophila* gene symbols using one-to-one orthologs from Ensembl BioMart (`mart_export_mq.txt`).
- Removes doublets, harmonises cell-type annotations to the shared major types, and subsets to genes expressed in both species.
- Normalises each sample, selects 2,000 variable features, scales, runs PCA, and integrates with RPCA (`FindIntegrationAnchors(reduction = "rpca")` + `IntegrateData`).
- Generates UMAP/tSNE embeddings and the integrated Seurat objects.

Key outputs:

```text
integrate.nf2000_dims40.rds
all_combined_common_genes.rds
```

### 2. Pseudobulk differential expression

**Script:** `analysis/02_DEG/DEG-pseudobulk.R`

- Aggregates raw counts by cell type and biological sample.
- Runs DESeq2 for each of the eight shared cell types with at least two biological replicates per species.
- `Clock` is excluded from pseudobulk DEG analysis because only one mosquito sample passed the ≥20-cell threshold.
- Thresholds: BH-adjusted *P* < 0.05 and |log2FC| > 0.25.

Key outputs:

```text
All_celltypes_DESeq2_pseudobulk.txt
<CellType>_DESeq2_pseudobulk_all.txt
ALL_universe.txt
```

### 3. GO enrichment and GSEA

**Scripts:** `analysis/03_enrichment/GO_ORA.R`, `analysis/03_enrichment/GSEA_GO.R`

- GO-BP over-representation analysis (ORA) with `clusterProfiler` and `org.Dm.eg.db`.
- GSEA with the DESeq2 Wald statistic as the ranking metric.
- Background: genes expressed in the integrated object (`ALL_universe.txt`).
- BH correction; GO terms restricted to 5–500 genes (ORA) or 10–500 genes (GSEA).

Key outputs:

```text
GO_ORA/ALL_GO_ORA_summary.csv
GO_ORA/BP/ALL_GO_ORA_BP_diagnostics.csv
GSEA/GO_BP/<CellType>/GSEA_GO_BP_<CellType>.csv
```

### 4. Cell–cell communication

**Script:** `analysis/04_CellChat/cellchat.R`

- Uses FlyPhoneDB2 (V2A) for *Drosophila* and MosquitoDB for *Aedes aegypti*.
- Nine shared cell types: Cholinergic, Clock, GABAergic, Glia, Glutamatergic, Kenyon, Monoaminergic, Neuropeptidergic, Poxn.
- Communication records are normalised per 1,000 cells to account for differences in cell number.
- Produces CellChat objects, interaction tables, sender/receiver summaries, and pathway-level summaries.

Key outputs:

```text
cellchat_fly_FlyPhone_V2A.rds
cellchat_mosq_MosquitoDB.rds
Figure4_result*.csv
```

### 5. SCENIC and TF-target analysis

**Directory:** `analysis/05_SCENIC_TF/`

- `R/runners/run_scenic_fly.R`, `run_scenic_mosquito.R`: pySCENIC runners.
- `R/scenic_functions/`: regulon post-processing and annotation.
- `R/summaries/`: regulon summaries and RSS calculation.
- `python/loom_to_h5.py`: expression-matrix conversion.
- `shell/run_grn_pool.sh`, `run_grn_pool_mosquito.sh`: GRNBoost2 parallel runs.
- `Figure5/TFGO_mosquito.R`: GO enrichment of TF target sets.

The SCENIC runners require species-specific RcisTarget databases and a pySCENIC environment. The original paths point to a local installation and must be edited before running.

Key outputs:

```text
tfs_target.tsv
regulon_basic_stats.csv
regulon_RSS_by_celltype.csv
scenic_fly.qs / scenic_mosquito.qs
```

### 6. Figure generation

**Directory:** `figure_code/`

| Figure | Script | Main content |
|---|---|---|
| Figure 1 | `Figure1_integration/Figure1.R` | UMAP, marker dot plots, cell-type proportions, cell numbers, Sankey |
| Figure 2 | `Figure2_DEG/Figure2.R` | DEG counts, shared genes, volcano plots, four-quadrant comparisons, rank plots |
| Figure 3 | `Figure3_GO/Figure3.R` | GO-BP dot plots, heatmaps, selected GO programs |
| Figure 3 | `Figure3_GSEA/Figure3b_GSEA.R` | GSEA enrichment curves and summaries |
| Figure 4 | `Figure4_CellChat/Figure4.R` | Communication strength/counts, sender–receiver roles, chord diagrams, LR dot plots
| Figure 5 | `Figure5_TF/Figure5.R` | TF expression landscape, Jaccard overlap, RSS heatmaps/correlations, TF-target GO |
| Figure 5 | `Figure5_TF/Figure5_RSS_rank.R` | RSS rank plots for each cell type |
Each figure directory is self-contained: inputs are read from its `data/` directory, and outputs are written to `figure_numbered/` (or `figures/` for the main panels).

---

## Running the code

### 1. Run the analysis pipeline

```bash
# 1. integration
Rscript analysis/01_integration/分群流程.R

# 2. pseudobulk DEG
Rscript analysis/02_DEG/DEG-pseudobulk.R

# 3. GO ORA and GSEA
Rscript analysis/03_enrichment/GO_ORA.R
Rscript analysis/03_enrichment/GSEA_GO.R

# 4. CellChat
Rscript analysis/04_CellChat/cellchat.R

# 5. SCENIC (after configuring the pySCENIC environment and cistarget databases)
bash analysis/05_SCENIC_TF/shell/run_grn_pool.sh
bash analysis/05_SCENIC_TF/shell/run_grn_pool_mosquito.sh
Rscript analysis/05_SCENIC_TF/R/runners/run_scenic_fly.R
Rscript analysis/05_SCENIC_TF/R/runners/run_scenic_mosquito.R
```

### 2. Run the figure code

```bash
Rscript figure_code/Figure1_integration/Figure1.R
Rscript figure_code/Figure2_DEG/Figure2.R
Rscript figure_code/Figure3_GO/Figure3.R
Rscript figure_code/Figure3_GSEA/Figure3b_GSEA.R
Rscript figure_code/Figure4_CellChat/Figure4.R
Rscript figure_code/Figure5_TF/Figure5.R
Rscript figure_code/Figure5_TF/Figure5_RSS_rank.R
```

The figure scripts assume that the intermediate data tables are already present in each figure's `data/` directory. If you start from raw data, run the analysis pipeline first.

---
## Outputs

The pipeline produces:

- integrated Seurat objects and common-gene matrices;
- pseudobulk DESeq2 tables for each cell type;
- GO ORA and GSEA summary tables;
- CellChat objects and communication tables;
- SCENIC regulons, RSS tables, and TF-target annotations;
- figure PDFs and the underlying plotting tables.

The small CSV/TSV tables are suitable for version control. The large RDS/QS objects should be deposited externally.

---

## License

The analysis and figure code are released under the MIT License. The source data are subject to the terms of the original repositories (NCBI GEO/BioProject, Zenodo, UCSC Cell Browser, and SCope).

---