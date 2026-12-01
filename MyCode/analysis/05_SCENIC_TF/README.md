# TF / SCENIC + Figure5 代码

## 目录

```text
code-final/TF/
├── SCENIC/
│   ├── R/
│   │   ├── runners/
│   │   ├── scenic_functions/
│   │   ├── summaries/
│   │   ├── plotting/
│   │   └── checks/
│   ├── python/
│   └── shell/
├── Figure5/
│   └── Figure5.R
└── README.md
```

## 输入数据

Figure5 绘图前数据位于：

```text
/data/home/caojt/SIBE_2/data-final/process/TF/
```

包括：

- `Figure5_data01` / `02`：fly / mosquito `tfs_target.tsv`
- `Figure5_data03` / `04`：regulon basic stats
- `Figure5_data05` / `06`：regulon RSS by cell type
- `Figure5_data07` / `08`：GRN genes
- `Figure5_data09` / `10`：TF mean expression
- `Figure5_data11`：TF common/unique groups
- `Figure5_data12` / `13`：fly / mosquito scenic `.qs`

这些文件与旧 TF 输出及 `Figure5-TF/data/Figure5_data01–13` **逐字节一致**。

## SCENIC 运行环境

`SCENIC/` 保留原始 pySCENIC 运行代码：

- R runners：`run_scenic_fly.R`、`run_scenic_mosquito.R`
- GRNBoost2 并行 shell
- loom/H5 转换 Python 脚本
- regulon 汇总、RSS、绘图函数

原代码中的默认路径指向：

```text
/data/home/shimw/SIBE/cleanedup_version/06.Regulon
/home/wjiang/miniconda3/envs/pyscenic_env
```

重新运行 SCENIC 前需要确认这些 cistarget 数据库和 Python 环境仍可用，或通过参数/环境变量修改路径。

## Figure5 复现

`Figure5/Figure5.R` 来自原 `Figure5_V1.R`，只修改：

- `tf_data_dir` → `data-final/process/TF`
- 输出根目录 → `final_verified/Figure5_repro`
- 输入文件改为 `Figure5_data01–13` 的明确路径

绘图和统计逻辑未修改。

运行：

```bash
cd /data/home/caojt/SIBE_2/final_verified/Figure5_repro
Rscript /data/home/caojt/SIBE_2/code-final/TF/Figure5/Figure5.R
```

## TF target GO/KEGG

`TFGO_mosquito.R` 为按 `20261125_TFGO.R` 改编的 fly vs mosquito 版本；说明见 `TFGO_mosquito_README.md`。输出在 `final_verified/Figure5-TFGO_repro/tables/`。
