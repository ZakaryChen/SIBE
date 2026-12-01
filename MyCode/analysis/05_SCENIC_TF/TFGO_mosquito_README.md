# TF target GO/KEGG 富集（果蝇 vs 蚊子）

改编自：

```text
~/SIBE_2/code/TF/20261125_TFGO.R
```

## 与原代码的关系

保留原代码的流程、函数、阈值和绘图参数：

- `min_genes = 5`
- `max_set_size = 500`
- 名义 P < 0.05
- 每个集合 top10 term
- GO-BP / KEGG 气泡图
- 区室偏倚过滤规则（与 Figure3 功能富集的 `pathway_exclude` 完全一致）

为适配本项目的 fly / mosquito 数据，做了必要替换：

1. 蜜蜂（bee）数据 → 蚊子（mosquito）数据；
2. 原代码固定的 7 个细胞群（含 fru、OPN）→ 本项目 fly/mosquito 共有的 9 个细胞群：
   - Cholinergic
   - GABAergic
   - Glia
   - Glutamatergic
   - Kenyon
   - Monoaminergic
   - Neuropeptidergic
   - Poxn
   - Clock
3. 原代码从 `shared_genes.txt` 读取背景 → 使用 fly + mosquito 靶基因并集作为背景；
4. 原代码的 `TF_target_by_celltype_expressed.csv` → 由本项目 `tfs_target.tsv` 展开到 9 个共有细胞类型生成。

## 输入

```text
/data/home/caojt/SIBE_2/data-final/process/TF/TF_target_by_celltype_expressed_fly.csv
/data/home/caojt/SIBE_2/data-final/process/TF/TF_target_by_celltype_expressed_mosquito.csv
```

KEGG 本地注释：

```text
/data/home/caojt/SIBE_2/enrich_codex/KEGGdb
```

## 输出

```text
/data/home/caojt/SIBE_2/final_verified/Figure5-TFGO_repro/tables/
```

包括：

- `14_tf_target_sets_long.csv`
- `14_tf_target_set_summary.csv/pdf/png`
- `14_tf_target_GO_significant.csv`
- `14_tf_target_GO_top10.csv`
- `14_tf_target_GO_BP_enrichment.pdf/png`
- `14_tf_target_KEGG_significant.csv`
- `14_tf_target_KEGG_top10.csv`
- `14_tf_target_KEGG_enrichment.pdf/png`
- `14_tf_target_enrichment_diagnostics.csv`

## 说明

由于原代码面向 fly vs bee、7 个细胞群，而本项目是 fly vs mosquito、9 个共有细胞群，`groups` 和背景基因集必须随数据调整；其余阈值和绘图参数保持不变。

## 排除规则更新

`TFGO_mosquito.R` 原先使用的 `strict_pattern` 比 Figure3 功能富集的 `pathway_exclude` 更宽，额外排除了 nucleus/cytoplasm、cell cycle、mitosis、proteasome、ubiquitin、histone、DNA repair 等通用条目。

现已改为直接复用 Figure3 的 `pathway_exclude`，只排除 RNA/翻译、能量代谢和线粒体相关 term。

更新后：

- GO-BP 显著条目：1,451（原 1,410）
- KEGG 显著条目：22（不变）
