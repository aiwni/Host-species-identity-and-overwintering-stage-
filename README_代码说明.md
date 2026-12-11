# 主分析代码说明

Copyright (c) 2026 The Authors. All rights reserved.
Code S1 for the manuscript "Host species identity and overwintering stage are associated with gut microbiota variation in sympatric geese". Provided for peer review and reproducibility; please cite the article when reusing this code.

## 1. 运行环境

- R 4.5.3（Windows x64）
- MUSCLE 5.3（`数据原表/系统发育/muscle.exe`，仅 `phylogeny_mantel.R` 使用）
- 字体：Times New Roman、SimSun（图件排版）

主要 R 包及版本：

| 包           | 版本      | 包            | 版本     |
| ----------- | -------:| ------------ | ------:|
| readxl      | 1.4.5   | vegan        | 2.7.6  |
| ggplot2     | 4.0.3   | dplyr        | 1.2.1  |
| tibble      | 3.3.1   | tidyr        | 1.3.2  |
| rstatix     | 0.7.3   | multcompView | 0.1.11 |
| showtext    | 0.9.8   | ape          | 5.8.1  |
| phytools    | 2.5.2   | phangorn     | 2.12.1 |
| VennDiagram | 1.8.2   | patchwork    | 1.3.2  |
| FSA         | 0.10.1  | ggpubr       | 0.6.3  |
| ggprism     | 1.0.7   | scales       | 1.4.0  |
| pheatmap    | 1.0.13  | RColorBrewer | 1.1.3  |
| openxlsx    | 4.2.8.1 | phyloseq     | 1.54.2 |
| edgeR       | 4.8.2   | tidyverse    | 2.0.0  |

## 2. 输入文件格式

所有输入位于 `<project>/数据原表/`。

### 2.1 16S ASV 表

- `OTU` sheet：第一列为 ASV ID，其余各列为样本，值为整数 reads counts。
- `Group` sheet：两列 `SampleID`、`Group`。
- `Taxonomy` sheet：至少包含 `ASV`、`Kingdom`、`Phylum`、`Class`、`Order`、`Family`、`Genus`、`Species`。

### 2.2 功能预测输入

- `功能预测/GROUP/KO_abundance.xlsx`：第一列 `function`，第二列 `description`，其余为样本列（PICRUSt2 KO 连续丰度）。
- `功能预测/KEGG_L2.xlsx`：`KEGG_L2` sheet，第一列为通路名，其余为样本列。
- `功能预测/GROUP/group.xlsx`、`AFA/AFA.xlsx`、`ACY/ACY.xlsx`：`Sheet1`，两列 `Sample`、`Group`。
- `功能预测/分组_豆雁三阶段.xlsx`、`分组_鸿雁三阶段.xlsx`、`分组_四物种.xlsx`：`Sheet1`，两列 `Sample`、`Group`。

### 2.3 系统发育输入

- `系统发育/anser_COI_sequences.fasta`：COI 核苷酸 FASTA，10 条序列。
- `系统发育/muscle.exe`：MUSCLE 5.3 可执行文件。

### 2.4 采样事件表

- `Fig3CD_Table1-2_two-way/采样事件表.csv`：至少包含 `SampleID`、`Group`、`Species`、`Stage`、`Date`、`Site`、`Habitat`。

## 3. 运行顺序

在 `<project>/代码/` 下运行：

```r
Rscript --encoding=UTF-8 主分析流程.R
```

入口按以下顺序调用 `modules/`：

| 步骤  | 脚本                   | 内容                   |
| --- | -------------------- | -------------------- |
| 1   | `alpha_diversity.R`  | α 多样性（入口自动跑三个数据集）    |
| 2   | `beta_diversity.R`   | 四物种 β 多样性            |
| 3   | `phylogeny_mantel.R` | 宿主系统发育与 Mantel       |
| 4   | `beta_temporal.R`    | 阶段 β 多样性（入口自动跑豆雁、鸿雁） |
| 5   | `two_way.R`          | 双因素 PERMANOVA 与趋势分解  |
| 6   | `tables.R`           | 双因素结果表               |
| 7   | `composition.R`      | 门属差异                 |
| 8   | `core_asv.R`         | 核心 ASV（入口自动跑三个数据集）   |
| 9   | `ko.R`               | KO 功能预测统计            |
| 10  | `kegg.R`             | KEGG L2 差异           |

## 4. 输出

输出写入 `<project>/输出_抽平/`。各步骤使用独立子目录；入口不读取本机用户目录，也不依赖 RStudio 工程文件。

## 5. 路径与可移植性

- 入口根据自身位置推导 `PROJECT_DIR`，模块统一使用 `file.path(PROJECT_DIR, ...)`。
- 整个 `论文分析代码` 文件夹可整体移动；只需保持 `代码/`、`数据原表/`、`输出_抽平/` 的相对位置。
- 原始数据只读，脚本不修改 `数据原表/`。
