
if (!exists("PROJECT_DIR")) {
  .ofile <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (is.null(.ofile) || !nzchar(.ofile)) {
    .f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    .ofile <- if (length(.f)) sub("^--file=", "", .f[1]) else file.path(getwd(), "modules", "placeholder.R")
  }
  PROJECT_DIR <- normalizePath(file.path(dirname(.ofile), "..", ".."), winslash = "/", mustWork = FALSE)
}

setwd(file.path(PROJECT_DIR, "数据原表", "功能预测"))

library(readxl)
library(dplyr)
library(tidyr)
library(tibble)
library(edgeR)
library(pheatmap)
library(RColorBrewer)
library(showtext)

showtext_auto()
font_add("Times", "times.ttf")
font_add("SimSun", "simsun.ttc")

OUT_DIR <- file.path(PROJECT_DIR, "输出_抽平", "Fig6_KEGG")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
OUT_DIR <- file.path(PROJECT_DIR, "输出_抽平", "Fig6_KEGG")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

kegg_l2 <- read_excel("KEGG_L2.xlsx", sheet = "KEGG_L2")
kegg_l2 <- as.data.frame(kegg_l2)
rownames(kegg_l2) <- kegg_l2[, 1]
kegg_l2 <- kegg_l2[, -1]

keep_metabolism_only <- TRUE

metabolism_l2 <- c(
  "Amino acid metabolism",
  "Biosynthesis of other secondary metabolites",
  "Carbohydrate metabolism",
  "Energy metabolism",
  "Global and overview maps",
  "Glycan biosynthesis and metabolism",
  "Lipid metabolism",
  "Metabolism of cofactors and vitamins",
  "Metabolism of other amino acids",
  "Metabolism of terpenoids and polyketides",
  "Nucleotide metabolism",
  "Xenobiotics biodegradation and metabolism"
)

if (keep_metabolism_only) {
  all_l2_names <- rownames(kegg_l2)
  removed_l2 <- setdiff(all_l2_names, metabolism_l2)
  cat(sprintf("KEGG L2 共 %d 类；Metabolism 名单 %d 类（TMM 后再筛选）\n",
              length(all_l2_names), length(metabolism_l2)))
  cat("非代谢类别（参与 TMM 估计，但不进入差异分析）:\n")
  cat(paste0("  - ", removed_l2, collapse = "\n"), "\n")
}

group_acy <- read_excel("分组_鸿雁三阶段.xlsx", sheet = "Sheet1")
colnames(group_acy) <- c("Sample", "Group")

group_afa <- read_excel("分组_豆雁三阶段.xlsx", sheet = "Sheet1")
colnames(group_afa) <- c("Sample", "Group")

group_all <- read_excel("分组_四物种.xlsx", sheet = "Sheet1")
colnames(group_all) <- c("Sample", "Group")

samples96 <- unique(c(group_acy$Sample, group_afa$Sample, group_all$Sample))
missing_s <- setdiff(samples96, colnames(kegg_l2))
if (length(missing_s) > 0) stop("KEGG 矩阵缺少样本: ", paste(missing_s, collapse = ", "))
stopifnot(length(samples96) == 96)
m96 <- as.matrix(kegg_l2[, samples96, drop = FALSE])
storage.mode(m96) <- "numeric"
m96[is.na(m96)] <- 0
dge96 <- DGEList(counts = m96)
dge96 <- calcNormFactors(dge96, method = "TMM")
LOG2CPM96 <- cpm(dge96, log = TRUE, prior.count = 1)

kegg_l2 <- kegg_l2[rownames(kegg_l2) %in% metabolism_l2, , drop = FALSE]
cat(sprintf("差异分析对象: %d 个 Metabolism 类别
", nrow(kegg_l2)))

diff_pathway_analysis <- function(group_df, group1, group2) {
  samples1 <- intersect(group_df$Sample[group_df$Group == group1], colnames(LOG2CPM96))
  samples2 <- intersect(group_df$Sample[group_df$Group == group2], colnames(LOG2CPM96))
  if (length(samples1) < 2 || length(samples2) < 2) return(NULL)

  x <- LOG2CPM96[intersect(rownames(LOG2CPM96), metabolism_l2), c(samples1, samples2), drop = FALSE]
  grp <- factor(c(rep(group1, length(samples1)), rep(group2, length(samples2))),
                levels = c(group1, group2))

  res <- data.frame(
    Pathway = rownames(x),
    PValue = apply(x, 1, function(r) suppressWarnings(wilcox.test(r ~ grp)$p.value)),
    stringsAsFactors = FALSE
  )
  res$FDR <- p.adjust(res$PValue, method = "BH")
  res$Mean_difference_log2CPM <- apply(x, 1, function(r) mean(r[grp == group2]) - mean(r[grp == group1]))
  res$Comparison <- paste(group1, "vs", group2, sep = "_")
  res
}
cat("开始差异通路分析（所有两两比较）...\n")

all_diff_results <- list()

acy_groups <- unique(group_acy$Group)
for (i in 1:(length(acy_groups)-1)) {
  for (j in (i+1):length(acy_groups)) {
    comp_name <- paste(acy_groups[i], "vs", acy_groups[j], sep = "_")
    cat(sprintf("  分析比较: %s\n", comp_name))
    res <- diff_pathway_analysis(group_acy, acy_groups[j], acy_groups[i])
    if (!is.null(res)) all_diff_results[[comp_name]] <- res
  }
}

afa_groups <- unique(group_afa$Group)
for (i in 1:(length(afa_groups)-1)) {
  for (j in (i+1):length(afa_groups)) {
    comp_name <- paste(afa_groups[i], "vs", afa_groups[j], sep = "_")
    cat(sprintf("  分析比较: %s\n", comp_name))
    res <- diff_pathway_analysis(group_afa, afa_groups[j], afa_groups[i])
    if (!is.null(res)) all_diff_results[[comp_name]] <- res
  }
}

all_groups_list <- unique(group_all$Group)
for (i in 1:(length(all_groups_list)-1)) {
  for (j in (i+1):length(all_groups_list)) {
    comp_name <- paste(all_groups_list[i], "vs", all_groups_list[j], sep = "_")
    cat(sprintf("  分析比较: %s\n", comp_name))
    res <- diff_pathway_analysis(group_all, all_groups_list[j], all_groups_list[i])
    if (!is.null(res)) all_diff_results[[comp_name]] <- res
  }
}

cat("\n筛选显著差异通路 (FDR < 0.05)...\n")

fdr_cutoff <- 0.05

sig_pathways <- c()
sig_details <- list()

for (comp_name in names(all_diff_results)) {
  res <- all_diff_results[[comp_name]]
  sig <- res[res$FDR < fdr_cutoff, ]

  if (nrow(sig) > 0) {
    sig$Comparison_name <- comp_name
    sig_details[[comp_name]] <- sig
    sig_pathways <- c(sig_pathways, sig$Pathway)
    cat(sprintf("  %s: %d 个显著通路\n", comp_name, nrow(sig)))
  } else {
    cat(sprintf("  %s: 无显著通路\n", comp_name))
  }
}

sig_pathways <- unique(sig_pathways)
cat(sprintf("\n总共筛选到 %d 个显著差异通路 (FDR<0.05)\n", length(sig_pathways)))

cat("\n计算各组均值...\n")

calc_group_means <- function(group_df) {
  groups <- unique(group_df$Group)
  means <- matrix(NA, nrow = nrow(LOG2CPM96), ncol = length(groups))
  rownames(means) <- rownames(LOG2CPM96)
  colnames(means) <- groups
  for (g in groups) {
    samples_g <- intersect(group_df$Sample[group_df$Group == g], colnames(LOG2CPM96))
    if (length(samples_g) > 0) means[, g] <- rowMeans(LOG2CPM96[, samples_g, drop = FALSE])
  }
  means
}

means_acy <- calc_group_means(group_acy)
means_afa <- calc_group_means(group_afa)
means_all <- calc_group_means(group_all)

cat(sprintf("kegg_l2 行数: %d\n", nrow(kegg_l2)))
cat(sprintf("means_acy 行数: %d\n", nrow(means_acy)))
cat(sprintf("means_afa 行数: %d\n", nrow(means_afa)))
cat(sprintf("means_all 行数: %d\n", nrow(means_all)))

if (length(all_diff_results) > 0) {
  sample_diff_names <- rownames(all_diff_results[[1]])[1:3]
  cat(sprintf("差异分析通路名示例: %s\n", paste(sample_diff_names, collapse=", ")))
}

sample_kegg_names <- rownames(kegg_l2)[1:3]
cat(sprintf("kegg_l2通路名示例: %s\n", paste(sample_kegg_names, collapse=", ")))

all_groups <- unique(c(colnames(means_acy), colnames(means_afa), colnames(means_all)))

merged_means <- matrix(NA, nrow = nrow(kegg_l2), ncol = length(all_groups))
rownames(merged_means) <- rownames(kegg_l2)
colnames(merged_means) <- all_groups

for (g in all_groups) {
  if (g %in% colnames(means_acy)) {
    merged_means[, g] <- means_acy[rownames(merged_means), g]
  } else if (g %in% colnames(means_afa)) {
    merged_means[, g] <- means_afa[rownames(merged_means), g]
  } else if (g %in% colnames(means_all)) {
    merged_means[, g] <- means_all[rownames(merged_means), g]
  }
}
merged_means <- merged_means[rowSums(is.na(merged_means)) == 0, ]
cat(sprintf("合并后均值矩阵: %d 行 x %d 列\n", nrow(merged_means), ncol(merged_means)))

cat("\nProcessing pathway names...\n")

for (comp_name in names(all_diff_results)) {
  res <- all_diff_results[[comp_name]]
  diff_names <- res$Pathway
  mean_names <- rownames(merged_means)

  match_count <- sum(diff_names %in% mean_names)
  cat(sprintf("  %s: %d / %d 通路匹配\n", comp_name, match_count, length(diff_names)))

  if (match_count == 0) {
    cat(sprintf("    警告：%s 中没有通路名能匹配！\n", comp_name))
    cat(sprintf("    差异分析示例名: %s\n", paste(head(diff_names, 3), collapse=", ")))
    cat(sprintf("    均值矩阵示例名: %s\n", paste(head(mean_names, 3), collapse=", ")))
  }
}

sig_stats <- data.frame(
  比较组 = names(all_diff_results),
  显著通路数 = sapply(names(all_diff_results), function(x) {
    if (!is.null(all_diff_results[[x]])) {
      sum(all_diff_results[[x]]$FDR < 0.05, na.rm = TRUE)
    } else {
      0
    }
  })
)
cat("\n各比较组显著通路统计(FDR<0.05):\n")
print(sig_stats)

cat(sprintf("\n当前显著通路数: %d\n", length(sig_pathways)))

if (length(sig_pathways) == 0) {

  NO_SIG <- TRUE
  cat("无 FDR<0.05 显著通路：完整结果表仍将输出，热图跳过。\n")
} else {
  NO_SIG <- FALSE
}

valid_in_means <- intersect(sig_pathways, rownames(merged_means))
cat(sprintf("显著通路在均值矩阵中的数量: %d / %d\n",
            length(valid_in_means), length(sig_pathways)))

if (NO_SIG) {
  heatmap_data <- NULL
} else if (length(sig_pathways) >= 2 && length(valid_in_means) >= 2) {

  sig_pathways <- valid_in_means

  pathway_score <- c()
  for (p in sig_pathways) {
    min_fdr <- Inf
    for (comp_name in names(sig_details)) {
      if (p %in% sig_details[[comp_name]]$Pathway) {
        idx <- which(sig_details[[comp_name]]$Pathway == p)
        fdr_val <- sig_details[[comp_name]]$FDR[idx[1]]
        if (fdr_val < min_fdr) min_fdr <- fdr_val
      }
    }
    pathway_score[p] <- min_fdr
  }

  all_sig_pathways <- names(sort(pathway_score))
  cat(sprintf("使用所有 %d 个显著通路用于热图\n", length(all_sig_pathways)))

  cat(sprintf("前3个通路: %s\n", paste(head(all_sig_pathways, 3), collapse=", ")))
  cat(sprintf("所有显著通路在merged_means中: %d / %d\n",
              sum(all_sig_pathways %in% rownames(merged_means)),
              length(all_sig_pathways)))

  heatmap_data <- merged_means[all_sig_pathways, , drop = FALSE]

} else if (length(sig_pathways) == 1 && length(valid_in_means) == 1) {
  heatmap_data <- merged_means[valid_in_means, , drop = FALSE]
  all_sig_pathways <- valid_in_means
  cat("仅 1 个显著通路，绘制单行热图\n")
} else {

  stop("未预期分支：显著通路数异常", call. = FALSE)
}

if (is.null(heatmap_data)) {
  cat("无显著通路：热图不绘制，完整统计结果已输出，正常结束。\n")
} else {
  cat(sprintf("热图数据: %d 行 x %d 列\n", nrow(heatmap_data), ncol(heatmap_data)))

  heatmap_z <- t(scale(t(heatmap_data)))
  heatmap_z[is.na(heatmap_z)] <- 0
  heatmap_z[heatmap_z > 3] <- 3
  heatmap_z[heatmap_z < -3] <- -3
}

if (NO_SIG) {

  heatmap_z <- NULL
} else {
all_groups <- colnames(heatmap_z)

group_colors_all <- c(
  "#E64B35", "#E64B3599", "#E64B3533",
  "#4DBBD5", "#4DBBD599", "#4DBBD533",
  "#00A087", "#F39B7F", "#3C5488", "#8491B4"
)
names(group_colors_all) <- all_groups

annotation_col <- data.frame(
  Group = factor(all_groups, levels = all_groups),
  row.names = all_groups
)
ann_colors <- list(Group = group_colors_all)

heat_colors <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(100)
breaks <- seq(-3, 3, length.out = 101)

main_title <- paste0("KEGG Level 2 Metabolism: ", nrow(heatmap_z),
                     ifelse(nrow(heatmap_z) == 1,
                            " Significant Functional Category",
                            " Significant Functional Categories"),
                     " (FDR<", fdr_cutoff, ")")

n_pathways <- nrow(heatmap_z)
if (n_pathways <= 30) {
  cell_height <- 14
  fig_height <- 10
} else if (n_pathways <= 50) {
  cell_height <- 12
  fig_height <- 14
} else {
  cell_height <- 10
  fig_height <- 18
}

draw_heatmap <- function(filename, w, h) {
  if (nrow(heatmap_z) >= 2) {
    pheatmap(heatmap_z,
             color = heat_colors,
             breaks = breaks,
             annotation_col = annotation_col,
             annotation_colors = ann_colors,
             cluster_rows = TRUE,
             cluster_cols = FALSE,
             gaps_col = gaps_col_vec,
             show_rownames = TRUE,
             show_colnames = TRUE,
             fontsize_row = ifelse(n_pathways > 50, 8, 10),
             fontsize_col = 10,
             fontfamily = "serif",
             main = main_title,
             border_color = NA,
             angle_col = 0,
             cellwidth = 28,
             cellheight = cell_height,
             legend = TRUE,
             annotation_legend = TRUE,
             filename = filename,
             width = w, height = h)
  } else {
    pheatmap(heatmap_z,
             color = heat_colors,
             breaks = breaks,
             annotation_col = annotation_col,
             annotation_colors = ann_colors,
             cluster_rows = FALSE,
             cluster_cols = FALSE,
             gaps_col = gaps_col_vec,
             show_rownames = TRUE,
             show_colnames = TRUE,
             fontsize_row = 10,
             fontsize_col = 10,
             fontfamily = "serif",
             main = main_title,
             border_color = NA,
             angle_col = 0,
             cellwidth = 28,
             cellheight = 20,
             legend = TRUE,
             annotation_legend = TRUE,
             filename = filename,
             width = w, height = h)
  }
}

n_acy <- length(unique(group_acy$Group)); n_afa <- length(unique(group_afa$Group))
gaps_col_vec <- c(n_acy, n_acy + n_afa)
draw_heatmap(file.path(OUT_DIR, "KEGG_L2_heatmap_All_Significant_pathways.pdf"), 12, fig_height)
draw_heatmap(file.path(OUT_DIR, "KEGG_L2_heatmap_All_Significant_pathways.png"), 12, fig_height)

cat("\n差异通路热图已保存\n")
}

cat("\n输出差异通路详细表格...\n")

all_results <- do.call(rbind, all_diff_results)
all_results$FDR_global <- p.adjust(all_results$PValue, method = "BH")
write.csv(all_results, file.path(OUT_DIR, "差异通路_完整结果_含全局FDR.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

all_sig_combined <- all_results[all_results$FDR < 0.05, , drop = FALSE]
if (nrow(all_sig_combined) > 0) {
  output_cols <- c("Pathway", "Comparison", "Mean_difference_log2CPM", "PValue", "FDR")
  output <- all_sig_combined[, output_cols]
  colnames(output) <- c("通路名称", "比较组", "log2CPM均值差", "P值", "FDR校正值")
  output$FDR_global <- all_sig_combined$FDR_global

  pathway_means <- merged_means[output$通路名称, , drop = FALSE]
  output_with_abundance <- cbind(output, pathway_means)
  write.csv(output_with_abundance, file.path(OUT_DIR, "差异通路_全部显著结果.csv"),
            row.names = FALSE, fileEncoding = "UTF-8")
  cat(sprintf("差异通路显著表已保存 (%d 条)\n", nrow(output)))
} else {
  write.csv(data.frame(说明 = "无 FDR<0.05 显著通路（完整结果表已输出）"),
            file.path(OUT_DIR, "差异通路_全部显著结果.csv"), row.names = FALSE)
}

cat("\n分析完成！\n")
