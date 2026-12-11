
if (!exists("PROJECT_DIR")) {
  .ofile <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (is.null(.ofile) || !nzchar(.ofile)) {
    .f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    .ofile <- if (length(.f)) sub("^--file=", "", .f[1]) else file.path(getwd(), "modules", "placeholder.R")
  }
  PROJECT_DIR <- normalizePath(file.path(dirname(.ofile), "..", ".."), winslash = "/", mustWork = FALSE)
}

SPECIES <- "Afa"

BASE_DIR   <- file.path(PROJECT_DIR, "数据原表")
INPUT_MAP  <- c(Afa = file.path(PROJECT_DIR, "数据原表", "01_豆雁_Afa_36样本.xlsx"),
                Acy = file.path(PROJECT_DIR, "数据原表", "02_鸿雁_Acy_36样本.xlsx"))
if (!SPECIES %in% names(INPUT_MAP)) stop("SPECIES 必须是 Afa 或 Acy")

INPUT_FILE   <- INPUT_MAP[[SPECIES]]
GROUP_LEVELS <- paste0(SPECIES, c("-b", "-m", "-a"))

NPERM <- 9999L
set.seed(20261204)

library(vegan)
library(phyloseq)
library(readxl)
library(ggplot2)
library(dplyr)
library(tibble)
library(tidyr)
library(showtext)

font_add("Times", regular = "times.ttf", bold = "timesbd.ttf")
font_add("SimSun", regular = "simsun.ttc")
showtext_auto()

output_dir <- file.path(file.path(PROJECT_DIR, "输出_抽平", "Fig3_beta"),
                        paste0(SPECIES, "_Beta_Diversity_Temporal"))
if(!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

otu_raw <- read_excel(INPUT_FILE, sheet = "OTU")
group <- read_excel(INPUT_FILE, sheet = "Group")
tax <- read_excel(INPUT_FILE, sheet = "Taxonomy")

otu_mat <- as.data.frame(otu_raw)
rownames(otu_mat) <- otu_mat[, 1]
otu_mat <- otu_mat[, -1]
otu_mat <- as.matrix(otu_mat)
storage.mode(otu_mat) <- "numeric"

otu_mat <- otu_mat[rowSums(otu_mat) > 0, ]
RARE_DEPTH <- min(colSums(otu_mat))
set.seed(20261204)
otu_mat <- t(vegan::rrarefy(t(otu_mat), sample = RARE_DEPTH))
cat("抽平深度:", RARE_DEPTH, "reads; 样本数:", ncol(otu_mat), "\n")

otu_t <- t(otu_mat)

group_df <- as.data.frame(group)
group_df$Group <- factor(group_df$Group, levels = GROUP_LEVELS)

tax_mat <- as.data.frame(tax)
rownames(tax_mat) <- tax_mat[, 1]
tax_mat <- tax_mat[, -1, drop = FALSE]
tax_mat <- as.matrix(tax_mat)

OTU <- otu_table(otu_mat, taxa_are_rows = TRUE)
TAX <- tax_table(tax_mat)
samples <- sample_data(group_df)
sample_names(samples) <- samples$SampleID

ps <- phyloseq(OTU, TAX, samples)

rel_mat <- sweep(t(otu_mat), 1, rowSums(t(otu_mat)), "/")
bray_dist <- vegdist(rel_mat, method = "bray")
bray_matrix <- as.matrix(bray_dist)

grp_aligned <- group_df[match(attr(bray_dist, "Labels"), as.character(group_df$SampleID)), ]
stopifnot(identical(as.character(grp_aligned$SampleID), attr(bray_dist, "Labels")))

write.csv(bray_matrix, file.path(output_dir, "01_bray_curtis_distance_matrix.csv"))

pcoa_result <- wcmdscale(bray_dist, k = 5, eig = TRUE, add = "lingoes")

eigenvals <- pcoa_result$eig
pos_eig <- eigenvals[eigenvals > 0]
var_exp <- pos_eig / sum(pos_eig) * 100

pcoa_scores <- as.data.frame(pcoa_result$points[, 1:2])
colnames(pcoa_scores) <- c("PCoA1", "PCoA2")
pcoa_scores$SampleID <- rownames(pcoa_scores)
pcoa_scores <- merge(pcoa_scores, group_df, by = "SampleID")

write.csv(pcoa_scores, file.path(output_dir, "02_pcoa_scores.csv"), row.names = FALSE)

eigenvalues_df <- data.frame(
  Axis = paste0("PCoA", 1:length(var_exp)),
  Eigenvalue = eigenvals[1:length(var_exp)],
  Variance_explained_percent = round(var_exp, 1),
  Cumulative_percent = round(cumsum(var_exp), 1)
)
write.csv(eigenvalues_df, file.path(output_dir, "03_pcoa_eigenvalues.csv"), row.names = FALSE)

permanova_result <- adonis2(bray_dist ~ Group, data = grp_aligned, permutations = NPERM)

r2_value <- round(permanova_result$R2[1], 4)
p_value <- permanova_result$`Pr(>F)`[1]

permanova_expr <- function(stress = NULL) {
  e <- bquote("PERMANOVA: " * italic(R)^2 * " = " * .(sprintf("%.4f", r2_value)) *
                ", " * italic(P) * " = " * .(sprintf("%.4f", p_value)))
  if (is.null(stress)) e else bquote(.(e) * " (Stress = " * .(sprintf("%.3f", stress)) * ")")
}

sink(file.path(output_dir, "04_permanova_results.txt"))
cat("========================================\n")
cat("PERMANOVA Analysis (Bray-Curtis distance)\n")
cat("Method: wcmdscale with Lingoes correction\n")
cat("========================================\n\n")
print(permanova_result)
cat("\n")
cat("R² =", r2_value, "\n")
cat("P-value =", p_value, "\n")
sink()

anosim_result <- anosim(bray_dist, grp_aligned$Group, permutations = NPERM)

sink(file.path(output_dir, "05_anosim_results.txt"))
cat("========================================\n")
cat("ANOSIM Analysis (Bray-Curtis distance)\n")
cat("========================================\n\n")
print(anosim_result)
cat("\n")
cat("ANOSIM R =", round(anosim_result$statistic, 4), "\n")
cat("P-value =", anosim_result$signif, "\n")
sink()

groups <- levels(group_df$Group)
pairwise_results <- data.frame()

for(i in 1:(length(groups)-1)) {
  for(j in (i+1):length(groups)) {
    g1 <- groups[i]
    g2 <- groups[j]

    subset_samples <- group_df[group_df$Group %in% c(g1, g2), ]
    subset_dist <- as.dist(as.matrix(bray_dist)[subset_samples$SampleID, subset_samples$SampleID])
    subset_group <- factor(subset_samples$Group)

    set.seed(20261204)
    pair_result <- adonis2(subset_dist ~ subset_group, permutations = NPERM)

    pairwise_results <- rbind(pairwise_results, data.frame(
      Group1 = g1,
      Group2 = g2,
      R2 = round(pair_result$R2[1], 4),
      P_value = pair_result$`Pr(>F)`[1],
      Significance = ifelse(pair_result$`Pr(>F)`[1] < 0.001, "***",
                            ifelse(pair_result$`Pr(>F)`[1] < 0.01, "**",
                                   ifelse(pair_result$`Pr(>F)`[1] < 0.05, "*", "ns")))
    ))
  }
}

pairwise_results$P_adj_BH <- p.adjust(pairwise_results$P_value, method = "BH")
write.csv(pairwise_results, file.path(output_dir, "06_pairwise_permanova.csv"), row.names = FALSE)

centroids <- pcoa_scores %>%
  group_by(Group) %>%
  summarise(
    PCoA1_mean = mean(PCoA1),
    PCoA2_mean = mean(PCoA2),
    PCoA1_se = sd(PCoA1) / sqrt(n()),
    PCoA2_se = sd(PCoA2) / sqrt(n()),
    .groups = "drop"
  )

write.csv(centroids, file.path(output_dir, "07_group_centroids.csv"), row.names = FALSE)

nature_theme <- theme_bw(base_size = 8) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.5),
    axis.ticks = element_line(color = "black", linewidth = 0.5),
    axis.ticks.length = unit(2, "mm"),
    axis.text = element_text(color = "black", size = 7, family = "Times"),
    axis.title = element_text(color = "black", size = 8, family = "Times"),
    plot.title = element_text(color = "black", size = 9, face = "bold", family = "Times"),
    legend.position = "right",
    legend.title = element_text(color = "black", size = 7, family = "Times"),
    legend.text = element_text(color = "black", size = 7, family = "Times"),
    legend.key = element_blank(),
    legend.background = element_blank(),
    strip.background = element_blank(),
    strip.text = element_text(color = "black", size = 8, face = "bold", family = "Times")
  )

nature_colors <- c("#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F")
n_groups <- length(unique(group_df$Group))
my_colors <- nature_colors[1:n_groups]

p_pcoa_trajectory <- ggplot(pcoa_scores, aes(x = PCoA1, y = PCoA2, color = Group, fill = Group)) +

  stat_ellipse(
    geom = "polygon",
    level = 0.95,
    alpha = 0.2,
    linewidth = 0,
    linetype = 0
  ) +

  geom_point(
    size = 3.5,
    alpha = 0.85,
    shape = 21,
    stroke = 0.5,
    color = "black"
  ) +

  geom_point(
    data = centroids,
    aes(x = PCoA1_mean, y = PCoA2_mean, fill = Group),
    size = 5,
    shape = 23,
    stroke = 0.6,
    color = "#FFFFFF80"
  ) +

  geom_path(
    data = centroids,
    aes(x = PCoA1_mean, y = PCoA2_mean, group = 1),
    color = "grey40",
    linewidth = 0.8,
    arrow = arrow(length = unit(0.25, "cm"), type = "closed"),
    inherit.aes = FALSE
  ) +
  scale_color_manual(values = my_colors) +
  scale_fill_manual(values = my_colors) +
  labs(
    x = paste0("PCoA1 (", round(var_exp[1], 1), "%)"),
    y = paste0("PCoA2 (", round(var_exp[2], 1), "%)"),
    title = permanova_expr()
  ) +
  coord_fixed(ratio = 1) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.5),
    axis.ticks = element_line(color = "black", linewidth = 0.5),
    axis.ticks.length = unit(2, "mm"),
    axis.text = element_text(color = "black", size = 12, family = "Times"),
    axis.title = element_text(color = "black", size = 14, family = "Times"),
    plot.title = element_text(color = "black", size = 14, face = "bold", family = "Times"),
    legend.position = "right",
    legend.title = element_text(color = "black", size = 12, family = "Times"),
    legend.text = element_text(color = "black", size = 12, family = "Times"),
    legend.key = element_blank(),
    legend.background = element_blank(),
    strip.background = element_blank(),
    strip.text = element_text(color = "black", size = 12, face = "bold", family = "Times")
  )

ggsave(file.path(output_dir, "08_pcoa_temporal_trajectory.pdf"), p_pcoa_trajectory,
       width = 12, height = 10, units = "cm", scale = 2.5)
ggsave(file.path(output_dir, "08_pcoa_temporal_trajectory.png"), p_pcoa_trajectory,
       width = 12, height = 10, units = "cm", dpi = 600, scale = 2.5)

ggsave(file.path(output_dir, "08_pcoa_temporal_trajectory.svg"), p_pcoa_trajectory,
       width = 10, height = 8, units = "cm", scale = 2)

cat("\n========================================\n")
cat("✅ 时间梯度Beta多样性分析完成\n")
cat("📂 结果保存在:", output_dir, "\n")
cat("========================================\n")
cat("\n输出文件列表:\n")
cat("  01_bray_curtis_distance_matrix.csv - Bray-Curtis距离矩阵\n")
cat("  02_pcoa_scores.csv - PCoA得分\n")
cat("  03_pcoa_eigenvalues.csv - 特征值及解释方差\n")
cat("  04_permanova_results.txt - PERMANOVA结果\n")
cat("  05_anosim_results.txt - ANOSIM结果\n")
cat("  06_pairwise_permanova.csv - 成对比较\n")
cat("  07_group_centroids.csv - 组质心\n")
cat("  08_pcoa_temporal_trajectory.pdf/png/svg - PCoA时间轨迹图\n")
