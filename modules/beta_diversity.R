
if (!exists("PROJECT_DIR")) {
  .ofile <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (is.null(.ofile) || !nzchar(.ofile)) {
    .f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    .ofile <- if (length(.f)) sub("^--file=", "", .f[1]) else file.path(getwd(), "modules", "placeholder.R")
  }
  PROJECT_DIR <- normalizePath(file.path(dirname(.ofile), "..", ".."), winslash = "/", mustWork = FALSE)
}

gc()

library(vegan)
library(phyloseq)
library(readxl)
library(ape)
library(ggplot2)
library(dplyr)
library(tibble)
library(tidyr)
library(showtext)

font_add("Times", regular = "times.ttf", bold = "timesbd.ttf")
font_add("SimSun", regular = "simsun.ttc")
showtext_auto()

output_dir <- file.path(PROJECT_DIR, "输出_抽平", "Fig3_beta", "4_Beta_Diversity_Results")
if(!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}
NPERM <- 9999L

otu_raw <- read_excel(file.path(PROJECT_DIR, "数据原表", "03_四物种_48样本.xlsx"), sheet = "OTU")
group <- read_excel(file.path(PROJECT_DIR, "数据原表", "03_四物种_48样本.xlsx"), sheet = "Group")
tax <- read_excel(file.path(PROJECT_DIR, "数据原表", "03_四物种_48样本.xlsx"), sheet = "Taxonomy")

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
group_df$Group <- factor(group_df$Group, levels = c("Aan", "Aal", "Afa", "Acy"))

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

pcoa_result <- pcoa(bray_dist, correction = "cailliez")

cat("Correction:", pcoa_result$correction[1], "\n")
cat("Note:", pcoa_result$note, "\n\n")

var_exp <- pcoa_result$values$Rel_corr_eig * 100

pcoa_scores <- as.data.frame(pcoa_result$vectors.cor[, 1:2])
stopifnot(max(abs(colSums(pcoa_scores[, 1:2]^2) -
                  pcoa_result$values$Corr_eig[1:2])) < 1e-8)
colnames(pcoa_scores) <- c("PCoA1", "PCoA2")
pcoa_scores$SampleID <- rownames(pcoa_scores)
pcoa_scores <- merge(pcoa_scores, group_df, by = "SampleID")

write.csv(pcoa_scores, file.path(output_dir, "02_pcoa_scores.csv"), row.names = FALSE)

eigenvalues_df <- data.frame(
  Axis = paste0("PCoA", 1:length(var_exp)),
  Eigenvalue = pcoa_result$values$Eigenvalues,
  Corr_eigenvalue = pcoa_result$values$Corr_eig,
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

x_range <- range(pcoa_scores$PCoA1)
y_range <- range(pcoa_scores$PCoA2)
label_x <- x_range[2] - (x_range[2] - x_range[1]) * 0.05
label_y <- y_range[2] - (y_range[2] - y_range[1]) * 0.05

p_pcoa <- ggplot(pcoa_scores, aes(x = PCoA1, y = PCoA2, color = Group, fill = Group)) +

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
    size = 4,
    shape = 23,
    stroke = 0.5,
    color = "#FFFFFF80"
  ) +
  scale_color_manual(values = my_colors) +
  scale_fill_manual(values = my_colors) +
  labs(
    x = paste0("PCoA1 (", round(var_exp[1], 1), "%)"),
    y = paste0("PCoA2 (", round(var_exp[2], 1), "%)"),
    title = permanova_expr()
  )+
  coord_fixed(ratio = 1) +
  nature_theme

ggsave(file.path(output_dir, "08_pcoa_plot.pdf"), p_pcoa,
       width = 8, height = 6, units = "cm", scale = 2, device = cairo_pdf)
ggsave(file.path(output_dir, "08_pcoa_plot.png"), p_pcoa,
       width = 8, height = 6, units = "cm", dpi = 600, scale = 2)



cat("\n========================================\n")
cat("✅ Beta多样性分析完成（Cailliez修正）\n")
cat("📂 结果保存在:", output_dir, "\n")
cat("========================================\n")
cat("\n输出文件列表:\n")
cat("  01_bray_curtis_distance_matrix.csv - Bray-Curtis距离矩阵\n")
cat("  02_pcoa_scores.csv - PCoA得分（样本坐标）\n")
cat("  03_pcoa_eigenvalues.csv - 特征值及解释方差\n")
cat("  04_permanova_results.txt - PERMANOVA整体检验结果\n")
cat("  05_anosim_results.txt - ANOSIM检验结果\n")
cat("  07_group_centroids.csv - 各组质心坐标\n")
cat("  08_pcoa_plot.pdf/png - PCoA排序图（含PERMANOVA标注）\n")
