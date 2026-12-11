
if (!exists("PROJECT_DIR")) {
  .ofile <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (is.null(.ofile) || !nzchar(.ofile)) {
    .f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    .ofile <- if (length(.f)) sub("^--file=", "", .f[1]) else file.path(getwd(), "modules", "placeholder.R")
  }
  PROJECT_DIR <- normalizePath(file.path(dirname(.ofile), "..", ".."), winslash = "/", mustWork = FALSE)
}

BATCH <- c("Four", "Afa", "Acy")
COHORT <- BATCH[1]
CFG <- list(
  Four = list(file = file.path(PROJECT_DIR, "数据原表", "03_四物种_48样本.xlsx"),
              groups = c("Aal", "Aan", "Acy", "Afa"),
              out = file.path(PROJECT_DIR, "输出_抽平", "Fig2_alpha", "Four_Alpha_Diversity_Results")),
  Afa  = list(file = file.path(PROJECT_DIR, "数据原表", "01_豆雁_Afa_36样本.xlsx"),
              groups = c("Afa-b", "Afa-m", "Afa-a"),
              out = file.path(PROJECT_DIR, "输出_抽平", "Fig2_alpha", "Afa_Alpha_Diversity_Results")),
  Acy  = list(file = file.path(PROJECT_DIR, "数据原表", "02_鸿雁_Acy_36样本.xlsx"),
              groups = c("Acy-b", "Acy-m", "Acy-a"),
              out = file.path(PROJECT_DIR, "输出_抽平", "Fig2_alpha", "Acy_Alpha_Diversity_Results"))
)
CUR <- CFG[[COHORT]]

library(vegan)

library(phyloseq)

library(readxl)

library(ggplot2)

library(dplyr)

library(tibble)

library(tidyr)

library(rstatix)

library(multcompView)

library(showtext)

font_add("Times", regular = "times.ttf", bold = "timesbd.ttf", italic = "timesi.ttf", bolditalic = "timesbi.ttf")

font_add("SimSun", regular = "simsun.ttc", bold = "simsun.ttc")

showtext_auto()

output_dir <- CUR$out

if(!dir.exists(output_dir)) {

  dir.create(output_dir, recursive = TRUE)

}

otu_raw <- read_excel(CUR$file, sheet = "OTU")

group <- read_excel(CUR$file, sheet = "Group")

tax <- read_excel(CUR$file, sheet = "Taxonomy")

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

group_df <- as.data.frame(group)

group_df$Group <- factor(group_df$Group, levels = CUR$groups)

tax_mat <- as.data.frame(tax)

rownames(tax_mat) <- tax_mat[, 1]

tax_mat <- tax_mat[, -1, drop = FALSE]

tax_mat <- as.matrix(tax_mat)

OTU <- otu_table(otu_mat, taxa_are_rows = TRUE)

TAX <- tax_table(tax_mat)

samples <- sample_data(group_df)

sample_names(samples) <- samples$SampleID

ps <- phyloseq(OTU, TAX, samples)

alpha_div <- estimate_richness(ps, measures = c("ACE", "Shannon", "Simpson"))

alpha_div <- rownames_to_column(alpha_div, var = "SampleID")

alpha_div <- merge(alpha_div, group_df, by = "SampleID")

remove_outliers <- function(data, value_col, group_col) {

  data_clean <- data.frame()

  for(g in unique(data[[group_col]])) {

    group_data <- data[data[[group_col]] == g, ]

    Q1 <- quantile(group_data[[value_col]], 0.25)

    Q3 <- quantile(group_data[[value_col]], 0.75)

    IQR_val <- Q3 - Q1

    lower_bound <- Q1 - 1.5 * IQR_val

    upper_bound <- Q3 + 1.5 * IQR_val

    group_data_clean <- group_data[group_data[[value_col]] >= lower_bound &

                                     group_data[[value_col]] <= upper_bound, ]

    data_clean <- rbind(data_clean, group_data_clean)

  }

  return(data_clean)

}

get_significance_letters <- function(data, value_col, group_col) {

  kw_result <- kruskal.test(as.formula(paste(value_col, "~", group_col)), data = data)

  if(kw_result$p.value < 0.05) {

    dunn_result <- data %>%

      dunn_test(as.formula(paste(value_col, "~", group_col)), p.adjust.method = "BH")

    groups <- levels(data[[group_col]])

    n <- length(groups)

    p_matrix <- matrix(1, nrow = n, ncol = n)

    rownames(p_matrix) <- groups

    colnames(p_matrix) <- groups

    for(i in 1:nrow(dunn_result)) {

      g1 <- as.character(dunn_result$group1[i])

      g2 <- as.character(dunn_result$group2[i])

      p_matrix[g1, g2] <- dunn_result$p.adj[i]

      p_matrix[g2, g1] <- dunn_result$p.adj[i]

    }

    letters <- multcompLetters(p_matrix, threshold = 0.05)$Letters

    letters_df <- data.frame(

      Group = names(letters),

      Letters = letters,

      stringsAsFactors = FALSE

    )

    return(letters_df)

  } else {

    groups <- levels(data[[group_col]])

    letters_df <- data.frame(

      Group = groups,

      Letters = rep("a", length(groups)),

      stringsAsFactors = FALSE

    )

    return(letters_df)

  }

}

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

    legend.position = "none",

    strip.background = element_blank(),

    strip.text = element_text(color = "black", size = 8, face = "bold", family = "Times")

  )

nature_fill <- c("#E64B3580", "#4DBBD580", "#00A08780", "#3C548880", "#F39B7F80")

nature_color <- c("#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F")

plot_alpha_with_letters <- function(data, y_var, y_label, title, fill_colors, line_colors) {

  letters_df <- get_significance_letters(data, y_var, "Group")

  data_with_letters <- merge(data, letters_df, by = "Group")

  letter_positions <- data_with_letters %>%

    group_by(Group, Letters) %>%

    summarise(

      y_pos = max(!!sym(y_var)) + (max(!!sym(y_var)) - min(!!sym(y_var))) * 0.1,

      .groups = "drop"

    )

  p <- ggplot(data_with_letters, aes(x = Group, y = !!sym(y_var))) +

    geom_boxplot(

      aes(fill = Group),

      width = 0.5,

      outlier.shape = NA,

      alpha = 0.3,

      linewidth = 0,

      color = NA

    ) +

    geom_boxplot(

      aes(color = Group),

      width = 0.5,

      outlier.shape = NA,

      alpha = 0,

      linewidth = 0.4,

      fill = NA

    ) +

    geom_jitter(

      aes(fill = Group),

      width = 0.15,

      size = 1.8,

      alpha = 0.8,

      shape = 21,

      stroke = 0.3,

      color = "#FFFFFF80"

    ) +

    geom_text(

      data = letter_positions,

      aes(x = Group, y = y_pos, label = Letters),

      size = 3,

      fontface = "bold",

      family = "Times",

      vjust = -0.5

    ) +

    scale_fill_manual(values = fill_colors) +

    scale_color_manual(values = line_colors) +

    labs(x = "Group", y = y_label, title = title) +

    nature_theme

  return(p)

}

n_groups <- length(unique(alpha_div$Group))

my_fill <- nature_fill[1:n_groups]

my_color <- nature_color[1:n_groups]

p_shannon <- plot_alpha_with_letters(alpha_div, "Shannon", "Shannon index",

                                     "Shannon diversity", my_fill, my_color)

ggsave(file.path(output_dir, "04_shannon_boxplot.pdf"), p_shannon,

       width = 6, height = 5, units = "cm", scale = 2, device = cairo_pdf)

ggsave(file.path(output_dir, "04_shannon_boxplot.png"), p_shannon,

       width = 6, height = 5, units = "cm", dpi = 600, scale = 2)

p_simpson <- plot_alpha_with_letters(alpha_div, "Simpson", "Simpson index",

                                     "Simpson diversity", my_fill, my_color)

ggsave(file.path(output_dir, "05_simpson_boxplot.pdf"), p_simpson,

       width = 6, height = 5, units = "cm", scale = 2, device = cairo_pdf)

ggsave(file.path(output_dir, "05_simpson_boxplot.png"), p_simpson,

       width = 6, height = 5, units = "cm", dpi = 600, scale = 2)

p_ace <- plot_alpha_with_letters(alpha_div, "ACE", "ACE index",

                                 "ACE richness", my_fill, my_color)

ggsave(file.path(output_dir, "08_ace_boxplot.pdf"), p_ace,

       width = 6, height = 5, units = "cm", scale = 2, device = cairo_pdf)

ggsave(file.path(output_dir, "08_ace_boxplot.png"), p_ace,

       width = 6, height = 5, units = "cm", dpi = 600, scale = 2)

write.csv(group_df, file.path(output_dir, "01_group_info.csv"), row.names = FALSE)

write.csv(alpha_div, file.path(output_dir, "02_alpha_diversity_per_sample.csv"), row.names = FALSE)

alpha_summary <- alpha_div %>%

  group_by(Group) %>%

  summarise(



    ACE_mean = mean(ACE), ACE_sd = sd(ACE),

    Shannon_mean = mean(Shannon), Shannon_sd = sd(Shannon),

    Simpson_mean = mean(Simpson), Simpson_sd = sd(Simpson),

    .groups = "drop"

  )

shannon_letters <- get_significance_letters(alpha_div, "Shannon", "Group")

simpson_letters <- get_significance_letters(alpha_div, "Simpson", "Group")

ace_letters <- get_significance_letters(alpha_div, "ACE", "Group")

alpha_summary$Shannon_letters <- shannon_letters$Letters[match(alpha_summary$Group, shannon_letters$Group)]

alpha_summary$Simpson_letters <- simpson_letters$Letters[match(alpha_summary$Group, simpson_letters$Group)]

alpha_summary$ACE_letters <- ace_letters$Letters[match(alpha_summary$Group, ace_letters$Group)]

write.csv(alpha_summary, file.path(output_dir, "03_alpha_diversity_summary_by_group.csv"), row.names = FALSE)

sens_dir <- file.path(output_dir, "敏感性_IQR剔除")

dir.create(sens_dir, recursive = TRUE, showWarnings = FALSE)

sens_letters <- data.frame(

  Group = levels(group_df$Group),

  Shannon = get_significance_letters(remove_outliers(alpha_div, "Shannon", "Group"), "Shannon", "Group")$Letters,

  Simpson = get_significance_letters(remove_outliers(alpha_div, "Simpson", "Group"), "Simpson", "Group")$Letters,



  ACE = get_significance_letters(remove_outliers(alpha_div, "ACE", "Group"), "ACE", "Group")$Letters

)

write.csv(sens_letters, file.path(sens_dir, "09_significance_letters_IQR剔除版.csv"), row.names = FALSE)

all_letters <- data.frame(

  Group = levels(group_df$Group),

  Shannon = shannon_letters$Letters,

  Simpson = simpson_letters$Letters,



  ACE = ace_letters$Letters

)

write.csv(all_letters, file.path(output_dir, "09_significance_letters.csv"), row.names = FALSE)

n_report <- do.call(rbind, lapply(c("Shannon", "Simpson", "ACE"), function(m) {

  raw_n <- as.data.frame(table(alpha_div$Group))

  clean <- remove_outliers(alpha_div, m, "Group")

  clean_n <- as.data.frame(table(clean$Group))

  data.frame(Metric = m,

             Group = raw_n$Var1,

             n_before = raw_n$Freq,

             n_after_1.5IQR = clean_n$Freq[match(raw_n$Var1, clean_n$Var1)],

             stringsAsFactors = FALSE)

}))

write.csv(n_report, file.path(output_dir, "13_sample_n_before_after_outlier_removal.csv"), row.names = FALSE)

cat("\n各组剔除离群值前后的样本数已保存: 13_sample_n_before_after_outlier_removal.csv\n")

cat("\nAnalysis complete! Results saved in:", output_dir, "\n")

cat("Fonts: Times New Roman for text, SimSun for Chinese\n")

