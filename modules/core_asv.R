
if (!exists("PROJECT_DIR")) {
  .ofile <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (is.null(.ofile) || !nzchar(.ofile)) {
    .f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    .ofile <- if (length(.f)) sub("^--file=", "", .f[1]) else file.path(getwd(), "modules", "placeholder.R")
  }
  PROJECT_DIR <- normalizePath(file.path(dirname(.ofile), "..", ".."), winslash = "/", mustWork = FALSE)
}

setwd(file.path(PROJECT_DIR, "数据原表"))

library(tidyverse)
library(readxl)
library(VennDiagram)
library(grid)
library(vegan)
library(ggplot2)
library(patchwork)
library(FSA)
library(rstatix)
library(ggpubr)
library(ggprism)
library(scales)

file_path <- "01_豆雁_Afa_36样本.xlsx"
available_sheets <- excel_sheets(file_path)
cat("可用的sheet:", available_sheets, "\n")

otu_sheet <- grep("OTU|ASV|otu|asv|abundance", available_sheets, value = TRUE, ignore.case = TRUE)[1]
if (is.na(otu_sheet)) stop("找不到 OTU sheet（需含 OTU/ASV/abundance 字样）: ",
                           paste(available_sheets, collapse = ", "))

group_sheet <- grep("Group|group|分组|metadata", available_sheets, value = TRUE, ignore.case = TRUE)[1]
if (is.na(group_sheet)) stop("找不到分组 sheet（需含 Group/分组/metadata 字样）: ",
                             paste(available_sheets, collapse = ", "))

tax_sheet <- grep("Taxonomy|tax|分类|taxonomy", available_sheets, value = TRUE, ignore.case = TRUE)[1]
if (is.na(tax_sheet)) stop("找不到 Taxonomy 分类注释 sheet（需含 Taxonomy/tax/分类 字样）: ",
                           paste(available_sheets, collapse = ", "))

cat("使用以下sheet:\n")
cat("  OTU表:", otu_sheet, "\n")
cat("  分组表:", group_sheet, "\n")
cat("  分类表:", tax_sheet, "\n")

otu <- read_excel(file_path, sheet = otu_sheet)
otu <- as.data.frame(otu)
rownames(otu) <- otu$ASV
otu$ASV <- NULL
otu <- otu[, !colnames(otu) %in% c("NA.")]
stopifnot(!anyDuplicated(rownames(otu)))

otu_m <- as.matrix(otu); storage.mode(otu_m) <- "numeric"
set.seed(20261204)
otu_m <- t(vegan::rrarefy(t(otu_m), sample = min(colSums(otu_m))))
otu <- as.data.frame(otu_m)

group <- read_excel(file_path, sheet = group_sheet)
group <- as.data.frame(group)
colnames(group)[1] <- "SampleID"

if(tax_sheet %in% available_sheets) {
  tax <- read_excel(file_path, sheet = tax_sheet)
  tax <- as.data.frame(tax)
  tax_id_col <- names(tax)[1]
  stopifnot(all(rownames(otu) %in% tax[[tax_id_col]]))
} else {
  tax <- NULL
}

group_cols <- colnames(group)
species_col <- grep("Species|Group|species|group|分组|物种", group_cols, value = TRUE, ignore.case = TRUE)[1]

if(is.na(species_col)) {

  species_col <- group_cols[2]
  cat("未找到Species/Group列，使用列:", species_col, "\n")
} else {
  cat("使用分组列:", species_col, "\n")
}

sample_info <- group[, c("SampleID", species_col)]
colnames(sample_info)[2] <- "Species"
sample_info <- sample_info[!is.na(sample_info$SampleID), ]
group_data <- sample_info

common_samples <- intersect(colnames(otu), sample_info$SampleID)

if (length(common_samples) != ncol(otu) || length(common_samples) != nrow(sample_info)) {
  stop(sprintf("样本不匹配：OTU %d 列 vs 分组 %d 行，交集 %d。请检查数据。",
               ncol(otu), nrow(sample_info), length(common_samples)))
}
otu <- otu[, common_samples]
sample_info <- sample_info[sample_info$SampleID %in% common_samples, ]
sample_info <- sample_info[match(common_samples, sample_info$SampleID), ]

cat("样本数:", ncol(otu), "\n")
cat("物种/分组:", unique(sample_info$Species), "\n")

otu_matrix <- as.matrix(otu)

otu_rel <- sweep(otu_matrix, 2, colSums(otu_matrix), "/")

prevalence <- rowMeans(otu_rel > 0)

mean_abundance <- rowMeans(otu_rel)

prev_threshold <- 0.5
abund_threshold <- 0.001

core_asv <- rownames(otu_rel)[prevalence > prev_threshold & mean_abundance > abund_threshold]

cat("核心ASV数量:", length(core_asv), "\n")

species_list <- unique(sample_info$Species)
cat("物种:", species_list, "\n")

species_core_asv <- list()
for(sp in species_list) {
  sp_samples <- sample_info$SampleID[sample_info$Species == sp]
  sp_otu <- otu_rel[, sp_samples, drop = FALSE]
  sp_prevalence <- rowMeans(sp_otu > 0)
  sp_mean_abund <- rowMeans(sp_otu)
  sp_core <- rownames(sp_otu)[sp_prevalence > 0.5 & sp_mean_abund > 0.001]
  species_core_asv[[sp]] <- sp_core
  cat(sp, "核心ASV数量:", length(sp_core), "\n")
}

cat("\n=== 生成韦恩图 ===\n")

nature_colors_all <- c(
  "#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F", "#7E6148"
)
names(nature_colors_all) <- c("Aan", "Aal", "Afa", "Acy", "Extra1", "Extra2")

n_species <- length(species_list)
if(n_species <= length(nature_colors_all)) {
  nature_colors <- nature_colors_all[1:n_species]
  names(nature_colors) <- species_list
} else {
  nature_colors <- rainbow(n_species)
  names(nature_colors) <- species_list
}

venn_list <- species_core_asv

calculate_venn_values <- function(venn_list) {
  sets <- venn_list
  n <- length(sets)
  all_elements <- unique(unlist(sets))
  total <- length(all_elements)

  get_unique_intersect <- function(indices) {
    if(length(indices) == 0) return(character(0))

    elements <- sets[[indices[1]]]
    if(length(indices) > 1) {
      for(i in indices[-1]) {
        elements <- intersect(elements, sets[[i]])
      }
    }

    other <- setdiff(1:n, indices)
    for(i in other) {
      elements <- setdiff(elements, sets[[i]])
    }
    return(elements)
  }

  results <- list()
  results$total <- total

  results$single <- list()
  for(i in 1:n) {
    results$single[[i]] <- length(get_unique_intersect(i))
  }

  if(n >= 2) {
    results$pairs <- list()
    for(i in 1:(n-1)) {
      for(j in (i+1):n) {
        key <- paste0("pair_", i, "_", j)
        results$pairs[[key]] <- length(get_unique_intersect(c(i, j)))
      }
    }
  }

  results$all_shared <- length(get_unique_intersect(1:n))

  return(results)
}

venn_values <- calculate_venn_values(venn_list)
total_core <- venn_values$total

cat(sprintf("\n总核心ASV数: %d\n", total_core))

if(n_species >= 2 && n_species <= 4) {
  pdf(paste0("Figure_1_Venn_CoreASVs_", n_species, "groups.pdf"), width = 12, height = 12)

  venn.plot <- venn.diagram(
    x = venn_list,
    category.names = names(venn_list),
    filename = NULL,
    output = TRUE,

    lwd = 5,
    lty = "solid",
    col = "white",
    fill = nature_colors[names(venn_list)],
    alpha = 0.35,

    euler.d = FALSE,
    scaled = FALSE,
    rotation.degree = 0,

    cex = 1.5,
    fontface = "bold",
    fontfamily = "serif",

    cat.cex = 1.8,
    cat.fontface = "bold",
    cat.fontfamily = "serif",
    cat.default.pos = "outer",
    cat.dist = 0.1,

    print.mode = c("raw", "percent"),
    sigdigits = 1,

    margin = 0.15,

    resolution = 600
  )

  grid.newpage()
  pushViewport(viewport(width = 0.85, height = 0.85))
  grid.draw(venn.plot)
  dev.off()

  png(paste0("Figure_1_Venn_CoreASVs_", n_species, "groups.png"), width = 3600, height = 3600, res = 400)
  grid.newpage()
  pushViewport(viewport(width = 0.85, height = 0.85))
  grid.draw(venn.plot)
  dev.off()

  cat("✅ 韦恩图已保存\n")
} else if(n_species > 4) {
  cat("⚠ 分组数超过4个，韦恩图仅支持2-4个分组\n")
  cat("  建议选择最重要的4个分组进行韦恩图展示\n")
} else {
  cat("⚠ 分组数不足2个，无法生成韦恩图\n")
}

COHORT <- "AFA"
CORE_OUT <- file.path(file.path(PROJECT_DIR, "输出_抽平", "核心ASV"), COHORT)
dir.create(CORE_OUT, recursive = TRUE, showWarnings = FALSE)

cat("\n=== 生成核心ASV统计总表 ===\n")

venn_values <- calculate_venn_values(venn_list)
total_core <- length(unique(unlist(venn_list)))

species_core_count <- sapply(venn_list, length)

core_summary_table <- data.frame(
  Category = c(
    "Total unique core ASVs",
    paste("Core ASVs in", names(venn_list)),
    "Shared by all species"
  ),
  Count = c(
    total_core,
    species_core_count,
    venn_values$all_shared
  ),
  Percentage = round(c(
    total_core / total_core * 100,
    species_core_count / total_core * 100,
    venn_values$all_shared / total_core * 100
  ), 1)
)

cat("\n========================================\n")
cat("          核心ASV统计总表\n")
cat("========================================\n")
print(core_summary_table, row.names = FALSE)

write.csv(core_summary_table, file.path(CORE_OUT, "Table_CoreASV_Summary.csv"), row.names = FALSE)

core_membership <- data.frame(
  ASV = unlist(venn_list),
  Group = rep(names(venn_list), lengths(venn_list)),
  stringsAsFactors = FALSE
)
write.csv(core_membership, file.path(CORE_OUT, "Core_ASV_membership.csv"), row.names = FALSE)

cat("\n✅ 核心ASV统计总表已保存: Table_CoreASV_Summary.csv\n")

