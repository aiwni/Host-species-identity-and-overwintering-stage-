
if (!exists("PROJECT_DIR")) {
  .ofile <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (is.null(.ofile) || !nzchar(.ofile)) {
    .f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    .ofile <- if (length(.f)) sub("^--file=", "", .f[1]) else file.path(getwd(), "modules", "placeholder.R")
  }
  PROJECT_DIR <- normalizePath(file.path(dirname(.ofile), "..", ".."), winslash = "/", mustWork = FALSE)
}

suppressPackageStartupMessages({library(readxl); library(edgeR); library(vegan)})

DATA_DIR <- file.path(PROJECT_DIR, "数据原表", "功能预测")
OUT_DIR  <- file.path(PROJECT_DIR, "输出_抽平", "Fig5_功能预测", "统一标准化")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

ko_abund <- as.data.frame(read_excel(file.path(DATA_DIR, "GROUP", "KO_abundance.xlsx")))
rownames(ko_abund) <- ko_abund[, 1]
ko_abund <- ko_abund[, -1]
cat("总表:", nrow(ko_abund), "KO ×", ncol(ko_abund), "样本\n")

read_groups <- function(f) {
  d <- read_excel(file.path(DATA_DIR, f), sheet = "Sheet1")
  colnames(d) <- c("Sample", "Group")
  d
}
g_group <- read_groups(file.path("GROUP", "group.xlsx"))
g_afa   <- read_groups(file.path("AFA",   "AFA.xlsx"))
g_acy   <- read_groups(file.path("ACY",   "ACY.xlsx"))

g_group <- g_group[!is.na(g_group$Sample) & !is.na(g_group$Group), ]
g_afa   <- g_afa[!is.na(g_afa$Sample) & !is.na(g_afa$Group), ]
g_acy   <- g_acy[!is.na(g_acy$Sample) & !is.na(g_acy$Group), ]
meta_stage <- rbind(g_afa, g_acy)
all_meta <- data.frame(Sample = unique(c(meta_stage$Sample, g_group$Sample)))
sp_map <- character(nrow(all_meta)); names(sp_map) <- all_meta$Sample
sp_map[g_afa$Sample] <- "Afa"
sp_map[g_acy$Sample] <- "Acy"
sp_map[g_group$Sample[g_group$Group == "Aan"]] <- "Aan"
sp_map[g_group$Sample[g_group$Group == "Aal"]] <- "Aal"
if (any(sp_map == "")) stop("存在未识别物种的样本: ", paste(names(sp_map)[sp_map == ""], collapse = ", "))
all_meta$Species <- unname(sp_map[all_meta$Sample])
stage_label <- ifelse(all_meta$Species == "Afa",
                      g_afa$Group[match(all_meta$Sample, g_afa$Sample)],
                      ifelse(all_meta$Species == "Acy",
                             g_acy$Group[match(all_meta$Sample, g_acy$Sample)], "b"))
all_meta$Stage <- sub("^[A-Za-z]+-", "", stage_label)
stopifnot(!anyDuplicated(all_meta$Sample), nrow(all_meta) == 96)
cat("论文样本数:", nrow(all_meta), "(应为 96)\n")

ko96 <- as.matrix(ko_abund[, all_meta$Sample, drop = FALSE])
storage.mode(ko96) <- "numeric"
ko96[is.na(ko96)] <- 0
ko96[ko96 < 0]  <- 0

keep <- rowSums(cpm(ko96) > 1) >= 3
ko96 <- ko96[keep, , drop = FALSE]
cat("过滤后 KO:", nrow(ko96), "\n")

dge <- DGEList(counts = ko96)
dge <- calcNormFactors(dge, method = "TMM")
cpm_mat <- cpm(dge, log = FALSE)
log2cpm <- cpm(dge, log = TRUE, prior.count = 1)

presence_group <- function(grp) {
  if (grepl("-", grp)) {
    s <- all_meta$Sample[paste0(all_meta$Species, "-", all_meta$Stage) == grp]
  } else {
    s <- g_group$Sample[g_group$Group == grp]
  }
  rownames(cpm_mat)[rowSums(cpm_mat[, s, drop = FALSE] > 1) > length(s) * 0.5]
}

run_venn <- function(grps, label) {
  sets <- lapply(grps, presence_group)
  names(sets) <- grps
  common <- Reduce(intersect, sets)
  union_n <- length(unique(unlist(sets)))
  cat(sprintf("\n[%s] 并集 %d | 共有 %d (%.1f%%)\n", label, union_n, length(common),
              if (union_n > 0) 100 * length(common) / union_n else NA))
  for (g in grps) {
    others <- setdiff(grps, g)
    uniq <- length(setdiff(sets[[g]], Reduce(union, sets[others])))
    cat(sprintf("  %-6s 检出 %d | 特有 %d\n", g, length(sets[[g]]), uniq))
  }
  data.frame(Compare = label, Group = grps,
             Detected = lengths(sets),
             Union = union_n, Shared = length(common),
             stringsAsFactors = FALSE)
}

four <- run_venn(c("Aal", "Aan", "Acy", "Afa"), "Four species")
afa  <- run_venn(c("Afa-b", "Afa-m", "Afa-a"), "Afa stages")
acy  <- run_venn(c("Acy-b", "Acy-m", "Acy-a"), "Acy stages")

afab_four <- presence_group("Afa")
afab_stage <- presence_group("Afa-b")
acyb_four  <- presence_group("Acy")
acyb_stage <- presence_group("Acy-b")
cat("\n===== check =====\n")
cat("Afa-b: 四物种处", length(afab_four), "个 | 阶段处", length(afab_stage),
    "个 | 集合相同:", setequal(afab_four, afab_stage), "\n")
cat("Acy-b: 四物种处", length(acyb_four), "个 | 阶段处", length(acyb_stage),
    "个 | 集合相同:", setequal(acyb_four, acyb_stage), "\n")
stopifnot(setequal(afab_four, afab_stage), setequal(acyb_four, acyb_stage))

run_pcoa <- function(grps, label) {
  if (grepl("-", grps[1])) {
    g_key <- paste0(all_meta$Species, "-", all_meta$Stage)
  } else {
    g_key <- setNames(g_group$Group, g_group$Sample)[all_meta$Sample]
  }
  s <- all_meta$Sample[g_key %in% grps]
  g <- factor(g_key[match(s, all_meta$Sample)], levels = grps)
  d <- dist(t(log2cpm[, s, drop = FALSE]), method = "euclidean")
  pc <- cmdscale(d, k = 5, eig = TRUE)
  pos_eig <- pc$eig[pc$eig > 0]
  pvar <- round(pc$eig[1:2] / sum(pos_eig) * 100, 2)
  set.seed(20261204)
  perm <- adonis2(d ~ g, permutations = 9999)
  cat(sprintf("\n[%s] PERMANOVA R2 = %.4f, P = %s | PCoA %.2f%% / %.2f%%\n",
              label, perm$R2[1], format(perm$`Pr(>F)`[1], digits = 3), pvar[1], pvar[2]))
  writeLines(capture.output(print(perm)),
             file.path(OUT_DIR, paste0("PERMANOVA_", gsub(" ", "_", label), "_9999.txt")))
  data.frame(Compare = label, R2 = perm$R2[1], P = perm$`Pr(>F)`[1],
             PCoA1 = pvar[1], PCoA2 = pvar[2])
}
perm_four <- run_pcoa(c("Aal", "Aan", "Acy", "Afa"), "Four species")
perm_afa  <- run_pcoa(c("Afa-b", "Afa-m", "Afa-a"), "Afa stages")
perm_acy  <- run_pcoa(c("Acy-b", "Acy-m", "Acy-a"), "Acy stages")


venn_out <- rbind(four, afa, acy)
perm_out <- rbind(perm_four, perm_afa, perm_acy)
perm_out$Transform <- "TMM+log2CPM"
write.csv(venn_out, file.path(OUT_DIR, "KO_统一标准化_韦恩数字.csv"), row.names = FALSE)
write.csv(perm_out, file.path(OUT_DIR, "KO_统一标准化_PERMANOVA.csv"), row.names = FALSE)

for (grps in list(c("Aal","Aan","Acy","Afa"), c("Afa-b","Afa-m","Afa-a"), c("Acy-b","Acy-m","Acy-a"))) {
  sets <- lapply(grps, presence_group); names(sets) <- grps
  common <- Reduce(intersect, sets)
  fn <- paste0("common_KOs_", paste(grps, collapse = "_"), ".csv")
  write.csv(data.frame(KO = common), file.path(OUT_DIR, fn), row.names = FALSE)
}
cat("\n输出:", OUT_DIR, "\n")
