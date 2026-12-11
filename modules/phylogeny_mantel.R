
if (!exists("PROJECT_DIR")) {
  .ofile <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (is.null(.ofile) || !nzchar(.ofile)) {
    .f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    .ofile <- if (length(.f)) sub("^--file=", "", .f[1]) else file.path(getwd(), "modules", "placeholder.R")
  }
  PROJECT_DIR <- normalizePath(file.path(dirname(.ofile), "..", ".."), winslash = "/", mustWork = FALSE)
}

setwd(file.path(PROJECT_DIR, "数据原表", "系统发育"))

library(readxl)
library(vegan)
library(ape)
library(phangorn)
library(phytools)
dir.create(file.path(PROJECT_DIR, "输出_抽平", "Fig3_beta", "系统发育"), recursive = TRUE, showWarnings = FALSE)

otu_raw <- read_excel(file.path(PROJECT_DIR, "数据原表", "03_四物种_48样本.xlsx"), sheet = "OTU")
group_raw <- read_excel(file.path(PROJECT_DIR, "数据原表", "03_四物种_48样本.xlsx"), sheet = "Group")

otu_mat <- as.data.frame(otu_raw)
rownames(otu_mat) <- otu_mat$ASV
otu_mat <- otu_mat[, -1]
otu_mat <- t(otu_mat)
RARE_DEPTH <- min(rowSums(otu_mat))
set.seed(20261204)
otu_mat <- vegan::rrarefy(otu_mat, sample = RARE_DEPTH)
cat("抽平深度:", RARE_DEPTH, "reads; 样本数:", nrow(otu_mat), "\n")

group_df <- as.data.frame(group_raw)
rownames(group_df) <- group_df$SampleID

common_samples <- intersect(rownames(otu_mat), rownames(group_df))
if (length(common_samples) != nrow(otu_mat) || length(common_samples) != nrow(group_df)) {
  stop(sprintf("系统发育分析样本匹配不完整：OTU %d vs 分组 %d，交集 %d",
               nrow(otu_mat), nrow(group_df), length(common_samples)))
}
otu_mat <- otu_mat[common_samples, ]
group_df <- group_df[common_samples, , drop = FALSE]
otu_mat <- otu_mat[, colSums(otu_mat) > 0]

host_col <- c("Aan"="#E41A1C", "Aal"="#377EB8", "Afa"="#4DAF4A", "Acy"="#984EA3")

tree_labels <- c(
  "Aan" = "灰雁\n(Anser anser)",
  "Aal" = "白额雁\n(Anser albifrons)",
  "Afa" = "豆雁\n(Anser fabalis)",
  "Acy" = "鸿雁\n(Anser cygnoides)"
)

cat("========================================\n")
cat("步骤1: 选序列\n")
cat("========================================\n")

raw_seqs <- read.FASTA("anser_COI_sequences.fasta")

extract_species <- function(name) {
  if(grepl("Anser anser", name, ignore.case=TRUE)) return("Anser anser")
  if(grepl("Anser albifrons", name, ignore.case=TRUE)) return("Anser albifrons")
  if(grepl("Anser fabalis", name, ignore.case=TRUE)) return("Anser fabalis")
  if(grepl("Anser cygnoides", name, ignore.case=TRUE)) return("Anser cygnoides")
  return(NA)
}

species_info <- sapply(names(raw_seqs), extract_species)
target_species <- c("Anser anser", "Anser albifrons", "Anser fabalis", "Anser cygnoides")
selected_seqs <- list()

for(sp in target_species) {
  idx <- which(species_info == sp)
  best <- idx[which.max(sapply(idx, function(x) length(raw_seqs[[x]])))]
  selected_seqs[[sp]] <- raw_seqs[[best]]
  cat(sprintf("  %s: %d bp\n", sp, length(raw_seqs[[best]])))
}

tmp_file <- tempfile(pattern = "coi_", fileext = ".fasta")
tmp_lines <- character()
for(sp in names(selected_seqs)) {
  tmp_lines <- c(tmp_lines, paste0(">", sp))
  seq_chr <- unlist(as.character.DNAbin(selected_seqs[sp]))
  bad <- seq_chr[!seq_chr %in% c("a","c","g","t","n","-","A","C","G","T","N")]
  if (length(bad)) stop("序列含非法字符（数字污染复发）: ", paste(unique(bad), collapse=" "))
  tmp_lines <- c(tmp_lines, paste(toupper(seq_chr), collapse=""))
}
writeLines(tmp_lines, tmp_file)

muscle <- "muscle.exe"
aln_out <- tempfile(pattern = "coi_aligned_", fileext = ".fasta")
rc <- system(paste(muscle, "-align", tmp_file, "-output", aln_out))
if (rc != 0) stop("MUSCLE 比对失败，退出码 ", rc)
stopifnot(file.exists(aln_out))

cat("\n========================================\n")
cat("步骤2: 解析比对结果\n")
cat("========================================\n")

lines <- readLines(aln_out)
seqs_list <- list()
current_name <- ""
current_seq <- ""

for(line in lines) {
  if(grepl("^>", line)) {
    if(current_name != "") {
      seqs_list[[current_name]] <- current_seq
    }
    current_name <- sub("^>", "", line)
    current_seq <- ""
  } else {
    current_seq <- paste0(current_seq, trimws(line))
  }
}
all_seq_chr <- unlist(strsplit(unlist(seqs_list), ""))
bad_chr <- all_seq_chr[!all_seq_chr %in% c("A","C","G","T","N","-","a","c","g","t","n")]
if (length(bad_chr)) stop("MUSCLE 输出含非法字符（数字污染）: ", paste(unique(bad_chr), collapse=" "))
if(current_name != "") seqs_list[[current_name]] <- current_seq

cat("读取到", length(seqs_list), "条序列\n")
for(nm in names(seqs_list)) {
  cat(sprintf("  %s: %d bp\n", nm, nchar(seqs_list[[nm]])))
}

all_lengths <- sapply(seqs_list, nchar)
if(length(unique(all_lengths)) != 1) {
  cat("警告: 序列长度不一致!\n")
  print(all_lengths)
  min_len <- min(all_lengths)
  for(nm in names(seqs_list)) {
    seqs_list[[nm]] <- substr(seqs_list[[nm]], 1, min_len)
  }
}

seq_mat <- do.call(rbind, strsplit(unlist(seqs_list), ""))
rownames(seq_mat) <- names(seqs_list)
aligned_dna <- as.DNAbin(seq_mat)

cat("最终DNAbin矩阵:", nrow(aligned_dna), "×", ncol(aligned_dna), "\n")

cat("\n查看前100个碱基:\n")
for(nm in names(seqs_list)) {
  cat(sprintf("  %s: %s...\n", nm, substr(seqs_list[[nm]], 1, 80)))
}

cat("\n========================================\n")
cat("步骤3: 计算遗传距离\n")
cat("========================================\n")

n_seqs <- length(seqs_list)
dist_raw <- matrix(0, n_seqs, n_seqs)
rownames(dist_raw) <- colnames(dist_raw) <- names(seqs_list)

for(i in 1:(n_seqs-1)) {
  for(j in (i+1):n_seqs) {
    s1 <- strsplit(seqs_list[[i]], "")[[1]]
    s2 <- strsplit(seqs_list[[j]], "")[[1]]

    valid <- (s1 != "-") & (s2 != "-") & (s1 != "N") & (s2 != "N") &
      (s1 != "n") & (s2 != "n")
    if(sum(valid) > 0) {
      diff_count <- sum(s1[valid] != s2[valid])
      dist_raw[i,j] <- diff_count / sum(valid)
      dist_raw[j,i] <- dist_raw[i,j]
    }
  }
}

cat("p-distance矩阵:\n")
print(round(dist_raw, 6))

dist_norm <- dist_raw / max(dist_raw)

sp2group <- c("Anser anser"="Aan","Anser albifrons"="Aal",
              "Anser fabalis"="Afa","Anser cygnoides"="Acy")
rownames(dist_norm) <- sp2group[rownames(dist_norm)]
colnames(dist_norm) <- sp2group[colnames(dist_norm)]

all_groups <- c("Aan","Aal","Afa","Acy")
phylo_dist <- matrix(0, 4, 4, dimnames=list(all_groups, all_groups))
for(i in 1:4) for(j in 1:4) if(i!=j) phylo_dist[i,j] <- dist_norm[all_groups[i], all_groups[j]]

cat("\n宿主系统发育距离矩阵 (p-distance, 标准化):\n")
print(round(phylo_dist, 4))

cat("\n========================================\n")
cat("步骤4: 微生物β多样性\n")
cat("========================================\n")

rel_mat <- sweep(otu_mat, 1, rowSums(otu_mat), "/")
bray_dist <- vegdist(rel_mat, method="bray")
bray_mat <- as.matrix(bray_dist)

groups <- c("Aan","Aal","Afa","Acy")
host_bray <- matrix(0, 4, 4, dimnames=list(groups, groups))
for(i in 1:4) for(j in 1:4) if(i!=j) {
  si <- rownames(group_df)[group_df$Group==groups[i]]
  sj <- rownames(group_df)[group_df$Group==groups[j]]
  host_bray[i,j] <- mean(bray_mat[si, sj])
}

cat("微生物Bray-Curtis距离:\n")
print(round(host_bray, 4))

mantel_exact <- function(d1, d2) {
  n <- nrow(d1)
  permn <- function(x) {
    if (length(x) == 1) return(list(x))
    res <- list()
    for (i in seq_along(x)) res <- c(res, lapply(permn(x[-i]), function(s) c(x[i], s)))
    res
  }
  rx <- rank(as.vector(as.dist(d1)))
  r_obs <- cor(rx, rank(as.vector(as.dist(d2))))
  rs <- sapply(permn(seq_len(n)), function(p) {
    d2p <- d2[p, p, drop = FALSE]
    cor(rx, rank(as.vector(as.dist(d2p))))
  })
  list(statistic = r_obs, signif = mean(abs(rs) >= abs(r_obs)), nperm = length(rs))
}
mantel_result <- mantel_exact(phylo_dist, host_bray)
cat("\nMantel（双边，24 排列全枚举）: r =", round(mantel_result$statistic,4),
    "P =", round(mantel_result$signif,4), "\n")

host_tree <- nj(as.dist(phylo_dist))
host_tree$tip.label <- tree_labels[host_tree$tip.label]

upgma_tree <- upgma(as.dist(host_bray))
upgma_tree$tip.label <- tree_labels[upgma_tree$tip.label]

nj_tree <- nj(as.dist(host_bray))
nj_tree$tip.label <- tree_labels[nj_tree$tip.label]

host_coph <- cophenetic(host_tree)
upgma_coph <- cophenetic(upgma_tree)
nj_coph <- cophenetic(nj_tree)

coph_upgma <- mantel_exact(host_coph, upgma_coph)
coph_nj <- mantel_exact(host_coph, nj_coph)
rf_upgma <- RF.dist(host_tree, upgma_tree, normalize=TRUE)
rf_nj <- RF.dist(host_tree, nj_tree, normalize=TRUE)

cat("\n树比较:\n")
cat("  UPGMA vs 宿主: r =", round(coph_upgma$statistic, 4), "RF =", round(rf_upgma, 4), "\n")
cat("  NJ vs 宿主:    r =", round(coph_nj$statistic, 4), "RF =", round(rf_nj, 4), "\n")

pdf(file.path(PROJECT_DIR, "输出_抽平", "Fig3_beta", "系统发育", "宿主树_vs_UPGMA_树对接.pdf"), width=14, height=9)
obj <- cophylo(host_tree, upgma_tree, rotate=TRUE)
plot(obj, main="宿主系统发育树 (COI) vs 微生物UPGMA树",
     link.type="curved", link.lwd=3, link.lty="solid",
     link.col=adjustcolor("grey50", alpha.f=0.6), fsize=1.2, pts=FALSE, cex.main=1.5)
title(sub=bquote(italic(r) == .(round(coph_upgma$statistic,3)) * " | RF=" * .(round(rf_upgma,3))), cex.sub=1.3, line=4)
dev.off()

pdf(file.path(PROJECT_DIR, "输出_抽平", "Fig3_beta", "系统发育", "宿主树_vs_NJ_树对接.pdf"), width=14, height=9)
obj <- cophylo(host_tree, nj_tree, rotate=TRUE)
plot(obj, main="宿主系统发育树 (COI) vs 微生物NJ树",
     link.type="curved", link.lwd=3, link.lty="solid",
     link.col=adjustcolor("grey50", alpha.f=0.6), fsize=1.2, pts=FALSE, cex.main=1.5)
title(sub=bquote(italic(r) == .(round(coph_nj$statistic,3)) * " | RF=" * .(round(rf_nj,3))), cex.sub=1.3, line=4)
dev.off()

pdf(file.path(PROJECT_DIR, "输出_抽平", "Fig3_beta", "系统发育", "三棵树并列对比.pdf"), width=18, height=7)
layout(matrix(c(1,2,3), 1, 3))
par(mar=c(3,2,4,2))
plot(host_tree, main="宿主系统发育树\n(COI, NJ)", cex.main=1.8, edge.width=2.5,
     edge.color="darkgreen", cex=1.3, label.offset=0.02)
axisPhylo(1); add.scale.bar(cex=0.8)
plot(upgma_tree, main="微生物UPGMA树\n(Bray-Curtis)", cex.main=1.8, edge.width=2.5,
     edge.color="steelblue", cex=1.3, label.offset=0.02)
axisPhylo(1); add.scale.bar(cex=0.8)
plot(nj_tree, main="微生物NJ树\n(Bray-Curtis)", cex.main=1.8, edge.width=2.5,
     edge.color="darkorange", cex=1.3, label.offset=0.02)
axisPhylo(1); add.scale.bar(cex=0.8)
dev.off()

write.csv(phylo_dist, file.path(PROJECT_DIR, "输出_抽平", "Fig3_beta", "系统发育", "宿主系统发育距离矩阵_COI.csv"))
write.csv(host_bray, file.path(PROJECT_DIR, "输出_抽平", "Fig3_beta", "系统发育", "微生物BrayCurtis距离矩阵.csv"))
write.csv(data.frame(
  分析=c("Mantel","Cophenetic(UPGMA)","Cophenetic(NJ)","RF(UPGMA)","RF(NJ)"),
  统计量=c(round(mantel_result$statistic,4), round(coph_upgma$statistic,4),
        round(coph_nj$statistic,4), round(rf_upgma,4), round(rf_nj,4)),
  P值=c(round(mantel_result$signif,4), round(coph_upgma$signif,4),
       round(coph_nj$signif,4), NA, NA)
), file.path(PROJECT_DIR, "输出_抽平", "Fig3_beta", "系统发育", "统计结果汇总.csv"), row.names=FALSE)

cat("\n完成！\n")

