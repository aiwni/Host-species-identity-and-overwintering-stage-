
if (!exists("PROJECT_DIR")) {
  .ofile <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (is.null(.ofile) || !nzchar(.ofile)) {
    .f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    .ofile <- if (length(.f)) sub("^--file=", "", .f[1]) else file.path(getwd(), "modules", "placeholder.R")
  }
  PROJECT_DIR <- normalizePath(file.path(dirname(.ofile), "..", ".."), winslash = "/", mustWork = FALSE)
}

suppressPackageStartupMessages({library(readxl); library(vegan)})

DATA <- file.path(PROJECT_DIR, "数据原表")
OUT  <- file.path(PROJECT_DIR, "输出_抽平", "Fig4_组成", "门属差异检验")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

read_set <- function(f, gcol, out_label) {
  otu <- as.data.frame(read_excel(f, sheet = "OTU"))
  tax <- as.data.frame(read_excel(f, sheet = "Taxonomy"))
  g   <- as.data.frame(read_excel(f, sheet = "Group"))
  rownames(otu) <- otu[[1]]; otu <- otu[, -1]
  m <- as.matrix(otu); storage.mode(m) <- "numeric"
  set.seed(20261204)
  m <- t(rrarefy(t(m), sample = min(colSums(m))))
  rel <- sweep(m, 2, colSums(m), "/")

  phy <- tax$Phylum[match(rownames(rel), tax$ASV)]
  gen <- tax$Genus[match(rownames(rel), tax$ASV)]
  phy[is.na(phy) | phy == ""] <- "Unclassified"
  gen[is.na(gen) | gen == ""] <- "Unclassified"
  phy <- sub("^p__", "", phy)
  gen <- sub("^g__", "", gen)
  phy[phy == "Campilobacterota"] <- "Campylobacterota"
  phy_rel <- rowsum(rel, phy)
  gen_rel <- rowsum(rel, gen)
  grp <- g[[gcol]][match(colnames(rel), g$SampleID)]
  if (anyNA(grp)) stop("样本分组匹配失败：存在无分组信息的样本")
  list(phy = phy_rel, gen = gen_rel, grp = grp, label = out_label)
}

sets <- list(
  read_set(file.path(DATA, "01_豆雁_Afa_36样本.xlsx"),
           "Group", "Afa"),
  read_set(file.path(DATA, "02_鸿雁_Acy_36样本.xlsx"),
           "Group", "Acy"),
  read_set(file.path(DATA, "03_四物种_48样本.xlsx"),
           "Group", "Four")
)

test_taxon <- function(rel_mat, grp, taxon, level, label, mode = "preset") {
  x <- rel_mat[taxon, ]
  ok <- !is.na(x)
  if (sum(ok) < 4) return(NULL)
  ng <- length(unique(grp[ok]))
  if (ng < 2) return(NULL)
  p <- if (ng == 2) wilcox.test(x[ok] ~ grp[ok])$p.value
       else kruskal.test(x[ok] ~ grp[ok])$p.value
  gm <- tapply(x[ok], grp[ok], median, na.rm = TRUE)
  gmn <- tapply(x[ok], grp[ok], mean, na.rm = TRUE)
  gs <- sort(unique(as.character(grp[ok])))

  dunn_min_p <- NA_real_
  dunn_max_vs_min <- NA_real_
  if (ng > 2 && !is.na(p) && p < 0.05) {
    if (!requireNamespace("FSA", quietly = TRUE)) {
      stop("FSA 包未安装：多组 KW 显著后必须运行 Dunn 事后检验")
    }
    suppressWarnings({
      dres <- FSA::dunnTest(x[ok] ~ grp[ok], method = "bh")
    })
    dunn_min_p <- min(dres$res$P.adj)
    mm_pair <- paste(gs[which.max(gm)], "-", gs[which.min(gm)])
    mm_rev  <- paste(gs[which.min(gm)], "-", gs[which.max(gm)])
    mm_idx <- which(dres$res$Comparison %in% c(mm_pair, mm_rev))
    dunn_max_vs_min <- if (length(mm_idx) > 0) dres$res$P.adj[mm_idx[1]] else NA_real_

    DUNN_ALL[[length(DUNN_ALL) + 1]] <<- data.frame(
      Analysis_mode = mode,
      Species = label, Level = level, Taxon = taxon,
      Comparison = dres$res$Comparison,
      P_raw = dres$res$P.unadj,
      P_adj_within_taxon = dres$res$P.adj,
      stringsAsFactors = FALSE)
  }
  data.frame(Species = label, Level = level, Taxon = taxon,
             n = sum(ok), n_groups = ng,
             Test = ifelse(ng == 2, "Wilcoxon", "Kruskal-Wallis"),
             Group_max_median = gs[which.max(gm)],
             Group_min_median = gs[which.min(gm)],
             Direction = paste0(gs[which.max(gm)], " > ", gs[which.min(gm)]),
             P_raw = p,
             Dunn_BH_min_Padj = dunn_min_p,
             Dunn_Padj_max_vs_min = dunn_max_vs_min,
             stringsAsFactors = FALSE)
}

taxa_phy <- c("Firmicutes", "Proteobacteria", "Campylobacterota",
              "Bacteroidota", "Actinobacteriota", "Cyanobacteria", "Desulfobacterota",
              "Acidobacteriota", "Fusobacteriota")
taxa_gen <- c("Helicobacter", "Lactobacillus", "Prevotella", "Escherichia-Shigella",
              "Campylobacter", "Terrisporobacter",
              "Clostridium sensu stricto 1")

DUNN_ALL <- list()

run_tests <- function(taxa_phy_vec, taxa_gen_vec = NULL, mode = "preset") {
  if (is.null(taxa_gen_vec)) taxa_gen_vec <- taxa_phy_vec
  res_list <- list()
  for (s in sets) {

    taxa_phy_vec_s <- taxa_phy_vec
    taxa_gen_vec_s <- taxa_gen_vec
    for (t in intersect(rownames(s$phy), taxa_phy_vec_s)) {
      r <- test_taxon(s$phy, s$grp, t, "Phylum", s$label, mode = mode)
      if (!is.null(r)) res_list[[length(res_list) + 1]] <- r
    }
    for (t in intersect(rownames(s$gen), taxa_gen_vec_s)) {
      r <- test_taxon(s$gen, s$grp, t, "Genus", s$label, mode = mode)
      if (!is.null(r)) res_list[[length(res_list) + 1]] <- r
    }
  }
  if (length(res_list) == 0) return(NULL)
  do.call(rbind, res_list)
}

res <- run_tests(taxa_phy, taxa_gen, mode = "preset")

if (!is.null(res)) {

  res$P_adj_BH_within <- ave(as.numeric(res$P_raw), res$Species, res$Level,
                             FUN = function(x) p.adjust(x, "BH"))
  res$P_adj_BH_global <- ave(as.numeric(res$P_raw), res$Species,
                             FUN = function(x) p.adjust(x, "BH"))
}
res <- res[order(res$Species, res$Level, res$P_raw), ]
rownames(res) <- NULL

write.csv(res, file.path(OUT, "门属差异检验结果.csv"), row.names = FALSE)
if (length(DUNN_ALL) > 0) {
  dunn_df <- do.call(rbind, DUNN_ALL)

  dunn_df$P_adj_global_mode <- ave(as.numeric(dunn_df$P_raw),
                                   dunn_df$Analysis_mode, dunn_df$Species,
                                   FUN = function(x) p.adjust(x, "BH"))
  write.csv(dunn_df, file.path(OUT, "门属差异_Dunn完整比较表.csv"), row.names = FALSE)
}
print(res, row.names = FALSE)
cat("\n输出:", OUT, "\n")
