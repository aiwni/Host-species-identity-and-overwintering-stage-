
.master <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
if (is.null(.master) || !nzchar(.master)) {
  .f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  .master <- if (length(.f)) sub("^--file=", "", .f[1]) else file.path(getwd(), "主分析流程.R")
}
CODE_DIR    <- dirname(normalizePath(.master, winslash = "/", mustWork = FALSE))
PROJECT_DIR <- normalizePath(file.path(CODE_DIR, ".."), winslash = "/", mustWork = FALSE)
MOD_DIR     <- file.path(CODE_DIR, "modules")
SEED        <- 20261204

set.seed(SEED)
options(stringsAsFactors = FALSE, warn = 1)

run_file <- function(file, label = basename(file)) {
  cat("\n\n=====", label, "=====\n")
  sys.source(file, envir = new.env(parent = globalenv()), keep.source = FALSE)
}

run_variant <- function(file, patterns, replacements, label) {
  txt <- readLines(file, encoding = "UTF-8", warn = FALSE)
  stopifnot(length(patterns) == length(replacements))
  for (i in seq_along(patterns)) {
    txt <- sub(patterns[i], replacements[i], txt)
    if (!any(grepl(replacements[i], txt, fixed = TRUE))) {
      stop("替换失败：", patterns[i])
    }
  }
  tmp <- tempfile(pattern = paste0(gsub("\\W+", "_", label), "_"), fileext = ".R")
  writeLines(txt, tmp, useBytes = TRUE)
  cat("\n\n=====", label, "=====\n")
  sys.source(tmp, envir = new.env(parent = globalenv()), keep.source = FALSE)
}

for (coh in c("Four", "Afa", "Acy")) {
  run_variant(
    file.path(MOD_DIR, "alpha_diversity.R"),
    patterns = "^COHORT <- BATCH\\[1\\].*$",
    replacements = paste0('COHORT <- "', coh, '"'),
    label = paste0("alpha: ", coh)
  )
}

run_file(file.path(MOD_DIR, "beta_diversity.R"), "beta: four species")

run_file(file.path(MOD_DIR, "phylogeny_mantel.R"), "phylogeny and Mantel")

for (sp in c("Afa", "Acy")) {
  run_variant(
    file.path(MOD_DIR, "beta_temporal.R"),
    patterns = "^SPECIES <- \"Afa\".*$",
    replacements = paste0('SPECIES <- "', sp, '"'),
    label = paste0("beta temporal: ", sp)
  )
}

run_file(file.path(MOD_DIR, "two_way.R"), "two-way PERMANOVA")

run_file(file.path(MOD_DIR, "tables.R"), "tables")

run_file(file.path(MOD_DIR, "composition.R"), "composition")

run_file(file.path(MOD_DIR, "core_asv.R"), "core ASV: Afa")

run_variant(
  file.path(MOD_DIR, "core_asv.R"),
  patterns = c('01_豆雁_Afa_36样本[.]xlsx',
                '^COHORT <- "AFA".*$'),
  replacements = c('02_鸿雁_Acy_36样本.xlsx',
                    'COHORT <- "ACY"'),
  label = "core ASV: Acy"
)

run_variant(
  file.path(MOD_DIR, "core_asv.R"),
  patterns = c('01_豆雁_Afa_36样本[.]xlsx',
                '^COHORT <- "AFA".*$'),
  replacements = c('03_四物种_48样本.xlsx',
                    'COHORT <- "Four"'),
  label = "core ASV: Four"
)

run_file(file.path(MOD_DIR, "ko.R"), "KO")

run_file(file.path(MOD_DIR, "kegg.R"), "KEGG")

cat("\nAll steps completed.\n")
