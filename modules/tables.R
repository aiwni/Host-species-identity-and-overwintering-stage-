
if (!exists("PROJECT_DIR")) {
  .ofile <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (is.null(.ofile) || !nzchar(.ofile)) {
    .f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    .ofile <- if (length(.f)) sub("^--file=", "", .f[1]) else file.path(getwd(), "modules", "placeholder.R")
  }
  PROJECT_DIR <- normalizePath(file.path(dirname(.ofile), "..", ".."), winslash = "/", mustWork = FALSE)
}

args <- commandArgs(trailingOnly = TRUE)

run_dir <- if (length(args)) args[1] else {
  rt <- Sys.getenv('TWO_WAY_RUN', file.path(PROJECT_DIR, "输出_抽平", "Fig3CD_two_way", "two_way_results"))
  runs <- sort(list.files(rt, pattern = '^run_', full.names = TRUE))
  if (length(runs)) tail(runs, 1) else rt
}
outdir <- file.path(dirname(run_dir), '..', 'tables')
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

rd <- function(f) read.csv(file.path(run_dir, f), stringsAsFactors = FALSE, check.names = FALSE)

stopifnot(file.exists(file.path(run_dir, 'SUCCESS.txt')))
cat('run directory:', run_dir, '\n')

sp <- c(Afa = 'A. fabalis', Acy = 'A. cygnoides')
stage_lab <- c(b = 'Early', m = 'Middle', a = 'Late')

seq_ <- rd('PERMANOVA_sequential.csv')
ovr  <- rd('PERMANOVA_overall.csv')
rev_ <- rd('PERMANOVA_reversed_order.csv')
se   <- rd('posthoc_simple_effects.csv')
pw   <- rd('posthoc_pairwise_stage.csv')
tr   <- rd('PERMANOVA_trend.csv')

term_name <- c(Species = 'Host species', Stage = 'Wintering stage',
               'Species:Stage' = 'Host species × wintering stage')
pick <- function(d, term, col) d[[col]][match(term, d$Term)]

t2 <- data.frame(
  Term = c(term_name[['Species']], term_name[['Stage']], term_name[['Species:Stage']],
           'Residual', 'Total'),
  Df = seq_$Df, SumOfSqs = seq_$SumOfSqs, R2 = seq_$R2, F = seq_$F, P = seq_$`Pr(>F)`,
  check.names = FALSE)
t2 <- rbind(t2, data.frame(Term = 'Overall model', Df = ovr$Df[1], SumOfSqs = ovr$SumOfSqs[1],
                           R2 = ovr$R2[1], F = ovr$F[1], P = ovr$`Pr(>F)`[1]))

lab3a <- c('Stage | Afa' = paste0('Wintering stage within ', sp[['Afa']]),
           'Stage | Acy' = paste0('Wintering stage within ', sp[['Acy']]),
           'Species | b' = paste0('Host species, ', tolower(stage_lab[['b']]), ' stage'),
           'Species | m' = paste0('Host species, ', tolower(stage_lab[['m']]), ' stage'),
           'Species | a' = paste0('Host species, ', tolower(stage_lab[['a']]), ' stage'))
t3a <- data.frame(Effect = unname(lab3a[se$Label]), n = se$n, Df = se$Df,
                  R2 = se$R2, F = se$F, P = se$P, P_FDR = se$P_FDR, check.names = FALSE)

sp_of <- sub(':.*', '', pw$Label)
pr_of <- sub('.*: ', '', pw$Label)
pair_lab <- vapply(strsplit(pr_of, ' vs '), function(z)
  paste(stage_lab[[z[1]]], stage_lab[[z[2]]], sep = '\u2013'), character(1))
t3b <- data.frame(Species = unname(sp[sp_of]), Contrast = pair_lab, n = pw$n, Df = pw$Df,
                  R2 = pw$R2, F = pw$F, P = pw$P, P_FDR = pw$P_FDR, check.names = FALSE)
t3b <- t3b[order(match(sp_of, c('Afa', 'Acy')), match(pr_of, c('b vs m', 'b vs a', 'm vs a'))), ]

tr_lab <- c(Species_num = 'Host species',
            Stage_L = 'Wintering stage (linear)', Stage_Q = 'Wintering stage (quadratic)',
            'Species_num:Stage_L' = 'Host species × wintering stage (linear)',
            'Species_num:Stage_Q' = 'Host species × wintering stage (quadratic)')
keep <- names(tr_lab)
t3c <- data.frame(Term = unname(tr_lab[keep]), Df = tr$Df[match(keep, tr$Term)],
                  SumOfSqs = tr$SumOfSqs[match(keep, tr$Term)], R2 = tr$R2[match(keep, tr$Term)],
                  F = tr$F[match(keep, tr$Term)], P = tr$`Pr(>F)`[match(keep, tr$Term)],
                  check.names = FALSE)
t3c <- rbind(t3c, data.frame(Term = c('Residual', 'Total'),
                             Df = tr$Df[tr$Term %in% c('Residual', 'Total')],
                             SumOfSqs = tr$SumOfSqs[tr$Term %in% c('Residual', 'Total')],
                             R2 = tr$R2[tr$Term %in% c('Residual', 'Total')],
                             F = NA_real_, P = NA_real_))
ssL <- pick(tr, 'Species_num:Stage_L', 'SumOfSqs'); ssQ <- pick(tr, 'Species_num:Stage_Q', 'SumOfSqs')
ssI <- pick(seq_, 'Species:Stage', 'SumOfSqs')

cat(sprintf('\nadditivity check: L + Q = %.8f, factor model = %.8f, diff = %.3e\n',
            ssL + ssQ, ssI, (ssL + ssQ) - ssI))
cat(sprintf('linear share = %.5f%%   quadratic share = %.5f%%\n', 100*ssL/ssI, 100*ssQ/ssI))

if (requireNamespace('openxlsx', quietly = TRUE)) {
  wb <- openxlsx::createWorkbook()
  bold <- openxlsx::createStyle(textDecoration = 'bold')
  put <- function(name, d) {
    openxlsx::addWorksheet(wb, name)
    openxlsx::writeData(wb, name, d, headerStyle = bold)
    openxlsx::setColWidths(wb, name, cols = seq_len(ncol(d)), widths = 'auto')
    openxlsx::freezePane(wb, name, firstRow = TRUE)
  }
  put('Table2', t2); put('Table3A', t3a); put('Table3B', t3b); put('Table3C', t3c)
  xl <- file.path(outdir, 'Tables.xlsx')
  openxlsx::saveWorkbook(wb, xl, overwrite = TRUE)
  cat('wrote', xl, '\n')
} else {
  cat('openxlsx not installed; skipped the workbook (install.packages("openxlsx"))\n')
}
