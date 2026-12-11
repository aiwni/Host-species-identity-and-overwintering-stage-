
if (!exists("PROJECT_DIR")) {
  .ofile <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (is.null(.ofile) || !nzchar(.ofile)) {
    .f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    .ofile <- if (length(.f)) sub("^--file=", "", .f[1]) else file.path(getwd(), "modules", "placeholder.R")
  }
  PROJECT_DIR <- normalizePath(file.path(dirname(.ofile), "..", ".."), winslash = "/", mustWork = FALSE)
}

main <- function() {
  input_dir <- Sys.getenv('MICROBIOME_INPUT', file.path(PROJECT_DIR, "数据原表"))
  output_root <- Sys.getenv('MICROBIOME_OUTPUT', file.path(PROJECT_DIR, "输出_抽平", "Fig3CD_two_way", "two_way_results"))
  seed <- 20260927L
  nperm <- 9999L
  expected_per_cell <- 12L
  pkgs <- c('readxl', 'vegan', 'ggplot2', 'permute')
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop('Install required packages first: install.packages(c(',
                           paste(shQuote(missing), collapse = ', '), '))')
  suppressPackageStartupMessages(library(ggplot2))

  out <- file.path(output_root, paste0('run_', format(Sys.time(), '%Y%m%d_%H%M%S')))
  if (dir.exists(out)) stop('Run directory already exists; retry in one second.')
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(out)) stop('Cannot create output directory: ', out)
  warnings_seen <- character()
  on.exit({
    writeLines(unique(warnings_seen), file.path(out, 'warnings.txt'), useBytes = TRUE)
    writeLines(capture.output(sessionInfo()), file.path(out, 'sessionInfo.txt'))
  }, add = TRUE)
  withCallingHandlers({
    check <- function(ok, msg) if (!isTRUE(ok)) stop(msg, call. = FALSE)
    csv <- function(x, name) write.csv(x, file.path(out, paste0(name, '.csv')),
                                      row.names = FALSE, na = '', fileEncoding = 'UTF-8')
    table_df <- function(x) data.frame(Term = rownames(x), as.data.frame(x),
                                       row.names = NULL, check.names = FALSE)
    save_test <- function(x, name) {
      csv(table_df(x), name)
      writeLines(capture.output(print(x)), file.path(out, paste0(name, '.txt')))
    }
    files <- file.path(input_dir, c('01_豆雁_Afa_36样本.xlsx',
                                    '02_鸿雁_Acy_36样本.xlsx'))
    check(all(file.exists(files)), paste('Missing input:', paste(files[!file.exists(files)], collapse = ', ')))
    read_sheet <- function(f, s) {
      z <- as.data.frame(readxl::read_excel(f, sheet = s, .name_repair = 'minimal'))
      check(nrow(z) > 0 && !anyNA(names(z)) && all(nzchar(names(z))) &&
              !anyDuplicated(names(z)), paste(basename(f), s, 'has empty/duplicate headers or no rows.'))
      z
    }
    valid_ids <- function(v, label) {
      check(!anyNA(v) && all(nzchar(as.character(v))) && !anyDuplicated(v) &&
              all(as.character(v) == trimws(as.character(v))),
            paste(label, 'contains missing, duplicate or whitespace-padded IDs.'))
    }
    sheet_inventory <- list()
    read_input <- function(f, species) {
      sheets <- readxl::excel_sheets(f)
      sheet_inventory[[species]] <<- data.frame(File = basename(f), Sheet = sheets)
      check(all(c('OTU', 'Group', 'Taxonomy') %in% sheets),
            paste(basename(f), 'must contain OTU, Group and Taxonomy sheets.'))
      otu <- read_sheet(f, 'OTU'); g <- read_sheet(f, 'Group'); tax <- read_sheet(f, 'Taxonomy')
      check(names(otu)[1] == 'ASV' && ncol(otu) > 1, 'OTU must start with ASV followed only by sample columns.')
      check(all(c('SampleID', 'Group') %in% names(g)), 'Group requires SampleID and Group columns.')
      check('ASV' %in% names(tax), 'Taxonomy requires an ASV column.')
      valid_ids(otu$ASV, paste(species, 'ASVs')); valid_ids(g$SampleID, paste(species, 'samples'))
      valid_ids(tax$ASV, paste(species, 'taxonomy ASVs'))
      valid_ids(names(otu)[-1], paste(species, 'sample headers'))
      check(setequal(tax$ASV, otu$ASV), 'OTU and Taxonomy ASV sets differ.')
      check(setequal(g$SampleID, names(otu)[-1]), 'Group and OTU sample sets differ (missing or extra samples).')
      check(!anyNA(g$Group) && all(g$Group %in% paste(species, c('b', 'm', 'a'), sep = '-')),
            paste('Unexpected group labels in', basename(f)))
      g <- g[match(names(otu)[-1], g$SampleID), c('SampleID', 'Group'), drop = FALSE]
      g$Species <- species
      g$Stage <- sub(paste0('^', species, '-'), '', g$Group)
      check(all(vapply(otu[-1], is.numeric, logical(1))), 'All OTU sample columns must be numeric.')
      m <- as.matrix(otu[-1]); rownames(m) <- otu$ASV
      check(all(is.finite(m)) && all(m >= 0), 'OTU contains missing, infinite or negative values; no implicit imputation allowed.')
      check(all(abs(m - round(m)) < 1e-8), 'Expected read counts, but non-integer abundances found. Confirm preprocessing before analysis.')
      check(all(colSums(m) > 0), 'Zero-total sample detected.')
      list(counts = m, metadata = g, taxonomy = tax)
    }
    afa <- read_input(files[1], 'Afa'); acy <- read_input(files[2], 'Acy')
    csv(do.call(rbind, sheet_inventory), 'sheet_inventory')
    shared <- intersect(rownames(afa$counts), rownames(acy$counts))
    check(length(shared) > 0, 'No shared ASV IDs; verify common DADA2 provenance.')

    ranks <- intersect(setdiff(names(afa$taxonomy), 'ASV'), setdiff(names(acy$taxonomy), 'ASV'))
    conflicts <- data.frame(ASV = character(), Rank = character(), Afa = character(), Acy = character())
    for (r in ranks) {
      a <- as.character(afa$taxonomy[[r]][match(shared, afa$taxonomy$ASV)])
      b <- as.character(acy$taxonomy[[r]][match(shared, acy$taxonomy$ASV)])
      bad <- !is.na(a) & !is.na(b) & nzchar(a) & nzchar(b) & a != b
      conflicts <- rbind(conflicts, data.frame(ASV = shared[bad], Rank = rep(r, sum(bad)), Afa = a[bad], Acy = b[bad]))
    }
    csv(conflicts, 'taxonomy_conflicts')
    check(nrow(conflicts) == 0, 'Shared ASVs have conflicting taxonomy. See taxonomy_conflicts.csv; resolve before ID merging.')
    meta <- rbind(afa$metadata, acy$metadata)
    valid_ids(meta$SampleID, 'Combined sample IDs')
    meta$Species <- factor(meta$Species, levels = c('Afa', 'Acy'))
    meta$Stage <- factor(meta$Stage, levels = c('b', 'm', 'a'), ordered = FALSE)
    meta$Group <- factor(meta$Group, levels = c('Afa-b','Afa-m','Afa-a','Acy-b','Acy-m','Acy-a'))
    sizes <- as.data.frame(table(meta$Species, meta$Stage)); names(sizes) <- c('Species', 'Stage', 'n')
    csv(sizes, 'group_sizes')
    check(all(sizes$n == expected_per_cell), 'Expected balanced 2 x 3 design with 12 samples/cell; inspect group_sizes.csv before changing the design.')
    all_asvs <- union(rownames(afa$counts), rownames(acy$counts))
    merged <- matrix(0, length(all_asvs), nrow(meta), dimnames = list(all_asvs, meta$SampleID))
    merged[rownames(afa$counts), colnames(afa$counts)] <- afa$counts
    merged[rownames(acy$counts), colnames(acy$counts)] <- acy$counts
    zero_asvs <- rownames(merged)[rowSums(merged) == 0]
    csv(data.frame(ASV = zero_asvs), 'removed_zero_total_ASVs')
    merged <- merged[rowSums(merged) > 0, , drop = FALSE]
    counts <- t(merged)
    check(identical(rownames(counts), as.character(meta$SampleID)), 'Matrix/metadata order mismatch.')

    raw_depth <- rowSums(counts)
    RARE_DEPTH <- min(raw_depth)
    set.seed(20261204)
    counts <- vegan::rrarefy(counts, sample = RARE_DEPTH)
    counts <- counts[rowSums(counts) > 0, , drop = FALSE]
    meta$raw_depth <- raw_depth[rownames(counts)]
    meta$rarefied_depth <- RARE_DEPTH
    message('Rarefaction: depth = ', RARE_DEPTH, ' reads; ', nrow(counts), ' samples retained; raw depth ', min(raw_depth), '-', max(raw_depth), '.')
    check(qr(model.matrix(~ Species * Stage, meta))$rank == 6, 'Design matrix is rank deficient.')
    evt_file <- file.path(PROJECT_DIR, "Fig3CD_Table1-2_two-way", "采样事件表.csv")
    check(file.exists(evt_file), )
    {
      evt <- read.csv(evt_file, stringsAsFactors = FALSE)
      evt <- evt[match(meta$SampleID, evt$SampleID), ]
      csv(data.frame(SampleID = meta$SampleID,
                      meta_Group = as.character(meta$Group),
                      evt_Group = evt$Group,
                      match_ok = evt$Group == as.character(meta$Group),
                      stringsAsFactors = FALSE), 'event_match_check')
      stopifnot(all(evt$Group == as.character(meta$Group)))
      evt_per_cell <- tapply(paste(evt$Date, evt$Site), evt$Group,
                             function(x) length(unique(x)))
      message('每格唯一日期-地点组合数: ',
              paste(names(evt_per_cell), evt_per_cell, sep = '=', collapse = '; '),
              '。若每格仅 1 个事件，自由置换 P 值依赖同事件内粪样可交换假设，'
              , '推断不能推广到整个越冬期种群。')
      csv(data.frame(Group = names(evt_per_cell),
                     Unique_Date_Site_Combinations = as.integer(evt_per_cell)), 'unique_date_site_per_cell')
    }
    rownames(meta) <- meta$SampleID
    meta$RarefiedLibrarySize <- rowSums(counts)
    csv(meta, 'sample_metadata')
    csv(data.frame(ASV = rownames(merged), merged, check.names = FALSE), 'merged_ASV_counts')
    relative <- sweep(counts, 1, rowSums(counts), '/')
    csv(data.frame(SampleID = rownames(relative), relative, check.names = FALSE), 'relative_abundance')
    bray <- vegan::vegdist(relative, method = 'bray')
    check(all(is.finite(bray)) && max(bray) > 0, 'Invalid or entirely zero Bray-Curtis distances.')
    dm <- as.matrix(bray)
    csv(data.frame(SampleID = rownames(dm), dm, check.names = FALSE), 'Bray_Curtis_matrix')
    manifest <- data.frame(File = basename(files), Path = normalizePath(files, winslash = '/'),
                           MD5 = unname(tools::md5sum(files)))
    csv(manifest, 'input_manifest')

    set.seed(seed)
    permutations <- permute::shuffleSet(nrow(meta), nset = nperm,
                                         control = permute::how(within = permute::Within(type = 'free')))

    permanova <- vegan::adonis2(bray ~ Species * Stage, data = meta,
                                 permutations = permutations, by = 'terms')
    overall <- vegan::adonis2(bray ~ Species * Stage, data = meta,
                               permutations = permutations, by = NULL)
    reversed <- vegan::adonis2(bray ~ Stage * Species, data = meta,
                                permutations = permutations, by = 'terms')
    save_test(permanova, 'PERMANOVA_sequential')
    save_test(overall, 'PERMANOVA_overall')
    save_test(reversed, 'PERMANOVA_reversed_order')

    posthoc <- function(idx, rhs, label, family, seed_offset) {
      sub_dm <- as.dist(as.matrix(bray)[idx, idx, drop = FALSE])
      sub_df <- droplevels(meta[idx, , drop = FALSE])
      set.seed(seed + seed_offset)
      perm_sub <- permute::shuffleSet(length(idx), nset = nperm,
                                      control = permute::how(within = permute::Within(type = 'free')))
      fit <- vegan::adonis2(as.formula(paste('sub_dm ~', rhs), env = environment()),
                            data = sub_df, permutations = perm_sub, by = 'terms')
      term <- setdiff(rownames(fit), c('Residual', 'Total'))[1]
      data.frame(Family = family, Label = label, Term = term, n = length(idx),
                 Df = fit[term, 'Df'], R2 = fit[term, 'R2'], F = fit[term, 'F'],
                 P = fit[term, 'Pr(>F)'], stringsAsFactors = FALSE)
    }

    species_levels <- c('Afa', 'Acy'); stage_levels <- c('b', 'm', 'a')
    se_stage <- do.call(rbind, lapply(species_levels, function(sp) {
      posthoc(which(meta$Species == sp), 'Stage', paste0('Stage | ', sp), 'simple effect',
              100L + match(sp, species_levels))
    }))
    se_species <- do.call(rbind, lapply(stage_levels, function(st) {
      posthoc(which(meta$Stage == st), 'Species', paste0('Species | ', st), 'simple effect',
              200L + match(st, stage_levels))
    }))
    simple_effects <- rbind(se_stage, se_species)

    simple_effects$P_FDR <- p.adjust(simple_effects$P, method = 'BH')
    rownames(simple_effects) <- NULL
    csv(simple_effects, 'posthoc_simple_effects')

    stage_pairs <- list(c('b', 'm'), c('b', 'a'), c('m', 'a'))
    pairwise_stage <- do.call(rbind, lapply(species_levels, function(sp) {
      do.call(rbind, lapply(seq_along(stage_pairs), function(k) {
        pr <- stage_pairs[[k]]
        posthoc(which(meta$Species == sp & meta$Stage %in% pr), 'Stage',
                paste0(sp, ': ', pr[1], ' vs ', pr[2]), 'pairwise stage',
                300L + 10L * match(sp, species_levels) + k)
      }))
    }))

    pairwise_stage$P_FDR <- p.adjust(pairwise_stage$P, method = 'BH')
    rownames(pairwise_stage) <- NULL
    csv(pairwise_stage, 'posthoc_pairwise_stage')

    poly_stage <- contr.poly(nlevels(meta$Stage))
    trend_df <- data.frame(Species_num = ifelse(meta$Species == 'Afa', -0.5, 0.5),
                           Stage_L = poly_stage[as.integer(meta$Stage), 1],
                           Stage_Q = poly_stage[as.integer(meta$Stage), 2])
    trend <- vegan::adonis2(bray ~ Species_num * (Stage_L + Stage_Q), data = trend_df,
                            permutations = permutations, by = 'terms')
    save_test(trend, 'PERMANOVA_trend')

    uncorrected <- vegan::wcmdscale(bray, eig = TRUE)
    pcoa <- vegan::wcmdscale(bray, k = 2, eig = TRUE, add = 'lingoes')
    axis_pct <- 100 * pcoa$eig[1:2] / sum(pcoa$eig[pcoa$eig > 0])
    coords <- cbind(meta, PCoA1 = pcoa$points[meta$SampleID, 1], PCoA2 = pcoa$points[meta$SampleID, 2])
    centroids <- aggregate(cbind(PCoA1, PCoA2) ~ Species + Stage + Group, coords, mean)
    centroids <- centroids[order(centroids$Species, centroids$Stage), ]
    lab_shift <- data.frame(Group = c('Afa-m', 'Acy-b'),
                            dx = c(.048, -.032), dy = c(-.030, -.036),
                            stringsAsFactors = FALSE)
    centroids <- merge(centroids, lab_shift, by = 'Group', all.x = TRUE, sort = FALSE)
    centroids$dx[is.na(centroids$dx)] <- 0
    centroids$dy[is.na(centroids$dy)] <- .027
    centroids <- centroids[order(centroids$Species, centroids$Stage), ]
    csv(coords, 'PCoA_sample_coordinates')

    csv(centroids[, c('Group', 'Species', 'Stage', 'PCoA1', 'PCoA2')], 'PCoA_group_centroids')
    csv(data.frame(Axis = seq_along(pcoa$eig), Eigenvalue = pcoa$eig), 'PCoA_eigenvalues_Lingoes')
    csv(data.frame(Axis = seq_along(uncorrected$eig), Eigenvalue = uncorrected$eig), 'PCoA_eigenvalues_original')
    dispersion <- list(); dispersion_distances <- list(); disp_objects <- list()
    for (v in c('Species', 'Stage', 'Group')) {
      bd <- vegan::betadisper(bray, meta[[v]], type = 'median', bias.adjust = TRUE, add = 'lingoes')
      bt <- vegan::permutest(bd, permutations = permutations)
      disp_objects[[v]] <- list(model = bd, test = bt)
      save_test(bt$tab, paste0('PERMDISP_', v))
      dispersion[[v]] <- data.frame(Grouping = v, df = bt$tab[1, 'Df'],
                                     F = bt$tab[1, 'F'], P = bt$tab[1, 'Pr(>F)'])
      dispersion_distances[[v]] <- data.frame(SampleID = meta$SampleID, Grouping = v,
                                              Level = meta[[v]], Distance = bd$distances)
    }
    disp <- do.call(rbind, dispersion); rownames(disp) <- NULL
    disp$P_Holm <- p.adjust(disp$P, method = 'holm')
    csv(disp, 'PERMDISP_summary')
    csv(do.call(rbind, dispersion_distances), 'PERMDISP_sample_distances')

    ij <- which(upper.tri(dm), arr.ind = TRUE)
    i <- ij[, 1]; j <- ij[, 2]
    pairs <- data.frame(Sample1 = meta$SampleID[i], Sample2 = meta$SampleID[j],
                        Species1 = meta$Species[i], Species2 = meta$Species[j],
                        Stage1 = meta$Stage[i], Stage2 = meta$Stage[j], BrayCurtis = dm[ij])
    same_species <- pairs$Species1 == pairs$Species2
    same_stage <- pairs$Stage1 == pairs$Stage2
    pairs$Category <- ifelse(!same_species & same_stage, 'Interspecific',
                             ifelse(same_species & !same_stage, paste(pairs$Species1, 'temporal'), NA_character_))
    pairs$Stratum <- ifelse(!same_species & same_stage, as.character(pairs$Stage1),
                            paste(c('b','m','a')[pmin(as.integer(pairs$Stage1), as.integer(pairs$Stage2))],
                                  c('b','m','a')[pmax(as.integer(pairs$Stage1), as.integer(pairs$Stage2))], sep = '-'))
    csv(pairs, 'all_unique_sample_pairs')
    ink_primary <- '#0b0b0b'; ink_secondary <- '#52514e'; ink_muted <- '#898781'
    hairline <- '#e1e0d9'; axis_ink <- '#c3c2b7'; surface <- '#ffffff'
    col_afa <- '#2a78d6'; col_acy <- '#eb6834'; col_neutral <- '#c3c2b7'
    theme_set(theme_minimal(base_size = 10, base_family = 'sans') +
      theme(panel.grid.minor = element_blank(),
            panel.grid.major = element_line(colour = hairline, linewidth = .3),
            axis.ticks = element_line(colour = axis_ink, linewidth = .3),
            axis.text = element_text(colour = ink_muted, size = 9),
            axis.title = element_text(colour = ink_secondary, size = 9.5),
            plot.title = element_text(colour = ink_primary, face = 'bold', size = 11.5),
            plot.subtitle = element_text(colour = ink_secondary, size = 9.3),
            plot.caption = element_text(colour = ink_muted, size = 8, hjust = 0,
                                        lineheight = 1.25, margin = margin(t = 9)),
            legend.title = element_text(colour = ink_secondary, size = 9),
            legend.text = element_text(colour = ink_secondary, size = 9),
            legend.key.height = grid::unit(11, 'pt'),
            legend.position = 'right',
            plot.margin = margin(13, 15, 10, 12),
            panel.spacing = grid::unit(15, 'pt'),
            strip.text = element_text(colour = ink_secondary, size = 9, hjust = 0),
            strip.background = element_blank()))
    p1 <- ggplot(coords, aes(PCoA1, PCoA2)) +
      geom_hline(yintercept = 0, colour = hairline, linewidth = .3) +
      geom_vline(xintercept = 0, colour = hairline, linewidth = .3) +
      stat_ellipse(aes(colour = Species), level = .68, linewidth = .55,
                   linetype = 'solid', show.legend = FALSE) +
      geom_point(aes(fill = Species, shape = Stage), size = 2.3, colour = surface, stroke = .65) +
      geom_path(data = centroids, aes(group = Species, colour = Species), linewidth = .8,
                lineend = 'round',
                arrow = grid::arrow(length = grid::unit(2.2, 'mm'), type = 'closed')) +
      geom_point(data = centroids, aes(fill = Species, shape = Stage), size = 4.3,
                 colour = surface, stroke = 1.1, show.legend = FALSE) +
      geom_text(data = centroids, aes(x = PCoA1 + dx, y = PCoA2 + dy, label = Group),
                size = 3.1, colour = ink_secondary, show.legend = FALSE) +
      scale_fill_manual(values = c(Afa = col_afa, Acy = col_acy), name = 'Species') +
      scale_colour_manual(values = c(Afa = col_afa, Acy = col_acy), name = 'Species') +
      scale_shape_manual(values = c(b = 21, m = 24, a = 22), name = 'Stage',
                         labels = c(b = 'Early (b)', m = 'Middle (m)', a = 'Late (a)')) +

      guides(shape = guide_legend(override.aes = list(fill = ink_muted, colour = surface,
                                                      stroke = .5, size = 2.3)),
             fill = guide_legend(override.aes = list(shape = 21, size = 2.3))) +
      scale_x_continuous(expand = expansion(mult = .17)) +
      scale_y_continuous(expand = expansion(mult = .17)) +
      coord_equal() +
      labs(title = 'Gut community composition across host species and wintering stage',
           subtitle = sprintf('Relative-abundance Bray-Curtis; Lingoes-corrected PCoA. PCoA1 = %.1f%%, PCoA2 = %.1f%%',
                              axis_pct[1], axis_pct[2]),
           x = 'PCoA 1', y = 'PCoA 2',
           caption = 'Large rings: group centroids; arrows trace early to middle to late.\nEllipses: 68% coverage per species. Centroids are means of independent samples - not individual trajectories.')

    save_figure <- function(p, name, width, height) {
      ggsave(file.path(out, paste0(name, '.pdf')), p, width = width, height = height,
             units = 'in', device = cairo_pdf, bg = 'white')
      ggsave(file.path(out, paste0(name, '.png')), p, width = width, height = height,
             units = 'in', dpi = 600, bg = 'white')
      ggsave(file.path(out, paste0(name, '.tiff')), p, width = width, height = height,
             units = 'in', dpi = 600, compression = 'lzw', bg = 'white')
    }
    save_figure(p1, 'Figure_PCoA', 7.8, 6.2)
    saveRDS(list(metadata = meta, bray = bray, permutations = permutations, permanova = permanova,
                  overall = overall, reversed = reversed, pcoa = pcoa, dispersion = disp_objects),
             file.path(out, 'analysis_objects.rds'))
    writeLines('Completed all analyses and figures.', file.path(out, 'SUCCESS.txt'))
    message('Completed: ', normalizePath(out, winslash = '/'))
    invisible(out)
  }, warning = function(w) {warnings_seen <<- c(warnings_seen, conditionMessage(w))})
}

main()
