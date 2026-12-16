############################################
# loads functions useful in multiple scripts

## makeVennArrayReduced
## prepAtlasdt
## savePrepedAtlasFile
## plotManhattanFromdt
## makeZ_inner
## makeCompPlot
## makeGRfromMyCpGPos
### save_gt_table: Save any table as a styled gt PDF
## GO functions:
### CpG_GO_pipeline_lengthControlled
### cpg_cluster_count_per_gene
### match_universe_by_covariate
## .safe_fisher & test_enrichment_quadrants --> test enrichment of target CpGs 
## for each quadrant vs the other three combined
### plotMyVenn: Compute overlap across any number of groups and plot a Venn diagram
## Functions extracted from S06 for reuse in downstream scripts:
### make_MEsetdt
### make_MEsetdt_regionMean
### plot_decay_curve
### plot_decay_curve_layered (by germ layers)
### compute_percpg_interlayer_corr: Compute per-CpG interlayer correlation from raw meth
### plot_stochastic_test
### fisher_test_te (for scripts S04 and S05)
### parse_cpg_names & getEnrichCentroTelo (Centromere enrichment test for S04)
### Script S06:
# kb_lab
# plot_raw_meth
# plot_percpg_interlayer_corr
# plot_region
# make_region_ld_plots

makeVennArrayReduced <- function(df_circles, v, counts, fmt_fn){
  size = 4
  ggplot2::ggplot() +
    ggplot2::geom_polygon(data = df_circles,
                          aes(x, y, group = group),
                          fill = "#4981BF", alpha = 0.3,
                          colour = "grey40", linewidth = 0.5) +
    # Exclusive regions
    ggplot2::annotate("text", x = -0.9,  y =  0.55, label = fmt_fn(counts$n_only_full,      v$n_union), size = size, lineheight = 0.9) +
    ggplot2::annotate("text", x =  0.9,  y =  0.55, label = fmt_fn(counts$n_only_2ind,      v$n_union), size = size, lineheight = 0.9) +
    ggplot2::annotate("text", x =  0.0,  y = -1.05, label = fmt_fn(counts$n_only_3ind,      v$n_union), size = size, lineheight = 0.9) +
    # Pairwise only
    ggplot2::annotate("text", x =  0.0,  y =  0.75, label = fmt_fn(counts$n_full_2ind_only, v$n_union), size = size, lineheight = 0.9) +
    ggplot2::annotate("text", x = -0.55, y = -0.25, label = fmt_fn(counts$n_full_3ind_only, v$n_union), size = size, lineheight = 0.9) +
    ggplot2::annotate("text", x =  0.55, y = -0.25, label = fmt_fn(counts$n_2ind_3ind_only, v$n_union), size = size, lineheight = 0.9) +
    # Triple
    ggplot2::annotate("text", x =  0.0,  y =  0.15, label = fmt_fn(v$n_all,          v$n_union), size = size, lineheight = 0.9) +
    # Set labels with total size
    ggplot2::annotate("text", x = -1,  y =  1.5,  label = "Full array", size = size, fontface = "bold") +
    ggplot2::annotate("text", x =  .9,  y =  1.5,  label = "Array 2 ind/ds", size = size, fontface = "bold") +
    ggplot2::annotate("text", x =  0.0,  y = -1.7,  label = "Array 3 ind/ds", size = size, fontface = "bold") +
    ggplot2::coord_fixed() +
    ggplot2::theme_void()
}

prepAtlasdt <- function(subdir, p0, p1, atlas_dir, mypattern,
                        score = "logBF") {
  parent_dir <- file.path(atlas_dir, subdir)
  rds_files  <- base::dir(parent_dir, pattern = mypattern,
                          recursive = TRUE, full.names = TRUE)
  if (length(rds_files) == 0) stop("No files matched in: ", parent_dir)
  
  pb <- progress_bar$new(total = length(rds_files),
                         format = "\U0001F4E6 :current/:total [:bar] :percent")
  
  # read every batch matrix, keep rownames + all score columns
  mats <- lapply(rds_files, function(f) {
    m <- readRDS(f); pb$tick()
    if (!is.matrix(m)) stop("Expected a matrix in ", basename(f))
    data.table(name = rownames(m), as.data.table(m))
  })
  dt <- rbindlist(mats, use.names = TRUE, fill = TRUE)
  
  # keep the CpG position (strip a "-N" suffix if present)
  dt[, name := sub("-[0-9]+$", "", name)]
  
  # the score you'll plot, kept under a stable column name for downstream code
  stopifnot(score %in% names(dt))
  dt[, value := as.numeric(get(score))]
  
  # ── parse chr / pos ────────────────────────────────────────────────────────
  dt[, c("chr", "pos") := tstrsplit(name, "_", fixed = TRUE)]
  dt[, pos := as.integer(pos)]
  dt[, chr := sub("chr", "", chr)]
  dt[, chr := factor(chr, levels = as.character(c(1:22, "X", "Y", "M")))]
  
  # ── group membership ───────────────────────────────────────────────────────
  dt[, group := NA_character_]
  dt[name %in% DerakhshanhvCpGs_hg38, group := "hvCpG_Derakhshan"]
  dt[name %in% mQTLcontrols_hg38,     group := "mQTLcontrols"]
  
  # ── cumulative position for Manhattan ──────────────────────────────────────
  setorder(dt, chr, pos)
  offsets <- dt[, .(max_pos = max(pos, na.rm = TRUE)), by = chr]
  offsets[, cum_offset := c(0, head(cumsum(as.numeric(max_pos)), -1))]
  dt <- merge(dt, offsets[, .(chr, cum_offset)], by = "chr", all.x = TRUE, sort = FALSE)
  dt[, pos2 := pos + as.numeric(cum_offset)]
  
  dt[]
}

savePrepedAtlasFile <- function(
    file, p0, p1,
    variant   = "SNPrm",
    res       = "fullres_",
    atlas_dir = here("B_MultiTissues/resultsDir_gitIgnored/Atlas"),
    out_dir   = here("gitignore/resultsAtlasPrepared"),
    a0ornot   = TRUE
) {
  atlas_dir <- file.path(atlas_dir, variant)     # .../Atlas/<variant>
  out_dir   <- file.path(out_dir,   variant)     # .../resultsAtlasPrepared/<variant>
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  search_dir <- file.path(atlas_dir, file)
  out_path   <- file.path(out_dir,
                          paste0(res, p0, "p0_", p1, "p1_", file, ".rds"))
  
  pattern <- if (a0ornot)
    paste0("^results_.*", p0, "p0_", p1, "p1_.*a0\\.rds$")
  else
    paste0("^results_.*", p0, "p0_", p1, "p1\\.rds$")
  
  rds_files <- base::dir(search_dir, pattern = pattern, recursive = TRUE, full.names = TRUE)
  if (length(rds_files) == 0) {
    message("SKIP ", file, " [", p0, "/", p1, "] - no matching files."); return(invisible(NULL))
  }
  
  # completeness: one file per batch, up to the highest batch number, no gaps
  batch_nums <- as.integer(regmatches(dirname(rds_files),
                                      regexpr("(?<=Atlas_batch)\\d+", dirname(rds_files), perl = TRUE)))
  expected_n <- max(batch_nums, na.rm = TRUE)
  if (length(rds_files) != expected_n || !all(sort(batch_nums) == seq_len(expected_n))) {
    message("SKIP ", file, " - found ", length(rds_files), " files, batches run 1..",
            expected_n, " (missing: ",
            paste(setdiff(seq_len(expected_n), batch_nums), collapse = ","), ")")
    return(invisible(NULL))
  }
  
  # last batch should be the short remainder, not a full 250000 (truncation check)
  cpgs <- as.integer(regmatches(rds_files,
                                regexpr("(?<=_)\\d+(?=CpGs)", rds_files, perl = TRUE)))
  ord  <- order(batch_nums)
  if (!is.na(tail(cpgs[ord], 1)) && tail(cpgs[ord], 1) == 250000) {
    message("SKIP ", file, " - last batch has 250000 CpGs (truncated?).")
    return(invisible(NULL))
  }
  
  message("OK   ", file, " - ", length(rds_files), " batches.")
  if (file.exists(out_path)) { message("     already prepared - skipping."); return(invisible(NULL)) }
  
  Atlas_dt <- prepAtlasdt(file, p0, p1, atlas_dir = atlas_dir, mypattern = pattern)
  saveRDS(Atlas_dt, out_path)
  message("     saved: ", out_path)
}

# hg38 centromeres; gaps table has type == "centromere"
# from the UCSC "gap"/"centromeres" track, packaged here:
cyto <- as.data.table(AnnotationHub::AnnotationHub()[["AH53178"]])  # hg38 cytoband
centro <- cyto[grepl("acen", gieStain),
               .(cen_start = min(start), cen_end = max(end)),
               by = .(chr = sub("^chr", "", seqnames))]

plotManhattanFromdt <- function(dt, transp = 0.1, plotDerakhshan = TRUE,
                                centro = NULL, score = "logBF_per_ds_allLayers",
                                band_cols = c("0" = "grey20", "1" = "grey55")) {
  
  dt <- data.table::copy(dt)
  dt$score <- dt[[score]]
  
  # canonical chromosome order; keep ONLY chromosomes that actually have plottable points
  chr_levels <- paste0("chr", as.character(c(1:22, "X", "Y", "M")))
  present    <- dt[!is.na(pos2), unique(as.character(chr))]
  chr_order  <- chr_levels[chr_levels %in% present]     # ordered, no gaps, data-backed
  if (length(present[!present %in% chr_levels]))
    warning("chr values not in canonical set (check naming, e.g. 'chrM' vs 'M'): ",
            paste(setdiff(present, chr_levels), collapse = ", "))
  
  # single source of truth: order, axis centre, and parity per chromosome
  chr_tab <- dt[chr %in% chr_order,
                .(center = mean(range(pos2, na.rm = TRUE))), by = chr]
  chr_tab[, chr := factor(as.character(chr), levels = chr_order)]
  data.table::setorder(chr_tab, chr)
  chr_tab[, parity := factor(seq_len(.N) %% 2)]         # rank in the ORDERED, gap-free table
  
  dt <- merge(dt, chr_tab[, .(chr, parity)], by = "chr", all.x = TRUE, sort = FALSE)
  
  # centromere spans -> single midpoint line
  if (!is.null(centro)) {
    centro  <- data.table::as.data.table(centro)
    offsets <- dt[, .(offset = min(pos2, na.rm = TRUE) - min(pos, na.rm = TRUE)), by = chr]
    centro  <- merge(centro, offsets, by = "chr")
    centro[, x_mid := (cen_start + cen_end) / 2 + offset]
  }
  
  set.seed(1234)
  bg <- dt[!is.na(parity)][sample(.N, min(.N, 3e5))]    # never sample NA-parity points
  
  p <- ggplot() +
    theme_minimal(base_size = 14) +
    theme(legend.position = "none") +
    scale_x_continuous(breaks = chr_tab$center, 
                       labels = function(x) sub("^chr", "", as.character(chr_tab$chr)),
                       expand = c(0, 0)) +
    scale_y_continuous(expand = c(0, 0)) +
    labs(x = "Chromosome", y = "Hypervariability score (logBF per ds)") +
    geom_point_rast(data = bg, aes(pos2, score, colour = parity),
                    size = 0.01, alpha = transp, raster.dpi = 72) +
    scale_colour_manual(values = band_cols, na.translate = FALSE) +
    { if (!is.null(centro))
      geom_vline(data = centro, aes(xintercept = x_mid),
                 linetype = 1, colour = "darkgreen", linewidth = 1) } +
    { if (plotDerakhshan)
      list(
        geom_point(data = dt[group == "hvCpG_Derakhshan"],
                   aes(pos2, score), pch = 21, colour = "white",
                   fill = "#DC3220", size = 2, alpha = 0.7),
        geom_point(data = dt[group == "mQTLcontrols"],
                   aes(pos2, score), pch = 21, colour = "white",
                   fill = "#005AB5", size = 2, alpha = 0.7)) }
  
  return(p)
}

# ---- load one side, standardise to (name, logBF_per_ds) ----
loadSide <- function(dat, which = NULL) {
  if (is.character(dat) && length(dat) == 1L && file.exists(dat)) dat <- readRDS(dat)
  setDT(dat)
  
  if ("chrpos" %in% names(dat)) {                 # array-style: id is chrpos
    if (is.null(which))
      stop("Array-style table (has 'chrpos'): supply `which`, e.g. 'logBF_per_ds'.")
    id_col <- "chrpos"
  } else if ("name" %in% names(dat)) {            # atlas-style: id is name
    id_col <- "name"
    if (is.null(which)) which <- "logBF_per_ds"
  } else {
    stop("Table has neither 'chrpos' nor 'name' - can't find the CpG id column.")
  }
  stopifnot(which %in% names(dat))
  dat[, .(name = as.character(get(id_col)), logBF_per_ds = get(which))]
}

# ---- matched X/Y table (inner join on CpG id, finite only) ----
makeZ_inner <- function(X, Y, whichX = NULL, whichY = NULL) {
  X <- loadSide(X, whichX); setnames(X, "logBF_per_ds", "logBF_per_ds_X")
  Y <- loadSide(Y, whichY); setnames(Y, "logBF_per_ds", "logBF_per_ds_Y")
  Z <- X[Y, on = "name", nomatch = 0L]
  Z[is.finite(logBF_per_ds_X) & is.finite(logBF_per_ds_Y)]
}

makeCompPlot <- function(X, Y, title, xlab, ylab,
                         whichX = NULL, whichY = NULL,
                         minplot = 1e5, drawline = TRUE, seed = 1234) {
  
  Z <- makeZ_inner(X, Y, whichX, whichY)
  if (nrow(Z) < 3L) stop("Fewer than 3 matched CpGs - nothing to correlate.")
  
  ct    <- cor.test(Z$logBF_per_ds_X, Z$logBF_per_ds_Y)
  fit   <- lm(logBF_per_ds_Y ~ logBF_per_ds_X, data = Z)
  slope <- coef(fit)[["logBF_per_ds_X"]]
  
  # downsample for plotting only, without disturbing the global RNG
  if (nrow(Z) > minplot) {
    old <- get0(".Random.seed", .GlobalEnv)
    set.seed(seed)
    Zp <- Z[sample(.N, minplot)]
    if (is.null(old)) suppressWarnings(rm(".Random.seed", envir = .GlobalEnv))
    else assign(".Random.seed", old, .GlobalEnv)
  } else Zp <- Z
  
  xr <- range(Zp$logBF_per_ds_X); yr <- range(Zp$logBF_per_ds_Y)
  
  p <- ggplot(Zp, aes(logBF_per_ds_X, logBF_per_ds_Y)) +
    geom_point(shape = 16, alpha = 0.05) +
    geom_abline(slope = 1, linetype = 3) +
    annotate("text", hjust = 0, colour = "red",
             x = xr[1] + 0.2 * diff(xr), y = yr[1] + 0.9 * diff(yr),
             label = sprintf("R = %.2f\nslope = %.2f", ct$estimate, slope)) +
    theme_minimal(base_size = 14) +
    labs(title = title, x = xlab, y = ylab)
  
  if (isTRUE(drawline))
    p <- p + geom_smooth(linetype = 3) + geom_smooth(method = "lm", fill = "black")
  
  attr(p, "Z_inner") <- Z   # full matched table, if you want it back
  p
}

makeGRfromMyCpGPos <- function(vec, setname){# Parse with regex all the cpg tested
  parsed = str_match(vec, "(chr[0-9XYM]+)_(\\d+)")
  
  # Build GRanges
  GR <- GRanges(
    seqnames = parsed[,2],
    ranges   = IRanges(start = as.numeric(parsed[,3]),
                       end   = as.numeric(parsed[,3]))
  )
  GR$set = setname
  return(GR)
}

########
## GO ##
########

## For a vector of CpGs in the format chromosome_position
## CpGvec <- c("chr1_17452", "chr1_17478", "chr1_17483")
## 1. Keep CpGs in regions where at least 5 CpGs are in 50bp distance to each other
## 2. annotate with associated genes CONTROLLING FOR GENE LENGTH
## 3. run GO term enrichment with clusterProfiler::enrichGO

## ULTRA‑FAST DENSE CpG CLUSTERING (5 CpGs min within 50 bp)
clusterCpGs <- function(CpGvec, max_gap = 50, min_size = 5) {
  dt <- data.table(
    raw = CpGvec,
    chr = sub("_.*", "", CpGvec),
    pos = as.integer(sub(".*_", "", CpGvec))
  )
  setkey(dt, chr, pos)
  
  # gap to previous CpG
  dt[, gap := pos - data.table::shift(pos), by = chr]
  
  # run ID increments whenever gap > max_gap OR different chromosome
  dt[, run_id := cumsum(is.na(gap) | gap > max_gap), by = chr]
  
  # Count CpGs in each run
  dt[, run_size := .N, by = .(chr, run_id)]
  
  # Keep only large runs
  dt[run_size >= min_size, raw]
}

## FAST GENE ANNOTATION (OFFLINE)
annotateCpGs_txdb <- function(CpGs, tss_window = 10000) {
  if (length(CpGs) == 0) return(character(0))
  
  chr <- sub("_.*", "", CpGs)
  pos <- as.integer(sub(".*_", "", CpGs))
  gr  <- GRanges(chr, IRanges(pos, pos))
  
  # Trim to seqinfo bounds to avoid out-of-bound warnings
  gr <- GenomicRanges::trim(gr)
  
  txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene
  genes_txdb <- GenomicFeatures::genes(txdb)
  promoters_txdb <- GenomicFeatures::promoters(txdb, upstream = tss_window, downstream = tss_window)
  
  # overlaps with gene bodies
  o1 <- findOverlaps(gr, genes_txdb)
  g1 <- genes_txdb$gene_id[subjectHits(o1)]
  
  # overlaps with promoters
  o2 <- findOverlaps(gr, promoters_txdb)
  g2 <- promoters_txdb$gene_id[subjectHits(o2)]
  
  return(unique(c(g1, g2)))
}

# ── Helper: get gene lengths from TxDb ──────────────────────────────────────
get_gene_lengths <- function() {
  txdb  <- TxDb.Hsapiens.UCSC.hg38.knownGene
  exons <- GenomicFeatures::exonsBy(txdb, by = "gene")
  # Sum of non-overlapping exon widths per gene
  lengths <- sum(width(GenomicRanges::reduce(exons)))
  data.table(entrez_id = names(lengths), gene_length = as.integer(lengths))
}

# ── Length-matched universe subsampling ─────────────────────────────────────
length_match_universe <- function(foreground_genes, universe_genes,
                                  gene_lengths_dt, n_bins = 20, seed = 42) {
  set.seed(seed)
  
  fg_dt  <- data.table(entrez_id = foreground_genes)
  uni_dt <- data.table(entrez_id = universe_genes)
  
  # Merge lengths
  fg_dt  <- merge(fg_dt,  gene_lengths_dt, by = "entrez_id", all.x = TRUE)
  uni_dt <- merge(uni_dt, gene_lengths_dt, by = "entrez_id", all.x = TRUE)
  
  # Bin gene lengths
  breaks <- quantile(fg_dt$gene_length, probs = seq(0, 1, length.out = n_bins + 1),
                     na.rm = TRUE)
  breaks[1]         <- 0
  breaks[n_bins + 1] <- Inf
  
  fg_dt[,  len_bin := cut(gene_length, breaks, include.lowest = TRUE)]
  uni_dt[, len_bin := cut(gene_length, breaks, include.lowest = TRUE)]
  
  # For each bin, sample from universe to match foreground count
  fg_counts  <- fg_dt[, .N, by = len_bin]
  matched_bg <- uni_dt[!entrez_id %in% foreground_genes][  # exclude foreground
    , .SD[sample(.N, min(.N, fg_counts[len_bin == .BY$len_bin, N] * 10))],
    # 10x more background than foreground per bin = good power
    by = len_bin
  ]
  
  unique(c(foreground_genes, matched_bg$entrez_id))
}

## GO ENRICHMENT core function (clusterProfiler)
runGO <- function(entrez_ids, universe = NULL, myont) {
  clusterProfiler::enrichGO(
    gene          = entrez_ids,
    OrgDb         = org.Hs.eg.db,
    ont           = myont,
    keyType       = "ENTREZID",
    universe      = universe,
    pAdjustMethod = "BH",
    readable      = TRUE
  )
}

################################################################################
## 🚀 FULL PIPELINE FUNCTIONS
# ── CpG_GO_pipeline with CpG-density control (WGBS-appropriate) ───────────────
#
# control_method:
#   "cpg_count" : match universe on number of clustered CpGs per gene  (RECOMMENDED for WGBS)
#   "length"    : match universe on gene length (bp)                    (weaker proxy)
#   "none"      : use the full universe, no matching
#
# For "cpg_count" you must pass all_sites = the full set of covered CpGs
# (i.e. totalSites), so per-gene CpG exposure can be computed the same way
# the foreground was built.
CpG_GO_pipeline_lengthControlled <- function(CpGvec,
                                             max_gap        = 50,
                                             min_size       = minimum_CpG_per_cluster,
                                             tss_window     = 10000,
                                             universe       = NULL,
                                             control_method = c("cpg_count", "length", "none"),
                                             all_sites      = NULL,
                                             n_bins         = 20,
                                             controls_per_fg = 5,
                                             exclude_genes  = NULL) {   # <- NEW: entrez IDs to drop from foreground
  
  control_method <- match.arg(control_method)
  
  message("Clustering CpGs...")
  CpGclustered <- clusterCpGs(CpGvec, max_gap, min_size)
  message(sprintf("Reduced from %d to %d clustered CpGs",
                  length(CpGvec), length(CpGclustered)))
  if (length(CpGclustered) == 0) { warning("No CpG clusters found."); return(NULL) }
  
  message("Annotating genes...")
  ensg <- annotateCpGs_txdb(CpGclustered, tss_window)
  message(sprintf("Found %d Entrez genes", length(ensg)))
  
  # ── NEW: drop excluded genes from the FOREGROUND only ───────────────────────
  if (!is.null(exclude_genes)) {
    n_before <- length(ensg)
    ensg <- setdiff(ensg, as.character(exclude_genes))
    message(sprintf("  Excluded %d foreground genes (e.g. PCDH cluster); %d -> %d",
                    n_before - length(ensg), n_before, length(ensg)))
  }
  
  if (is.null(universe)) stop("Please supply a `universe` (background gene set).")
  
  # ── Build the covariate-matched universe ────────────────────────────────────
  if (control_method == "none") {
    universe_matched <- universe
    
  } else if (control_method == "length") {
    message("Controlling for gene length (bp)...")
    gene_lengths_dt <- get_gene_lengths()
    fg_len  <- gene_lengths_dt[entrez_id %in% ensg,     median(gene_length, na.rm = TRUE)]
    uni_len <- gene_lengths_dt[entrez_id %in% universe, median(gene_length, na.rm = TRUE)]
    message(sprintf("  Median gene length — foreground: %s bp, universe: %s bp, ratio: %.2f",
                    format(fg_len, big.mark = ","), format(uni_len, big.mark = ","),
                    fg_len / uni_len))
    universe_matched <- match_universe_by_covariate(
      fg_genes = ensg, universe = universe,
      cov_dt   = gene_lengths_dt, cov_col = "gene_length",
      n_bins   = n_bins, controls_per_fg = controls_per_fg)
    
  } else {  # "cpg_count" — WGBS-appropriate
    message("Controlling for CpG-cluster count per gene (WGBS)...")
    if (is.null(all_sites))
      stop("control_method='cpg_count' requires `all_sites` (e.g. totalSites).")
    
    cpg_count_dt <- cpg_cluster_count_per_gene(all_sites, max_gap, min_size, tss_window)
    
    fg_n  <- cpg_count_dt[entrez_id %in% ensg,     median(n_cpg, na.rm = TRUE)]
    uni_n <- cpg_count_dt[entrez_id %in% universe, median(n_cpg, na.rm = TRUE)]
    message(sprintf("  Median clustered CpGs/gene — foreground: %.1f, universe: %.1f, ratio: %.2f",
                    fg_n, uni_n, fg_n / uni_n))
    universe_matched <- match_universe_by_covariate(
      fg_genes = ensg, universe = universe,
      cov_dt   = cpg_count_dt, cov_col = "n_cpg",
      n_bins   = n_bins, controls_per_fg = controls_per_fg)
  }
  
  message(sprintf("  Matched universe: %d genes (was %d)",
                  length(universe_matched), length(universe)))
  
  # ── VERIFY foreground survived the matching ─────────────────────────────────
  n_fg      <- length(ensg)
  n_fg_kept <- sum(ensg %in% universe_matched)
  message(sprintf("  Foreground genes in matched universe: %d / %d (%.1f%%)",
                  n_fg_kept, n_fg, 100 * n_fg_kept / n_fg))
  if (n_fg_kept < n_fg) {
    warning(sprintf("%d foreground genes dropped from universe — re-adding (a valid background must contain the whole foreground).",
                    n_fg - n_fg_kept))
    universe_matched <- union(universe_matched, ensg)
    message(sprintf("  Universe now %d genes.", length(universe_matched)))
  }
  
  message("Running GO enrichment...")
  result <- lapply(c("BP", "MF", "CC"), function(x) runGO(ensg, universe_matched, x))
  names(result) <- c("BP", "MF", "CC")
  result
}

# Per-gene count of clustered CpGs, using the SAME clustering rule as the foreground.
# Requires annotateCpGs_txdb to return a CpG->gene mapping (one row per CpG-gene
# assignment), not just the unique gene vector. If yours only returns unique genes,
# add a return_mapping = TRUE path, or count before de-duplicating.
cpg_cluster_count_per_gene <- function(all_sites, max_gap = 50, min_size = 2,
                                       tss_window = 10000) {
  suppressPackageStartupMessages({ library(GenomicFeatures); library(data.table) })
  
  clustered <- clusterCpGs(all_sites, max_gap, min_size)     # SAME rule as foreground
  chr <- sub("_.*", "", clustered)
  pos <- as.integer(sub(".*_", "", clustered))
  gr  <- GenomicRanges::trim(GRanges(chr, IRanges(pos, pos)))
  
  txdb           <- TxDb.Hsapiens.UCSC.hg38.knownGene
  genes_txdb     <- GenomicFeatures::genes(txdb)
  promoters_txdb <- GenomicFeatures::promoters(txdb, upstream = tss_window,
                                               downstream = tss_window)
  
  # one row per (CpG, gene) assignment — body OR promoter, matching the wrapper
  o1 <- findOverlaps(gr, genes_txdb)
  o2 <- findOverlaps(gr, promoters_txdb)
  map <- data.table(
    cpg_idx   = c(queryHits(o1), queryHits(o2)),
    entrez_id = c(genes_txdb$gene_id[subjectHits(o1)],
                  promoters_txdb$gene_id[subjectHits(o2)])
  )
  # a CpG in both body AND promoter of the same gene must count once (wrapper unions)
  map <- unique(map)                                    # dedup per (CpG, gene)
  map[, .(n_cpg = uniqueN(cpg_idx)), by = entrez_id]    # clustered CpGs per gene
}

# Bin the universe on a covariate and sample non-foreground genes to match the
# foreground's covariate profile. Foreground genes are ALWAYS retained.
match_universe_by_covariate <- function(fg_genes, universe, cov_dt,
                                        cov_col = "n_cpg", n_bins = 20,
                                        controls_per_fg = 5, seed = 1) {
  set.seed(seed)
  d <- data.table::as.data.table(cov_dt)[entrez_id %in% universe & !is.na(get(cov_col))]
  # rank-based bins so heavy-tailed covariates (CpG count, length) split sensibly
  d[, bin := cut(rank(get(cov_col), ties.method = "first"),
                 breaks = n_bins, labels = FALSE)]
  fg_bins <- d[entrez_id %in% fg_genes, table(bin)]
  
  keep <- unlist(lapply(names(fg_bins), function(b) {
    pool <- d[bin == as.integer(b) & !entrez_id %in% fg_genes, entrez_id]
    take <- min(length(pool), fg_bins[[b]] * controls_per_fg)
    if (take > 0) sample(pool, take) else character(0)
  }))
  union(fg_genes, keep)   # foreground guaranteed present
}
################################################################################

# test enrichment of ME for each quadrant vs the other three combined

# --- Helper: safe Fisher with edge cases (all zeros, etc.)
.safe_fisher <- function(a, b, c, d) {
  mat <- matrix(c(a, b, c, d), nrow = 2, byrow = TRUE,
                dimnames = list(c("this_quadrant","others"), c("inME","notME")))
  # If any row or column totals are zero, Fisher’s test is not defined
  if (any(rowSums(mat) == 0) || any(colSums(mat) == 0)) {
    return(list(or = NA_real_, p = NA_real_))
  } else {
    ft <- fisher.test(mat)
    return(list(or = unname(ft$estimate), p = ft$p.value))
  }
}

test_enrichment_quadrants <- function(quad_list, putativeME_GR, me_col = "set") {
  # If no 'set' column, treat all ME as one group "ALL"
  if (!(me_col %in% names(mcols(putativeME_GR)))) {
    me_sets <- "ALL"
    putativeME_GR$..tmp_set.. <- "ALL"
    me_col <- "..tmp_set.."
  } else {
    me_sets <- unique(as.character(mcols(putativeME_GR)[[me_col]]))
  }
  
  # Total elements per quadrant (each element counted once)
  totals <- vapply(quad_list, length, integer(1))
  
  # Iterate over ME sets
  out <- lapply(me_sets, function(me_name) {
    me_subset <- putativeME_GR[mcols(putativeME_GR)[[me_col]] == me_name]
    
    # Count how many elements in each quadrant overlap the ME subset
    inME <- vapply(quad_list, function(gr) {
      ov <- findOverlaps(gr, me_subset, ignore.strand = TRUE)
      length(unique(queryHits(ov)))  # number of quadrant elements hitting at least one ME
    }, integer(1))
    
    # Build quadrant-vs-others 2x2 tests
    bind_rows(lapply(names(quad_list), function(q) {
      a <- inME[[q]]
      b <- totals[[q]] - a
      c <- sum(inME[names(inME) != q])
      d <- sum(totals[names(totals) != q]) - c
      
      fs <- .safe_fisher(a, b, c, d)
      
      tibble(
        CpG_set            = me_name,
        quadrant          = q,
        inME              = a,
        total             = totals[[q]],
        others_inME       = c,
        others_total      = sum(totals) - totals[[q]],
        pct_inME          = 100 * a / totals[[q]],
        pct_inME_others   = 100 * c / (sum(totals) - totals[[q]]),
        odds_ratio        = fs$or,
        p_value           = fs$p
      )
    }))
  }) %>% bind_rows() %>%
    mutate(p_adj_BH = p.adjust(p_value, method = "BH"))
  
  out
}

# Compute overlap across any number of groups and plot a Venn diagram
plotMyVenn <- function(cutoff, ...) {
  groups <- list(...)                         # list of data.frames (each has name, alpha)
  
  # 1) Overlap among all names (unfiltered)
  sets_unfilt <- lapply(groups, function(df) df$name)
  overlap <- Reduce(intersect, sets_unfilt)
  
  message(paste0("There are ", length(overlap), " overlapping CpGs between these groups (unfiltered)."))
  
  # 2) Apply cutoff AND keep only overlapping names (so sets are comparable on the same universe)
  sets <- lapply(groups, function(df) df$name[df$alpha >= cutoff & df$name %in% overlap])
  
  # 3) Optional: add names to sets if you passed named arguments
  if (!is.null(dots <- match.call(expand.dots = FALSE)$...) && length(names(dots))) {
    nm <- names(dots)
    if (any(nzchar(nm))) names(sets) <- ifelse(nzchar(nm), nm, paste0("group", seq_along(sets)))
  }
  
  # 4) Plot
  p <- ggVennDiagram(sets, label_alpha = 0) +
    scale_fill_gradient2(low = "white", mid = "yellow", high = "red") +
    ggtitle(paste0("Pr(hv) ≥ ", cutoff), 
            subtitle = paste0("Sequenced CpGs N = ", length(overlap)))
  
  return(p)
}

## functions_S06.R
## Functions extracted from S06 for reuse in downstream scripts

make_MEsetdt <- function(sets, GR) {
  MEsetdt <- rbindlist(lapply(names(sets), function(nm) {
    hits <- findOverlaps(sets[[nm]], GR)
    data.table(
      logBF_per_ds = GR$logBF_per_ds_allLayers[subjectHits(hits)],
      ME = nm
    )
  }))
  na.omit(MEsetdt)
}

make_MEsetdt_regionMean <- function(sets, geomMeanGR) {
  MEsetdt <- rbindlist(lapply(names(sets), function(nm) {
    hits <- findOverlaps(sets[[nm]], geomMeanGR)
    dt <- data.table(
      region_idx    = queryHits(hits),
      alpha_geomean = geomMeanGR$alpha_geomean[subjectHits(hits)],
      ME = nm
    )
    dt[, .(alpha_geomean = mean(alpha_geomean, na.rm = TRUE)),
       by = .(region_idx, ME)]
  }))
  na.omit(MEsetdt)
}

plot_decay_curve <- function(MEsetdt) {
  thresholds <- seq(10, 90, by = 10) / 100
  prop_table <- rbindlist(lapply(thresholds, function(thr) {
    MEsetdt[, .(
      proportion = mean(logBF_per_ds > thr, na.rm = TRUE),
      n_above    = sum(logBF_per_ds > thr, na.rm = TRUE),
      n_total    = .N
    ), by = ME][, threshold := thr]
  }))
  
  # Build colour vector: black for reference, Set2 for the rest
  me_levels <- unique(prop_table$ME)
  other_levels <- setdiff(me_levels, "mQTLcontrols")
  set2_cols <- RColorBrewer::brewer.pal(max(length(other_levels), 3), "Set2")
  my_cols <- c(mQTLcontrols = "black",
               setNames(set2_cols[seq_along(other_levels)], other_levels))
  
  ggplot(prop_table, aes(x = threshold, y = proportion, colour = ME)) +
    geom_line(linewidth = 3) +
    geom_point(size = 5) +
    scale_x_continuous("Hypervariability score percentile", breaks = thresholds) +
    scale_y_continuous("Proportion above percentile", labels = scales::percent) +
    scale_colour_manual(values = my_cols) +
    theme_bw()
}

plot_decay_curve_layered <- function(MEsetdt, title = "Decay curve by layer") {
  thresholds <- seq(0, 100, by = 10) / 100
  proportion <- seq(0, 100, by = 10) / 100
  
  # melt the 3 alpha columns to long format
  long <- melt(MEsetdt,
               id.vars = "ME",
               measure.vars = c("alpha_endo", "alpha_meso", "alpha_ecto"),
               variable.name = "layer", value.name = "alpha")
  
  prop_table <- rbindlist(lapply(thresholds, function(thr) {
    long[, .(
      proportion = mean(alpha > thr, na.rm = TRUE),
      n_above    = sum(alpha > thr, na.rm = TRUE),
      n_total    = .N
    ), by = .(ME, layer)][, threshold := thr]
  }))
  
  # colours
  me_levels    <- unique(prop_table$ME)
  other_levels <- setdiff(me_levels, "mQTLcontrols")
  set2_cols    <- RColorBrewer::brewer.pal(max(length(other_levels), 3), "Set2")
  my_cols      <- c(mQTLcontrols = "black",
                    setNames(set2_cols[seq_along(other_levels)], other_levels))
  
  ggplot(prop_table, aes(x = threshold, y = proportion, colour = ME)) +
    geom_line() +
    geom_point() +
    facet_wrap(~ layer, nrow = 1,
               labeller = labeller(layer = c(
                 alpha_endo = "Endoderm",
                 alpha_meso = "Mesoderm",
                 alpha_ecto = "Ectoderm"))) +
    scale_x_continuous("Pr(HV) threshold", breaks = thresholds) +
    scale_y_continuous("Proportion above threshold", breaks = proportion, labels = scales::percent) +
    scale_colour_manual(values = my_cols) +
    theme_bw() +
    ggtitle(title)
}

plot_residuals_layered <- function(MEsetdt, title = "Excess Pr(HV) vs mQTLcontrols by layer") {
  thresholds <- seq(0, 100, by = 10) / 100
  
  long <- melt(MEsetdt,
               id.vars = "ME",
               measure.vars = c("alpha_endo", "alpha_meso", "alpha_ecto"),
               variable.name = "layer", value.name = "alpha")
  
  prop_table <- rbindlist(lapply(thresholds, function(thr) {
    long[, .(
      proportion = mean(alpha > thr, na.rm = TRUE)
    ), by = .(ME, layer)][, threshold := thr]
  }))
  
  # subtract control proportion per layer × threshold
  ctrl <- prop_table[ME == "mQTLcontrols", .(layer, threshold, ctrl_proportion = proportion)]
  prop_table <- merge(prop_table, ctrl, by = c("layer", "threshold"))
  prop_table[, residual := proportion - ctrl_proportion]
  prop_table <- prop_table[ME != "mQTLcontrols"]
  
  # layer factor order
  layer_labels <- c(alpha_endo = "Endoderm",
                    alpha_meso = "Mesoderm",
                    alpha_ecto = "Ectoderm")
  prop_table[, layer_label := factor(layer_labels[as.character(layer)],
                                     levels = c("Endoderm", "Mesoderm", "Ectoderm"))]
  
  # colours
  me_levels    <- unique(prop_table$ME)
  other_levels <- setdiff(me_levels, "mQTLcontrols")
  set2_cols    <- RColorBrewer::brewer.pal(max(length(other_levels), 3), "Set2")
  my_cols      <- setNames(set2_cols[seq_along(other_levels)], other_levels)
  
  ggplot(prop_table, aes(x = threshold, y = residual, colour = ME)) +
    geom_line() +
    geom_point() +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "black", linewidth = 0.4) +
    facet_wrap(~ layer_label, nrow = 1) +
    scale_x_continuous("Pr(HV) threshold", breaks = thresholds) +
    scale_y_continuous("Excess proportion vs mQTLcontrols",
                       labels = scales::percent) +
    scale_colour_manual(values = my_cols) +
    theme_bw(base_size = 11) +
    theme(legend.position = "right") +
    ggtitle(title)
}

# ── Compute per-CpG interlayer correlation from raw meth
compute_percpg_interlayer_corr <- function(meth_sub) {
  
  meth_sub[, pos := as.integer(sub(".*_", "", cpg_site))]
  
  # mean per (patient, germ_layer, pos) — collapses multiple tissues same layer
  meth_agg <- meth_sub[, .(methylation = mean(methylation, na.rm = TRUE)),
                       by = .(patient_id, germ_layer, pos, cpg_site)]
  
  # wide: one column per germ layer
  wide <- dcast(meth_agg, patient_id + pos + cpg_site ~ germ_layer,
                value.var = "methylation")
  
  layers_present <- intersect(c("Endo", "Meso", "Ecto"), names(wide))
  if (length(layers_present) < 2) return(NULL)
  
  layer_pairs <- combn(layers_present, 2, simplify = FALSE)
  
  rbindlist(lapply(layer_pairs, function(pair) {
    l1 <- pair[1]; l2 <- pair[2]
    
    # per-CpG correlation across patients
    wide[, {
      idx <- !is.na(get(l1)) & !is.na(get(l2))
      if (sum(idx) >= 3) {
        list(r    = cor(get(l1)[idx], get(l2)[idx], method = "pearson"),
             n    = sum(idx),
             pair = paste(l1, l2, sep = "-"))
      } else {
        list(r = NA_real_, n = sum(idx), pair = paste(l1, l2, sep = "-"))
      }
    }, by = .(pos, cpg_site)]
  }))
}

plot_candidate_locus <- function(gene_name_arg,
                                 candidates_cpgs_full,
                                 interlayer_loyfer,
                                 meth,
                                 gene_coords_dt,
                                 table3layers,
                                 flank        = 5000,
                                 min_samples  = 5,
                                 peak_span    = 0.3) {
  
  ## patchwork is needed for the 2x2 assembly + the nested panel d
  if (!requireNamespace("patchwork", quietly = TRUE))
    stop("plot_candidate_locus() needs the 'patchwork' package.")
  
  ## ── palettes (colour-blind friendly, matched to the germ layers) ─────────────
  layer_pal <- c(Endo = "#009E73", Meso = "#56B4E9", Ecto = "#CC79A7")
  corr_pal  <- c("Inter Endo\u00d7Meso" = "grey55",
                 "Intra Endo"           = "#009E73",
                 "Intra Meso"           = "#56B4E9",
                 "Intra Ecto"           = "#CC79A7")
  me_yellow <- "#E6AB02"
  
  ## ── Gene coordinates ─────────────────────────────────────────────────────────
  gc <- gene_coords_dt[gene_name == gene_name_arg]
  if (nrow(gc) == 0)
    stop(sprintf("Gene '%s' not found in gene_coords_dt", gene_name_arg))
  gene_start <- gc$start
  gene_end   <- gc$end
  chr        <- as.character(gc$seqnames)
  x_min      <- gene_start - flank
  x_max      <- gene_end   + flank
  
  ## shared building blocks for the three linear (a/b/c) panels
  gene_band <- annotate("rect",
                        xmin = gene_start, xmax = gene_end,
                        ymin = -Inf,       ymax = Inf,
                        fill = "grey90",   alpha = 0.6)
  kb_lab       <- function(x) paste0(round(x / 1e3, 1), " kb")
  shared_x     <- scale_x_continuous("Position (hg38)", labels = kb_lab, expand = c(0.01, 0))
  shared_coord <- coord_cartesian(xlim = c(x_min, x_max))
  base_th      <- theme_bw(base_size = 9) +
    theme(panel.grid.minor = element_blank(),
          plot.subtitle    = element_text(size = 7.5))
  hide_x       <- theme(axis.title.x = element_blank(), axis.text.x = element_blank())
  
  ## ── CpG-level table for this gene ────────────────────────────────────────────
  cpg_sub <- copy(as.data.table(candidates_cpgs_full)[gene == gene_name_arg])
  cpg_sub[, pos := as.integer(sub(".*_", "", chr_pos))]
  
  # alpha_geomean: use from candidates_cpgs_full if present, else join table3layers
  if (!"alpha_geomean" %in% names(cpg_sub) || all(is.na(cpg_sub$alpha_geomean))) {
    cpg_sub <- merge(
      cpg_sub,
      as.data.table(table3layers)[, .(chr_pos, alpha_geomean)],
      by = "chr_pos", all.x = TRUE)
  } else if ("alpha_geomean.x" %in% names(cpg_sub)) {
    cpg_sub[, alpha_geomean := fcoalesce(alpha_geomean.x, alpha_geomean.y)]
    cpg_sub[, c("alpha_geomean.x", "alpha_geomean.y") := NULL]
  }
  # CpGs not matched get NA -> set to 0 so panel a still renders
  cpg_sub[is.na(alpha_geomean), alpha_geomean := 0]
  if (nrow(cpg_sub) == 0)
    stop(sprintf("No CpGs found for gene '%s'", gene_name_arg))
  
  gene_title <- sprintf("%s  (%s:%s-%s, flank \u00b1%gkb)",
                        gene_name_arg, chr,
                        format(gene_start, big.mark = ","),
                        format(gene_end,   big.mark = ","),
                        flank / 1e3)
  
  ## ═══ Panel a : ME test — alpha_geomean, yellow if >= 0.5 ══════════════════════
  cpg_sub[, is_me := alpha_geomean >= 0.5]
  pa <- ggplot(cpg_sub, aes(pos, alpha_geomean)) +
    gene_band +
    geom_hline(yintercept = 0.5, linetype = 2, linewidth = 0.3) +
    geom_point(aes(colour = is_me), size = 1, alpha = 0.85) +
    scale_colour_manual(values = c(`TRUE` = me_yellow, `FALSE` = "grey60"),
                        guide = "none") +
    shared_x + shared_coord +
    scale_y_continuous(limits = c(0, 1), expand = expansion(mult = c(0.02, 0.05))) +
    base_th + hide_x +
    labs(y = "Pr(HV)\ngeomean",
         title    = gene_title,
         subtitle = "a. ME test: yellow = alpha_geomean \u2265 0.5") +
    theme(plot.title = element_text(face = "bold", size = 11))
  
  ## ═══ Panel b : layer-specific test ═══════════════════════════════════════════
  layer_cols <- intersect(c("alpha_endo", "alpha_meso", "alpha_ecto"), names(cpg_sub))
  pb <- NULL
  if (length(layer_cols) == 3) {
    b   <- cpg_sub[, .(pos, alpha_endo, alpha_meso, alpha_ecto)]
    m   <- as.matrix(b[, .(alpha_endo, alpha_meso, alpha_ecto)])
    b[, max_alpha := suppressWarnings(apply(m, 1, max, na.rm = TRUE))]
    b[, dom_idx   := max.col(replace(m, is.na(m), -Inf), ties.method = "first")]
    b[, dom_layer := c("Endo", "Meso", "Ecto")[dom_idx]]
    b[, delta := apply(m, 1, function(v) {
      v <- sort(v[is.finite(v)], decreasing = TRUE)
      if (length(v) >= 2) v[1] - v[2] else NA_real_
    })]
    b <- b[is.finite(max_alpha)]
    b[, dom_layer := factor(dom_layer, levels = c("Ecto", "Endo", "Meso"))]
    
    pb <- ggplot(b, aes(pos, max_alpha)) +
      gene_band +
      geom_hline(yintercept = 0.5, linetype = 2, linewidth = 0.3) +
      geom_point(aes(colour = dom_layer, size = delta), alpha = 0.75) +
      scale_colour_manual("Dominant\nlayer",
                          values = c(Ecto = layer_pal[["Ecto"]],
                                     Endo = layer_pal[["Endo"]],
                                     Meso = layer_pal[["Meso"]]),
                          drop = FALSE) +
      scale_size_continuous("Delta Pr(HV)\n(max \u2212 2nd)", range = c(0.3, 3.2)) +
      shared_x + shared_coord +
      base_th + hide_x +
      labs(y = "max Pr(HV)\nacross layers",
           subtitle = paste0("b. Layer-specific test | Colour = dominant layer | ",
                             "Size = delta Pr(HV) (max \u2212 2nd)"))
  }
  
  ## ═══ Panel c : inter- vs intra-layer Pearson r ═══════════════════════════════
  il <- copy(as.data.table(interlayer_loyfer))
  if ("cpg_site" %in% names(il)) il[, pos := as.integer(sub(".*_", "", cpg_site))]
  inter_dt <- if (all(c("pos", "r_Endo_Meso") %in% names(il)))
    il[pos >= x_min & pos <= x_max, .(pos, r = r_Endo_Meso, grp = "Inter Endo\u00d7Meso")]
  else NULL
  
  intra_parts <- list()
  if ("r_intra_Endo" %in% names(cpg_sub))
    intra_parts[["Intra Endo"]] <- cpg_sub[, .(pos, r = r_intra_Endo, grp = "Intra Endo")]
  if ("r_intra_Meso" %in% names(cpg_sub))
    intra_parts[["Intra Meso"]] <- cpg_sub[, .(pos, r = r_intra_Meso, grp = "Intra Meso")]
  if ("r_intra_Ecto" %in% names(cpg_sub))
    intra_parts[["Intra Ecto"]] <- cpg_sub[, .(pos, r = r_intra_Ecto, grp = "Intra Ecto")]
  
  corr_dt <- rbindlist(c(list(inter_dt), intra_parts), use.names = TRUE, fill = TRUE)
  corr_dt <- corr_dt[!is.na(r)]
  pc <- NULL
  if (nrow(corr_dt) > 0) {
    corr_dt[, grp := factor(grp, levels = names(corr_pal))]
    pc <- ggplot(corr_dt, aes(pos, r, colour = grp, fill = grp)) +
      gene_band +
      geom_hline(yintercept = c(-0.5, 0, 0.5), linetype = 2,
                 linewidth = 0.25, colour = "grey40") +
      geom_point(size = 0.5, alpha = 0.30) +
      geom_smooth(method = "loess", span = peak_span, se = TRUE,
                  linewidth = 0.7, alpha = 0.15) +
      scale_colour_manual("Correlation", values = corr_pal, drop = FALSE) +
      scale_fill_manual("Correlation", values = corr_pal, drop = FALSE) +
      shared_x + shared_coord +
      scale_y_continuous(limits = c(-1, 1)) +
      base_th +
      labs(y = "Pearson r",
           subtitle = paste0("c. Grey = inter-layer (Endo\u00d7Meso) | ",
                             "Coloured = intra-layer (within individuals)"))
  }
  
  ## ═══ Panels d-g : LD-style pairwise r (all samples + one per germ layer) ══════
  ## Prepare a per-sample x CpG methylation table for the whole window, keeping
  ## germ_layer so we can subset per layer.
  meth_dt <- copy(as.data.table(meth))
  mdw <- data.table()
  if (nrow(meth_dt) > 0 &&
      all(c("methylation", "cpg_site", "patient_id") %in% names(meth_dt))) {
    if (!"pos" %in% names(meth_dt))
      meth_dt[, pos := as.integer(sub(".*_", "", cpg_site))]
    mdw <- meth_dt[pos >= x_min & pos <= x_max & !is.na(methylation)]
    if (nrow(mdw) > 0) {
      mdw[, sample_id := if ("source_tissue_celltype" %in% names(mdw))
        paste(patient_id, source_tissue_celltype, sep = "|")
        else as.character(patient_id)]
      if (!"germ_layer" %in% names(mdw)) mdw[, germ_layer := NA_character_]
      mdw <- mdw[, .(methylation = mean(methylation, na.rm = TRUE)),
                 by = .(sample_id, germ_layer, cpg_site, pos)]
    }
  }
  
  max_ld_cpg <- 600L   # thin CpGs beyond this for tractable, readable triangles
  
  ## Helper: build one LD-style pairwise-r heatmap from a sample x CpG table.
  ## Uses a CpG *index* axis (one equal cell per CpG) so the triangle fills even
  ## when CpG spacing is irregular; a few breaks are labelled with real positions.
  make_ld <- function(md_sub, label, ms) {
    if (is.null(md_sub) || !nrow(md_sub)) return(NULL)
    keep   <- md_sub[, .(n = uniqueN(sample_id)), by = .(cpg_site, pos)][n >= ms]
    md_sub <- md_sub[cpg_site %in% keep$cpg_site]
    lev    <- sort(unique(md_sub$pos))
    if (length(lev) < 3) return(NULL)
    if (length(lev) > max_ld_cpg)                       # thin evenly
      lev <- lev[round(seq(1, length(lev), length.out = max_ld_cpg))]
    md_sub <- md_sub[pos %in% lev]
    
    w   <- dcast(md_sub, sample_id ~ pos, value.var = "methylation")
    mat <- as.matrix(w[, -1, with = FALSE])
    mat <- mat[, order(as.integer(colnames(mat))), drop = FALSE]
    if (ncol(mat) < 3) return(NULL)
    cpos   <- as.integer(colnames(mat))
    cormat <- suppressWarnings(stats::cor(mat, use = "pairwise.complete.obs"))
    n      <- ncol(cormat)
    
    long <- as.data.table(as.table(cormat))
    setnames(long, c("c1", "c2", "r"))
    idx  <- setNames(seq_len(n), colnames(cormat))
    long[, i := idx[as.character(c1)]]
    long[, j := idx[as.character(c2)]]
    long <- long[j > i & !is.na(r)]                     # upper triangle
    if (!nrow(long)) return(NULL)
    
    br <- unique(round(seq(1, n, length.out = 6)))
    ggplot(long, aes(i, j, fill = r)) +
      geom_raster() +
      scale_fill_gradient2("Pearson r", low = "#2166AC", mid = "white",
                           high = "#D73027", midpoint = 0, limits = c(-1, 1)) +
      scale_x_continuous(breaks = br, labels = kb_lab(cpos[br]), expand = c(0, 0)) +
      scale_y_continuous(breaks = br, labels = kb_lab(cpos[br]), expand = c(0, 0)) +
      coord_fixed() +
      base_th +
      theme(axis.title  = element_blank(),
            axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
      labs(subtitle = label)
  }
  
  layer_min <- max(3L, min_samples %/% 2L)               # relaxed for single layers
  ld_all  <- make_ld(mdw[, .(sample_id, cpg_site, pos, methylation)],
                     sprintf("d. Co-methylation pairwise r \u2014 %s \u00b1%gkb (all samples)",
                             gene_name_arg, flank / 1e3),
                     min_samples)
  ld_endo <- make_ld(mdw[germ_layer == "Endo", .(sample_id, cpg_site, pos, methylation)],
                     "e. LD \u2014 Endoderm", layer_min)
  ld_meso <- make_ld(mdw[germ_layer == "Meso", .(sample_id, cpg_site, pos, methylation)],
                     "f. LD \u2014 Mesoderm", layer_min)
  ld_ecto <- make_ld(mdw[germ_layer == "Ecto", .(sample_id, cpg_site, pos, methylation)],
                     "g. LD \u2014 Ectoderm", layer_min)
  
  ## CpG-density track (position based); placed as a compact inset in the empty
  ## lower-right corner of the 'all samples' triangle so it matches the square.
  pd_dens <- NULL
  if (nrow(mdw) > 0) {
    pd_dens <- ggplot(data.table(pos = sort(unique(mdw$pos))), aes(pos)) +
      geom_histogram(bins = 60, fill = "grey40") +
      scale_x_continuous(labels = kb_lab, limits = c(x_min, x_max), expand = c(0, 0)) +
      base_th +
      theme(axis.title.x   = element_blank(),
            axis.title.y   = element_text(size = 6),
            axis.text      = element_text(size = 5),
            plot.background = element_rect(fill = "white", colour = NA)) +
      labs(y = "CpG\ndensity")
  }
  pd_all <- if (!is.null(ld_all) && !is.null(pd_dens))
    ld_all +
    patchwork::inset_element(pd_dens,
                             left = 0.50, bottom = 0.02,
                             right = 1.00, top   = 0.32,
                             align_to = "panel")
  else ld_all
  
  ## ── Assemble the figure ──────────────────────────────────────────────────────
  ## Row 1: a | b   Row 2: c | d(all)   Row 3: e | f | g  (per-layer LD)
  row1 <- patchwork::wrap_plots(Filter(Negate(is.null), list(pa, pb)), ncol = 2)
  row2 <- patchwork::wrap_plots(Filter(Negate(is.null), list(pc, pd_all)), ncol = 2)
  
  layer_ld <- Filter(Negate(is.null), list(ld_endo, ld_meso, ld_ecto))
  if (length(layer_ld) > 0) {
    row3     <- patchwork::wrap_plots(layer_ld, ncol = 3, guides = "collect")
    combined <- patchwork::wrap_plots(row1, row2, row3, ncol = 1,
                                      heights = c(1, 1.15, 0.9))
  } else {
    combined <- patchwork::wrap_plots(row1, row2, ncol = 1, heights = c(1, 1.2))
  }
  return(combined)
}

## Scripts S04 and S05
fisher_test_te <- function(te_gr, target, background,
                           label = "TE", nameTarget = "foreground") {
  fg_in  <- sum(overlapsAny(target,     te_gr, ignore.strand = TRUE))
  bg_in  <- sum(overlapsAny(background, te_gr, ignore.strand = TRUE))
  fg_out <- length(target)     - fg_in
  bg_out <- length(background) - bg_in
  
  contingency <- matrix(c(fg_in, fg_out, bg_in, bg_out),
                        nrow = 2, byrow = TRUE,
                        dimnames = list(c(nameTarget, "background"),
                                        c(paste0("in_", label), paste0("not_in_", label))))
  test <- fisher.test(contingency, alternative = "two.sided")   # two-sided -> finite CI + detects depletion
  list(label       = label,
       contingency = contingency,
       pvalue      = test$p.value,
       odds_ratio  = unname(test$estimate),
       conf_low    = unname(test$conf.int[1]),
       conf_high   = unname(test$conf.int[2]))
}


## Centromere enrichment test for S04
# Parse coordinates from name vectors
parse_cpg_names <- function(names_vec) {
  dt <- data.table(name = names_vec)
  dt[, chr := sub("^(chr[^_]+)_.*", "\\1", name)]        # "chr1"
  dt[, pos := as.integer(sub("^chr[^_]+_(\\d+)$", "\\1", name))]
  dt[, pos_end := pos]
  dt
}

getEnrichCentroTelo <- function(){
  top <- top99q_CpGs
  hv_dt <- parse_cpg_names(top)
  totalSites <- table3layers_coveredIn3$chr_pos
  total_dt <- parse_cpg_names(totalSites)  # all background sites
  
  # 2. Load regions
  centro <- fread(here("gitignore/centromeres_hg38.bed"),
                  col.names = c("chr", "start", "end", "band", "stain"))
  centro[, region := "centromere"]
  
  # Add 1Mb subtelomeric buffer using chrom sizes
  chrom_sizes <- fread("https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/chromInfo.txt.gz",
                       col.names = c("chr", "size", "file"))
  chrom_sizes  <- chrom_sizes[chr %in% paste0("chr", c(1:22, "X", "Y"))]
  SUBTELO_DIST <- 1e6
  
  subtelo <- rbind(
    chrom_sizes[, .(chr, start = 0L, end = as.integer(SUBTELO_DIST), region = "subtelomere")],
    chrom_sizes[, .(chr, start = as.integer(size - SUBTELO_DIST), end = size, region = "subtelomere")]
  )
  
  regions <- rbind(
    centro[, .(chr, start, end, region)],
    subtelo[, .(chr, start, end, region)]
  )
  setkey(regions, chr, start, end)
  
  # 3. Overlap function
  get_region_hits <- function(dt, regions) {
    setkey(dt, chr, pos, pos_end)
    hits <- foverlaps(dt, regions,
                      by.x = c("chr", "pos", "pos_end"),
                      by.y = c("chr", "start", "end"),
                      type = "within", nomatch = NULL)
    unique(hits$name)  # CpG names overlapping any region
  }
  
  hv_in_centro    <- get_region_hits(copy(hv_dt),    regions[region == "centromere"])
  hv_in_subtelo   <- get_region_hits(copy(hv_dt),    regions[region == "subtelomere"])
  bg_in_centro    <- get_region_hits(copy(total_dt), regions[region == "centromere"])
  bg_in_subtelo   <- get_region_hits(copy(total_dt), regions[region == "subtelomere"])
  
  # 4. Contingency tables + Fisher test
  enrich_test <- function(hv_in, bg_in, hv_all, bg_all, label) {
    a <- length(hv_in)                        # hvCpG in region
    b <- length(hv_all) - a                   # hvCpG outside
    c <- length(bg_in)                        # background in region
    d <- length(bg_all) - c                   # background outside
    
    mat <- matrix(c(a, b, c, d), nrow = 2,
                  dimnames = list(c("in_region", "outside"),
                                  c("hvCpG", "background")))
    
    ft  <- fisher.test(mat, alternative = "greater")
    pct_hv <- round(100 * a / length(hv_all), 2)
    pct_bg <- round(100 * c / length(bg_all), 2)
    fold   <- round(pct_hv / pct_bg, 2)
    
    cat("\n──", label, "──\n")
    cat("  top-1% hvCpGs in region:     ", a, "/", length(hv_all),
        paste0("(", pct_hv, "%)"), "\n")
    cat("  Background in region: ", c, "/", length(bg_all),
        paste0("(", pct_bg, "%)"), "\n")
    cat("  Fold enrichment:      ", fold, "\n")
    cat("  Fisher p (one-sided): ", ft$p.value, "\n")
    cat("  Odds ratio:           ", round(ft$estimate, 2), "\n")
  }
  
  enrich_test(hv_in_centro,  bg_in_centro,  top, totalSites, "Centromere")
  enrich_test(hv_in_subtelo, bg_in_subtelo, top, totalSites, "Subtelomere (1Mb)")
}

## ═════════════════════════════════════════════════════════════════════════════
## Functions required by S06 (target-region figure) — append to functions.R
## Conventions matched to the rest of functions.R:
##   - `meth` has: cpg_site, chr, pos, methylation, patient_id, sample_id,
##                 source_tissue_celltype, germ_layer
##   - germ_colours <- c(Endo="#1D9E75", Meso="#D85A30", Ecto="#185FA5")
##   - score column on the covered-in-3 table is logBF_per_ds (percentile too)
## ═════════════════════════════════════════════════════════════════════════════

## small shared helper (kb axis labels) — top-level so all fns can use it
kb_lab <- function(x) paste0(round(x / 1e3, 1), " kb")

# ── plot_raw_meth ─────────────────────────────────────────────────────────────
# Raw per-CpG methylation across a window, coloured by germ layer.
plot_raw_meth <- function(meth, region_gr, title = NULL,
                          germ_colours = c(Endo = "#1D9E75",
                                           Meso = "#D85A30",
                                           Ecto = "#185FA5")) {
  chr_sel <- as.character(seqnames(region_gr))[1]
  x_min   <- min(start(region_gr)); x_max <- max(end(region_gr))
  d <- as.data.table(meth)[chr == chr_sel & pos >= x_min & pos <= x_max]
  if (!nrow(d)) return(ggplot() + theme_void() +
                         labs(title = title, subtitle = "no CpGs in window"))
  ggplot(d, aes(pos, methylation, colour = germ_layer)) +
    geom_point(alpha = 0.35, size = 0.7) +
    geom_smooth(aes(group = germ_layer), method = "loess", span = 0.3,
                se = FALSE, linewidth = 0.6) +
    scale_colour_manual(values = germ_colours, name = "Germ layer") +
    scale_x_continuous("Position (hg38)", labels = kb_lab,
                       limits = c(x_min, x_max), expand = c(0.01, 0)) +
    scale_y_continuous("Methylation", limits = c(0, 1)) +
    theme_bw(base_size = 10) +
    theme(panel.grid.minor = element_blank()) +
    { if (!is.null(title)) ggtitle(title) }
}

# ── plot_percpg_interlayer_corr ───────────────────────────────────────────────
# Per-CpG inter-germ-layer |r| across a window (uses compute_percpg_interlayer_corr).
plot_percpg_interlayer_corr <- function(meth, region_gr, title = NULL) {
  chr_sel <- as.character(seqnames(region_gr))[1]
  x_min   <- min(start(region_gr)); x_max <- max(end(region_gr))
  d <- as.data.table(meth)[chr == chr_sel & pos >= x_min & pos <= x_max]
  if (!nrow(sub)) return(ggplot() + theme_void() +
                           labs(title = title, subtitle = "no CpGs in window"))
  corr <- compute_percpg_interlayer_corr(copy(sub))
  if (is.null(corr) || !nrow(corr))
    return(ggplot() + theme_void() +
             labs(title = title, subtitle = "insufficient paired samples"))
  corr[, abs_r := abs(r)]
  ggplot(corr[!is.na(abs_r)], aes(pos, abs_r, colour = pair)) +
    geom_point(alpha = 0.6, size = 1) +
    geom_line(aes(group = pair), alpha = 0.4) +
    scale_colour_brewer(palette = "Dark2", name = "Layer pair") +
    scale_x_continuous("Position (hg38)", labels = kb_lab,
                       limits = c(x_min, x_max), expand = c(0.01, 0)) +
    scale_y_continuous("Inter-layer |r|", limits = c(0, 1)) +
    theme_bw(base_size = 10) +
    theme(panel.grid.minor = element_blank()) +
    { if (!is.null(title)) ggtitle(title) }
}

# ── plot_region ───────────────────────────────────────────────────────────────
# Composite region panel: raw methylation on top, an annotation track
# (gene / VMR / TE) below, sharing the x-axis. Returns a patchwork.
plot_region <- function(region_gr, annot_gr, meth, title = NULL,
                        germ_colours = c(Endo = "#1D9E75",
                                         Meso = "#D85A30",
                                         Ecto = "#185FA5")) {
  if (!requireNamespace("patchwork", quietly = TRUE))
    stop("plot_region() needs the 'patchwork' package.")
  chr_sel <- as.character(seqnames(region_gr))[1]
  x_min   <- min(start(region_gr)); x_max <- max(end(region_gr))
  
  p_meth <- plot_raw_meth(meth, region_gr, title = title,
                          germ_colours = germ_colours) +
    theme(axis.title.x = element_blank(), axis.text.x = element_blank())
  
  ann <- as.data.table(annot_gr)
  annot_cols <- c(gene = "#4477AA", geneVMR = "#EE6677", TE = "#228833")
  ann[, y := as.integer(factor(annot_type))]
  p_annot <- ggplot(ann) +
    geom_rect(aes(xmin = start, xmax = end, ymin = y - 0.3, ymax = y + 0.3,
                  fill = annot_type), colour = "grey20", linewidth = 0.2) +
    geom_text(aes(x = (start + end) / 2, y = y, label = name),
              size = 2.6, vjust = -1.1) +
    scale_fill_manual(values = annot_cols, name = "Feature") +
    scale_x_continuous("Position (hg38)", labels = kb_lab,
                       limits = c(x_min, x_max), expand = c(0.01, 0)) +
    scale_y_continuous(NULL, breaks = NULL,
                       limits = c(0.5, max(ann$y) + 0.7)) +
    theme_bw(base_size = 10) +
    theme(panel.grid = element_blank())
  
  patchwork::wrap_plots(p_meth, p_annot, ncol = 1, heights = c(3, 1)) &
    patchwork::plot_layout(guides = "collect")
}

# ── make_region_ld_plots ──────────────────────────────────────────────────────
# Co-methylation (pairwise Pearson r) heatmaps over a region, all samples and
# per germ layer. Wraps the make_ld() logic. Returns a named list of ggplots.
make_region_ld_plots <- function(region_gr, meth, label, feature_ticks = NULL,
                                 min_samples = 5, max_ld_cpg = 60) {
  base_th <- theme_bw(base_size = 9) +
    theme(panel.grid = element_blank(),
          plot.subtitle = element_text(size = 8))
  
  chr_sel <- as.character(seqnames(region_gr))[1]
  x_min   <- min(start(region_gr)); x_max <- max(end(region_gr))
  d <- as.data.table(meth)[chr == chr_sel & pos >= x_min & pos <= x_max]
  
  # internal LD heatmap builder (self-contained copy of make_ld)
  make_ld <- function(md_sub, sub_label, ms) {
    if (is.null(md_sub) || !nrow(md_sub)) return(NULL)
    keep   <- md_sub[, .(n = uniqueN(sample_id)), by = .(cpg_site, pos)][n >= ms]
    md_sub <- md_sub[cpg_site %in% keep$cpg_site]
    lev    <- sort(unique(md_sub$pos))
    if (length(lev) < 3) return(NULL)
    if (length(lev) > max_ld_cpg)
      lev <- lev[round(seq(1, length(lev), length.out = max_ld_cpg))]
    md_sub <- md_sub[pos %in% lev]
    
    w   <- dcast(md_sub, sample_id ~ pos, value.var = "methylation")
    mat <- as.matrix(w[, -1, with = FALSE])
    mat <- mat[, order(as.integer(colnames(mat))), drop = FALSE]
    if (ncol(mat) < 3) return(NULL)
    cpos   <- as.integer(colnames(mat))
    cormat <- suppressWarnings(stats::cor(mat, use = "pairwise.complete.obs"))
    n      <- ncol(cormat)
    
    long <- as.data.table(as.table(cormat)); setnames(long, c("c1","c2","r"))
    idx  <- setNames(seq_len(n), colnames(cormat))
    long[, `:=`(i = idx[as.character(c1)], j = idx[as.character(c2)])]
    long <- long[j > i & !is.na(r)]
    if (!nrow(long)) return(NULL)
    
    br <- unique(round(seq(1, n, length.out = 6)))
    ggplot(long, aes(i, j, fill = r)) +
      geom_raster() +
      scale_fill_gradient2("Pearson r", low = "#2166AC", mid = "white",
                           high = "#D73027", midpoint = 0, limits = c(-1, 1)) +
      scale_x_continuous(breaks = br, labels = kb_lab(cpos[br]), expand = c(0, 0)) +
      scale_y_continuous(breaks = br, labels = kb_lab(cpos[br]), expand = c(0, 0)) +
      coord_fixed() + base_th +
      theme(axis.title = element_blank(),
            axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
      labs(subtitle = sub_label)
  }
  
  layer_min <- max(3L, min_samples %/% 2L)
  cols <- c("sample_id","cpg_site","pos","methylation")
  
  list(
    meth = make_ld(mdw[, ..cols],
                   sprintf("Co-methylation pairwise r \u2014 %s (all samples)", label),
                   min_samples),
    endo = make_ld(mdw[germ_layer == "Endo", ..cols], "Endoderm", layer_min),
    meso = make_ld(mdw[germ_layer == "Meso", ..cols], "Mesoderm", layer_min),
    ecto = make_ld(mdw[germ_layer == "Ecto", ..cols], "Ectoderm", layer_min)
  )
}

## ---- Save any table as a styled gt PDF ----
##   df          : data.frame / data.table
##   file        : output path (.pdf, .png or .html)
##   labels      : optional named list, column name -> displayed header
##   sci_cols    : columns to show in scientific notation (e.g. p-values)
##   int_cols    : columns to show as integers with thousands separators
##   title       : optional table title
##   group_col   : optional column used to split rows into groups (e.g. ontology)
save_gt_table <- function(df, file, labels = NULL, sci_cols = NULL, int_cols = NULL,
                          title = NULL, group_col = NULL) {
  # library(gt) must be loaded
  tab <- gt(as.data.frame(df), groupname_col = group_col)
  if (length(int_cols)) tab <- fmt_number(tab, columns = all_of(int_cols), decimals = 0)
  if (length(sci_cols)) tab <- fmt_scientific(tab, columns = all_of(sci_cols), decimals = 2)
  if (!is.null(labels)) tab <- cols_label(tab, .list = labels)
  if (!is.null(title))  tab <- tab_header(tab, title = title)
  tab <- tab %>%
    tab_style(style = cell_fill(color = "lightblue"),
              locations = cells_column_labels()) %>%
    tab_options(table.font.size = 13,
                data_row.padding = px(3))
  gtsave(tab, filename = file)
  invisible(tab)
}

functionsLoaded = TRUE
