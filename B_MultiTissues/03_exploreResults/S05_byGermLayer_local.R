#####################################################################
# S05 — Per-germ-layer hypervariability categories
#####################################################################

#####################################################################
## Prepare
library(here)
## Load libraries
source(here("B_MultiTissues", "quiet_library.R"))

## Load functions
if (!exists("functionsLoaded")) {
  source(here("B_MultiTissues/03_exploreResults", "functions.R"))}

#####################################################################

variant  <- "SNP_SDASMrm"
prep_dir <- here("gitignore/resultsAtlasPrepared", variant)

## Object created in S04 (GRanges of CpGs covered in all 3 layers, with per-layer scores)
load(here("gitignore/table3layers_coveredIn3_30_11_26.Rda"))
dt <- as.data.table(table3layers_coveredIn3)           # one row per covered-in-3 CpG
setnames(dt, "chr_pos", "chr_pos", skip_absent = TRUE) # ensure chr_pos exists

## ==============================================================================
## Definition of layer-specific HV CpGs
## Top 1% in one layer and bottom 50% in the other two layers
## ==============================================================================

q_top <- function(x) {
  quantile(x, probs = 0.99, na.rm = TRUE, names = FALSE)
}

q_bot <- function(x) {
  quantile(x, probs = 0.50, na.rm = TRUE, names = FALSE)
}

top_endo  <- q_top(dt$logBF_per_ds_endo)
top_meso  <- q_top(dt$logBF_per_ds_meso)
top_ecto  <- q_top(dt$logBF_per_ds_ecto)

bot_endo  <- q_bot(dt$logBF_per_ds_endo)
bot_meso  <- q_bot(dt$logBF_per_ds_meso)
bot_ecto  <- q_bot(dt$logBF_per_ds_ecto)

## Make category for every CpG
dt[, `:=`(
  hv_none =
    logBF_per_ds_endo <= bot_endo &
    logBF_per_ds_meso <= bot_meso &
    logBF_per_ds_ecto <= bot_ecto,
  hv_endo_only =
    logBF_per_ds_endo >= top_endo &
    logBF_per_ds_meso <= bot_meso &
    logBF_per_ds_ecto <= bot_ecto,
  hv_meso_only =
    logBF_per_ds_meso >= top_meso &
    logBF_per_ds_endo <= bot_endo &
    logBF_per_ds_ecto <= bot_ecto,
  hv_ecto_only =
    logBF_per_ds_ecto >= top_ecto &
    logBF_per_ds_endo <= bot_endo &
    logBF_per_ds_meso <= bot_meso,
  hv_endomeso =
    logBF_per_ds_endo >= top_endo &
    logBF_per_ds_meso >= top_meso &
    logBF_per_ds_ecto <= bot_ecto,
  hv_endoecto = 
    logBF_per_ds_endo >= top_endo &
    logBF_per_ds_meso <= bot_meso &
    logBF_per_ds_ecto >= top_ecto,
  hv_mesoecto = 
    logBF_per_ds_endo <= bot_endo &
    logBF_per_ds_meso >= top_meso &
    logBF_per_ds_ecto >= top_ecto,
  hv_mesoectoendo = ## // MEs
    logBF_per_ds_endo >= top_endo &
    logBF_per_ds_meso >= top_meso &
    logBF_per_ds_ecto >= top_ecto
)]

hv_counts <- data.table(
  category = c(
    "In no layer",
    "Mesoderm only",
    "Endoderm only",
    "Ectoderm only",
    "Endoderm + mesoderm",
    "Endoderm + ectoderm",
    "Mesoderm + ectoderm",
    "Endoderm + mesoderm + ectoderm"
  ),
  variable = c(
    "hv_none",
    "hv_meso_only",
    "hv_endo_only",
    "hv_ecto_only",
    "hv_endomeso",
    "hv_endoecto",
    "hv_mesoecto",
    "hv_mesoectoendo"
  ),
  n = c(
    sum(dt$hv_none, na.rm = TRUE),
    sum(dt$hv_meso_only, na.rm = TRUE),
    sum(dt$hv_endo_only, na.rm = TRUE),
    sum(dt$hv_ecto_only, na.rm = TRUE),
    sum(dt$hv_endomeso, na.rm = TRUE),
    sum(dt$hv_endoecto, na.rm = TRUE),
    sum(dt$hv_mesoecto, na.rm = TRUE),
    sum(dt$hv_mesoectoendo, na.rm = TRUE)
  )
)

hv_counts
# 
# 1:                    In no layer         hv_none 6724475
# 2:                  Mesoderm only    hv_meso_only      63
# 3:                  Endoderm only    hv_endo_only      18
# 4:                  Ectoderm only    hv_ecto_only     297
# 5:            Endoderm + mesoderm     hv_endomeso      39
# 6:            Endoderm + ectoderm     hv_endoecto      18
# 7:            Mesoderm + ectoderm     hv_mesoecto       3
# 8: Endoderm + mesoderm + ectoderm hv_mesoectoendo   60427

## =============================================================================
## Venn diagram: overlap of top-1% hvCpGs between germ layers
## A CpG is "hv in a layer" if its score is >= that layer's 99th percentile
## (top_endo / top_meso / top_ecto, defined above).
## NB. Unlike the hv_* categories above, there is NO condition on the other
## layers here (no "bottom 50%"), so e.g. "Endoderm only" in the Venn is larger
## than hv_endo_only.
## =============================================================================

## 1. One set of CpG IDs per germ layer (data.table treats NA scores as FALSE)
hv_sets <- list(
  Endoderm = dt[logBF_per_ds_endo >= top_endo, chr_pos],
  Mesoderm = dt[logBF_per_ds_meso >= top_meso, chr_pos],
  Ectoderm = dt[logBF_per_ds_ecto >= top_ecto, chr_pos])
lengths(hv_sets)   # ~1% of covered CpGs per layer

## 2. Venn diagram: count + % of the union in each region
venn_plot <- ggVennDiagram::ggVennDiagram(hv_sets, label = "both",
                                          label_alpha = 0) +   # no box behind labels
  scale_fill_gradient(low = "white", high = "steelblue") +   # darker = more CpGs
  theme(legend.position = "none")
venn_plot

## 3. Save
ggsave(here("B_MultiTissues/dataOut/figures/script05/vennTop1pcByLayer.pdf"),
       venn_plot, width = 5, height = 5, bg = "white")

## =============================================================================
## Test overlap between the top in each layer
## =============================================================================

if (!file.exists(here("B_MultiTissues/dataOut/figures/script05/tophvvsbottombylayer.pdf"))){
  
  ####################################################################
  ## 1. Pairwise scatter plots — shared fill scale + one common legend
  pairs <- list(
    c("logBF_per_ds_endo", "logBF_per_ds_meso", "Hypervariability score endoderm", "Hypervariability score mesoderm"),
    c("logBF_per_ds_endo", "logBF_per_ds_ecto", "Hypervariability score endoderm", "Hypervariability score ectoderm"),
    c("logBF_per_ds_meso", "logBF_per_ds_ecto", "Hypervariability score mesoderm", "Hypervariability score ectoderm")
  )
  if (!file.exists(here("gitignore/S05_scatter_summaries.RDS"))) {
    summarise_pair <- function(p) {
      x <- dt[[p[1]]]; y <- dt[[p[2]]]
      ok <- is.finite(x) & is.finite(y)
      x <- x[ok]; y <- y[ok]
      hb <- hexbin::hexbin(x, y, xbins = 120)
      ct <- cor.test(x, y, method = "spearman")
      list(hex   = data.frame(hexbin::hcell2xy(hb), count = hb@count),
           coef  = coef(lm(y ~ x)),              # replaces geom_smooth(method = "lm")
           rho   = unname(ct$estimate),
           p     = ct$p.value,
           n     = length(x),
           xlab  = p[3], ylab = p[4])
    }
    summaries <- lapply(pairs, summarise_pair)
    saveRDS(summaries, here("gitignore/S05_scatter_summaries.RDS"))
  }
  summaries <- readRDS(here("gitignore/S05_scatter_summaries.RDS"))
  
  lims <- c(1, max(unlist(lapply(summaries, \(s) s$count <- s$hex$count))))
  
  make_scatter <- function(s) {
    lab <- sprintf("Spearman rho = %.2f\n%s\nn = %s", s$rho,
                   if (s$p < 0.001) "p < 0.001" else sprintf("p = %.2g", s$p),
                   format(s$n, big.mark = ","))
    ggplot(s$hex, aes(x, y, fill = count)) +
      geom_hex(stat = "identity") +
      geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey50") +
      geom_abline(intercept = s$coef[1], slope = s$coef[2],
                  colour = "#DC3220", linewidth = 0.8) +
      annotate("label", x = -Inf, y = Inf, hjust = 0, vjust = 1,
               label = lab, size = 6, fill = "white", alpha = 0.7) +
      scale_fill_viridis_c(trans = "log10", name = "CpGs", limits = lims) +
      labs(x = s$xlab, y = s$ylab) +
      theme_minimal(base_size = 12)
  }
  
  sc <- lapply(summaries, make_scatter)
  legend <- cowplot::get_legend(sc[[1]] + theme(legend.position = "right"))
  sc <- lapply(sc, \(g) g + theme(legend.position = "none"))
  
  ## =============================================================================
  ## Do top-1% hvCpGs of one germ layer also rank high in the other layers?
  ## 3 x 3 grid of histograms:
  ##   rows    = CpGs in the top 1% of hvCpG score in ONE layer (Ecto, Endo, Meso)
  ##   columns = where THESE CpGs rank (score percentile) in each layer
  ## Diagonal panels are trivial (all in the top bin: that's how CpGs were picked).
  ## Off-diagonal panels are the test: if hypervariability were layer-specific they
  ## would be flat (10% per bin, dashed line); if it is shared, they pile up on the right.
  ## =============================================================================
  binWidth <- 10
  nBins    <- 100 / binWidth
  layers   <- c(ecto = "Ectoderm", endo = "Endoderm", meso = "Mesoderm")
  top_thr  <- c(ecto = top_ecto, endo = top_endo, meso = top_meso)   # 99th percentiles (defined above)
  
  ## 1. Percentile (0-100) of each CpG's hvCpG score within each layer
  pct <- function(x) 100 * frank(x, na.last = "keep", ties.method = "average") / sum(!is.na(x))
  dt[, `:=`(pct_ecto = pct(logBF_per_ds_ecto),
            pct_endo = pct(logBF_per_ds_endo),
            pct_meso = pct(logBF_per_ds_meso))]
  
  ## 2. For each selection layer (row): take its top-1% CpGs; for each layer (column):
  ##    % of these CpGs in each percentile bin of that layer's score
  histDT <- rbindlist(lapply(names(layers), function(sel) {
    top <- dt[get(paste0("logBF_per_ds_", sel)) >= top_thr[[sel]]]     # top 1% in `sel`
    rbindlist(lapply(names(layers), function(lay) {
      x   <- top[[paste0("pct_", lay)]]
      x   <- x[!is.na(x)]                                               # CpGs scored in `lay`
      idx <- pmin(floor(x / binWidth), nBins - 1) + 1                   # bin 1..10 (100 -> last)
      data.table(row  = sprintf("Top 1%% in %s\n(n = %s)", tolower(layers[[sel]]),
                                format(nrow(top), big.mark = ",")),
                 col  = sprintf("Percentile in %s", tolower(layers[[lay]])),
                 bin  = (seq_len(nBins) - 1) * binWidth,
                 pct  = 100 * tabulate(idx, nbins = nBins) / length(x),  # % of these CpGs
                 diag = sel == lay)                                      # trivial panel?
    }))
  }))
  ## Keep rows and columns in the same layer order (Ecto, Endo, Meso)
  histDT[, row := factor(row, levels = unique(row))]
  histDT[, col := factor(col, levels = unique(col))]
  
  ## Numbers for the text: % of each row's CpGs in the TOP decile of each layer
  print(dcast(histDT[bin == 100 - binWidth], row ~ col, value.var = "pct"), digits = 3)
  # row Percentile in ectoderm Percentile in endoderm Percentile in mesoderm
  # 1: Top 1% in ectoderm\n(n = 202,493)                  100.0                   82.5                   78.1
  # 2: Top 1% in endoderm\n(n = 202,493)                   90.5                  100.0                   92.3
  # 3: Top 1% in mesoderm\n(n = 202,493)                   89.0                   93.9                  100.0
  
  ## 3. Plot: grey = diagonal (selection layer, trivial), red = other layers
  p_top <- ggplot(histDT, aes(x = bin + binWidth / 2, y = pct, fill = diag)) +
    geom_col(width = binWidth * 0.95) +
    geom_hline(yintercept = 100 / nBins, linetype = "dashed", colour = "grey40") +  # 10% = no link
    geom_text(data = histDT[bin == 100 - binWidth],                                # label top bin
              aes(label = sprintf("%.0f%%", pct)), vjust = -0.3, size = 3.5) +
    facet_grid(row ~ col) +
    scale_fill_manual(values = c(`TRUE` = "grey70", `FALSE` = "firebrick")) +
    scale_x_continuous(breaks = seq(0, 100, by = 20)) +
    scale_y_continuous(labels = function(x) paste0(x, "%"),
                       expand = expansion(mult = c(0, 0.12))) +
    labs(x = "hvCpG score percentile (within layer)", y = "% of CpGs") +
    theme_minimal(base_size = 12) +
    theme(legend.position = "none", strip.text.y = element_text(angle = 0))
  p_top
  
  ######################
  ## Put figure together:
  top_row <- cowplot::plot_grid(
    cowplot::plot_grid(plotlist = sc,
                       labels = c("A", "B", "C"), nrow = 1),
    legend, nrow = 1, rel_widths = c(1, 0.12))
  
  bottom_row <- cowplot::plot_grid(
    plotlist = list(p_top), labels = c("D"),
    nrow = 1)
  
  ggsave(here("B_MultiTissues/dataOut/figures/script05/tophvvsbottombylayer.pdf"),
         cowplot::plot_grid(top_row, bottom_row, nrow = 2, rel_heights = c(1,2)),
         width = 12, height = 10, dpi = 300, bg = "white")
  
  #####***************************#####
  ## Save as Figure 3 in "Final" folder
  #####***************************#####
  file.copy(from = here("B_MultiTissues/dataOut/figures/script05/tophvvsbottombylayer.pdf"),
            to   = here("B_MultiTissues/dataOut/figures/final/Figure3_script05_tophvvsbottombylayer.pdf"),
            overwrite = TRUE)   # replace the copy if it already exists
}

################################################################################
## PART A — CpG lists per category (+ controls) for raw-methylation extraction ##
################################################################################
set.seed(1234)

## the six layer-restricted categories are small -> take ALL their CpGs
cat_cpgs <- list(
  meso_only = dt[hv_meso_only == TRUE, chr_pos],   # hv in Meso only
  endo_only = dt[hv_endo_only == TRUE, chr_pos],   # hv in Endo only
  ecto_only = dt[hv_ecto_only == TRUE, chr_pos],   # hv in Ecto only
  endomeso  = dt[hv_endomeso  == TRUE, chr_pos],   # hv in Endo + Meso (ingression branch)
  endoecto  = dt[hv_endoecto  == TRUE, chr_pos],   # hv in Endo + Ecto
  mesoecto  = dt[hv_mesoecto  == TRUE, chr_pos]    # hv in Meso + Ecto
)
## controls: 1000 random CpGs from each non-layer-specific class
cat_cpgs$control_none    <- sample(dt[hv_none == TRUE,        chr_pos], 1000)  # neg ctrl (low hv everywhere)
cat_cpgs$control_3layers <- sample(dt[hv_mesoectoendo == TRUE, chr_pos], 1000) # pos ctrl (systemic hv = MEs)

stopifnot(!any(duplicated(unlist(cat_cpgs))))                 # each CpG in one list only

## lookup table + the union to extract
cpg_category <- rbindlist(lapply(names(cat_cpgs),
                                 function(c) data.table(cpg_site = cat_cpgs[[c]], category = c)))

## Save candidates table
saveRDS(cpg_category, here("B_MultiTissues/dataOut/germLayerCandidates.RDS"))
writeLines(unique(cpg_category$cpg_site), here("B_MultiTissues/dataOut/CpG2extractS05.txt"))
message(sprintf("Wrote %d CpGs to extract", uniqueN(cpg_category$cpg_site)))
# Wrote 2438 CpGs to extract

## --- Extraction (run on pchuckle, then copy the .tsv back) --------------------
# In pchuckle (after git pull):
# source /share/apps/source_files/python/python-3.13.0a6.source
# cd /SAN/ghlab/epigen/Alice/hvCpG_project/code/2024_hvCpG/B_MultiTissues/03_exploreResults
# python3 S00_extractRawMethylationForTargetCpG.py \
#   --cpg_list /SAN/ghlab/epigen/Alice/hvCpG_project/code/2024_hvCpG/B_MultiTissues/dataOut/CpG2extractS05.txt \
#   --cpg_bed /SAN/ghlab/epigen/Alice/hvCpG_project/data/WGBS_human/AtlasLoyfer/wgbs_tools/references/hg38/CpG.bed.gz \
#   --beta_files "/SAN/ghlab/epigen/Alice/hvCpG_project/data/WGBS_human/AtlasLoyfer/betaFiles/GSM*.hg38.beta" \
#   --meta /SAN/ghlab/epigen/Alice/hvCpG_project/code/2024_hvCpG/B_MultiTissues/01_dataPrep/SupTab1_Loyfer2023_amended.csv \
#   --output /SAN/ghlab/epigen/Alice/hvCpG_project/code/2024_hvCpG/gitignore/CpG2extractS05.tsv --minCov 10
# send CpG2extractS05.tsv to local

## Second plot:
## Top 1% on the array, matching goDMC controls on the array:

## File made in B_MultiTissues/01_dataPrep/prepareControls_Julius_mytop1pc.R 
hvCpG_w_matched_control.1pc.df <- read.table(
  here(paste0("B_MultiTissues/01_dataPrep/cistrans_GoDMC_mytop1pchv_matched_control.txt")),
  header = T)

length(c(hvCpG_w_matched_control.1pc.df$hvCpG_name, hvCpG_w_matched_control.1pc.df$controlCpG_name))
# 360

writeLines(c(hvCpG_w_matched_control.1pc.df$hvCpG_name, hvCpG_w_matched_control.1pc.df$controlCpG_name),
           here("B_MultiTissues/dataOut/CpG2extractS05_180top1pc180controls.txt"))

## --- Extraction (run on pchuckle, then copy the .tsv back) --------------------
# NB: cpg_list and output arguments change for each call
# In pchuckle (after git pull):
# source /share/apps/source_files/python/python-3.13.0a6.source
# cd /SAN/ghlab/epigen/Alice/hvCpG_project/code/2024_hvCpG/B_MultiTissues/03_exploreResults
# python3 S00_extractRawMethylationForTargetCpG.py \
#   --cpg_list /SAN/ghlab/epigen/Alice/hvCpG_project/code/2024_hvCpG/B_MultiTissues/dataOut/CpG2extractS05_180top1pc180controls.txt \
#   --cpg_bed /SAN/ghlab/epigen/Alice/hvCpG_project/data/WGBS_human/AtlasLoyfer/wgbs_tools/references/hg38/CpG.bed.gz \
#   --beta_files "/SAN/ghlab/epigen/Alice/hvCpG_project/data/WGBS_human/AtlasLoyfer/betaFiles/GSM*.hg38.beta" \
#   --meta /SAN/ghlab/epigen/Alice/hvCpG_project/code/2024_hvCpG/B_MultiTissues/01_dataPrep/SupTab1_Loyfer2023_amended.csv \
#   --output /SAN/ghlab/epigen/Alice/hvCpG_project/code/2024_hvCpG/gitignore/CpG2extractS05_180top1pc180controls.tsv --minCov 10
# send CpG2extractS05_180top1pc180controls.tsv to local

## Finally, third plot:
## Top 1% genome-wide hvCpGs (same definition as the other figures): kept SEPARATE
## from cat_cpgs (they may overlap the layer categories, e.g. 10 endomeso CpGs).
tab3layers <- readRDS(here("gitignore/table3layers_coveredIn3dt.RDS"))
top1pc <- tab3layers[percentile_logBF_per_ds_allLayers >= 99, chr_pos]
writeLines(top1pc, here("B_MultiTissues/dataOut/CpG2extractS05_top1pc.txt"))
length(top1pc)   # 202,493

## Are the sex chromosomes over-represented among the top 1%? The atlas mixes male
## and female donors, so X-inactivation (women only) can make chrX CpGs look
## hypervariable. Compare each chromosome's share of the top 1% with its share of
## all scored CpGs (fold > 1 = over-represented), and test chrX vs autosomes.
chr_all <- sub("_.*", "", tab3layers$chr_pos)
chr_top <- sub("_.*", "", top1pc)
chrTab  <- merge(data.table(chr = names(table(chr_all)), n_all = as.vector(table(chr_all))),
                 data.table(chr = names(table(chr_top)), n_top = as.vector(table(chr_top))),
                 by = "chr", all.x = TRUE)
chrTab[is.na(n_top), n_top := 0L]
chrTab[, `:=`(pct_all = 100 * n_all / sum(n_all), pct_top = 100 * n_top / sum(n_top))]
chrTab[, fold := pct_top / pct_all]
print(chrTab[order(-fold)], digits = 3)

## chrX vs autosomes: proportion of scored CpGs that are in the top 1%
isX  <- chr_all == "chrX"; isA <- !chr_all %in% c("chrX", "chrY")
topX <- sum(chr_top == "chrX"); topA <- sum(!chr_top %in% c("chrX", "chrY"))
ftX  <- fisher.test(matrix(c(topX, sum(isX) - topX, topA, sum(isA) - topA), 2, byrow = TRUE))
message(sprintf(paste0("chrX: %s of %s top 1%% CpGs (%.1f%%) vs %.1f%% of all scored CpGs; ",
                       "%.2f%% of chrX CpGs vs %.2f%% of autosomal CpGs are in the top 1%% (OR = %.2f, P = %.2g)"),
                format(topX, big.mark = ","), format(length(top1pc), big.mark = ","),
                100 * topX / length(top1pc), 100 * mean(isX),
                100 * topX / sum(isX), 100 * topA / sum(isA), ftX$estimate, ftX$p.value))
rm(tab3layers, chr_all); invisible(gc())

## --- Extraction (run on pchuckle, then copy the .tsv back) --------------------
# In pchuckle (after git pull):
# source /share/apps/source_files/python/python-3.13.0a6.source
# cd /SAN/ghlab/epigen/Alice/hvCpG_project/code/2024_hvCpG/B_MultiTissues/03_exploreResults
# python3 S00_extractRawMethylationForTargetCpG.py \
#   --cpg_list /SAN/ghlab/epigen/Alice/hvCpG_project/code/2024_hvCpG/B_MultiTissues/dataOut/CpG2extractS05_top1pc.txt \
#   --cpg_bed /SAN/ghlab/epigen/Alice/hvCpG_project/data/WGBS_human/AtlasLoyfer/wgbs_tools/references/hg38/CpG.bed.gz \
#   --beta_files "/SAN/ghlab/epigen/Alice/hvCpG_project/data/WGBS_human/AtlasLoyfer/betaFiles/GSM*.hg38.beta" \
#   --meta /SAN/ghlab/epigen/Alice/hvCpG_project/code/2024_hvCpG/B_MultiTissues/01_dataPrep/SupTab1_Loyfer2023_amended.csv \
#   --output /SAN/ghlab/epigen/Alice/hvCpG_project/code/2024_hvCpG/gitignore/CpG2extractS05_top1pc.tsv --minCov 10
# send CpG2extractS05_top1pc.tsv to local

################################################################################
## PART B — load extracted methylation, tidy, keep multi-tissue patients       ##
################################################################################
meth <- fread(here("gitignore/CpG2extractS05.tsv"))

## Stop if the extracted file doesn't match the current candidate list
stopifnot(setequal(unique(meth$cpg_site), unique(cpg_category$cpg_site)))

meth <- unique(meth, by = c("cpg_site","patient_id","source_tissue_celltype"))  # drop replicate runs

loyfer <- fread(here("B_MultiTissues/01_dataPrep/SupTab1_Loyfer2023_amended.csv"))
loyfer[, source_tissue_celltype := paste0(`Source Tissue`, " - ", `Cell type`)]
meth <- merge(meth, unique(loyfer[, .(source_tissue_celltype, germ_layer = `Germ layer`)]),
              by = "source_tissue_celltype", all.x = TRUE)
cpg_category <- readRDS(here("B_MultiTissues/dataOut/germLayerCandidates.RDS"))  # the list actually extracted
meth <- merge(meth, cpg_category, by = "cpg_site", all.x = TRUE)

multi      <- meth[, uniqueN(source_tissue_celltype), by = patient_id][V1 > 1, patient_id]
meth_multi <- meth[patient_id %in% multi]                    # patients sampled in >1 tissue

## Multi-tissue patient accounting (how much concordance power?)

## 1. patients sampled in >1 tissue, and which germ layers they span
per_patient <- meth_multi[, .(
  n_tissues   = uniqueN(source_tissue_celltype),
  germ_layers = paste(sort(unique(germ_layer)), collapse = "+")
), by = patient_id]
message(sprintf("%d patients with >1 tissue", nrow(per_patient)))
# 32 patients with >1 tissue

print(per_patient[, .N, by = germ_layers][order(-N)])          # patients per layer combination
# germ_layers     N
# 1:        Endo    13
# 2:        Meso     9
# 3:        Ecto     6
# 4:   Endo+Meso     4

## 2. patients with >=2 tissues WITHIN one germ layer  -> powers same-layer r (r_endo/meso/ecto)
same_layer <- meth_multi[, .(n = uniqueN(source_tissue_celltype)),
                         by = .(patient_id, germ_layer)][n >= 2]
print(same_layer[, .(n_patients = uniqueN(patient_id)), by = germ_layer][order(germ_layer)])
# germ_layer n_patients
# 1:       Ecto          6
# 2:       Endo         15
# 3:       Meso          9

## 3. patients spanning TWO layers-> powers any cross-layer comparison, per pair
pair_n <- function(a, b)
  meth_multi[germ_layer %in% c(a, b), uniqueN(germ_layer), by = patient_id][V1 == 2, .N]
message(sprintf("Donors with both: Endo+Meso %d | Endo+Ecto %d | Meso+Ecto %d",
                pair_n("Endo","Meso"), pair_n("Endo","Ecto"), pair_n("Meso","Ecto")))
# Donors with both: Endo+Meso 4 | Endo+Ecto 0 | Meso+Ecto 0

################################################################################
## PART B2 — DNAm concordance between tissues WITHIN individuals               ##
##   For every pair of tissues of a donor: regress tissue-2 on tissue-1 values  ##
##   across CpGs (one lm line per tissue pair, coloured by donor).              ##
##   Values = deviation of the donor from the mean of the OTHER donors with     ##
##   the same tissue (leave-one-out): needs >= 2 donors per tissue, and the     ##
##   donor does not pull the mean towards itself.                               ##
##   Rows = germ-layer combination, columns = CpG set.                          ##
##   Written as a function: used for the categories AND for the top 1%.         ##
################################################################################

## Fisher z of r for one tissue pair (NA if too few CpGs or no variation)
pair_z <- function(x, y, min_cpg = 5) {
  ok <- complete.cases(x, y)
  if (sum(ok) < min_cpg || sd(x[ok]) == 0 || sd(y[ok]) == 0) return(NA_real_)
  atanh(pmax(pmin(cor(x[ok], y[ok]), 0.9999), -0.9999))
}
## Permutation test: statistic = mean Fisher z over tissue pairs;
## null = shuffle tissue-2 values across CpGs within each pair
perm_test <- function(d1, d2, grp, B) {
  idx  <- split(seq_along(d1), grp)
  stat <- function(y) mean(vapply(idx, \(i) pair_z(d1[i], y[i]), numeric(1)), na.rm = TRUE)
  obs  <- stat(d2)
  if (!is.finite(obs)) return(list(r = NA_real_, p = NA_real_))
  null <- replicate(B, { y <- d2; for (i in idx) y[i] <- y[i][sample.int(length(i))]; stat(y) })
  list(r = tanh(obs), p = (1 + sum(abs(null) >= abs(obs))) / (B + 1))
}

concordance_figure <- function(methX, set_labels, file, use_deviation = TRUE,
                               min_donors = 2, B = 2000, max_cpg_test = Inf, 
                               seed = 1234, redframe = TRUE) {
  set.seed(seed)
  
  ## 1. Donors with >= 2 tissues; tissues with >= min_donors donors
  multi  <- methX[, uniqueN(source_tissue_celltype), by = patient_id][V1 > 1, patient_id]
  ok_tis <- methX[, uniqueN(patient_id), by = source_tissue_celltype][
    V1 >= min_donors, source_tissue_celltype]
  
  ## 2. Leave-one-out deviation: donor value minus mean of the OTHER donors
  ##    (tsum / tn = sum / number of non-NA values per CpG x tissue, ALL donors)
  tstats <- methX[!is.na(methylation), .(tsum = sum(methylation), tn = .N),
                  by = .(cpg_site, source_tissue_celltype)]
  m <- methX[patient_id %in% multi & source_tissue_celltype %in% ok_tis &
               !is.na(germ_layer) & !is.na(category),
             .(cpg_site, patient_id, source_tissue_celltype, germ_layer, category, methylation)]
  m <- merge(m, tstats, by = c("cpg_site", "source_tissue_celltype"))
  m[, value := if (use_deviation)
    fifelse(tn > 1, methylation - (tsum - methylation) / (tn - 1), NA_real_)
    else methylation]
  
  ## 3. All tissue pairs within each donor, each pair once
  ##    (different layers: alphabetical layer first; same layer: alphabetical tissue first)
  tis   <- unique(m[, .(patient_id, source_tissue_celltype, germ_layer)])
  pairs <- tis[tis, on = "patient_id", allow.cartesian = TRUE, nomatch = NULL][
    germ_layer < i.germ_layer |
      (germ_layer == i.germ_layer & source_tissue_celltype < i.source_tissue_celltype),
    .(patient_id, tissue1 = source_tissue_celltype, tissue2 = i.source_tissue_celltype,
      layer_pair = paste(germ_layer, "vs", i.germ_layer))]
  pairs[, pair := sprintf("%s: %s vs %s", patient_id, tissue1, tissue2)]
  
  ## Row order: within-layer comparisons first (alphabetical), cross-layer at the bottom
  lp   <- unique(pairs$layer_pair)
  same <- sort(lp[sub(" vs .*", "", lp) == sub(".* vs ", "", lp)])   # e.g. "Endo vs Endo"
  pairs[, layer_pair := factor(layer_pair, levels = c(same, sort(setdiff(lp, same))))]
  
  print(pairs[, .(n_pairs = .N, n_donors = uniqueN(patient_id)), by = layer_pair])
  
  ## Row labels with a second line: number of tissue pairs and donors
  ## (relabel the factor here, so w, testDT and the plot all carry the new labels)
  cnt      <- pairs[, .(n_pairs = .N, n_donors = uniqueN(patient_id)), by = layer_pair]
  
  lab_rows <- setNames(sprintf("%s\n%d cell-type pairs in total\nfrom %d people",
                               cnt$layer_pair, cnt$n_pairs, cnt$n_donors),
                       as.character(cnt$layer_pair))
  
  pairs[, layer_pair := factor(lab_rows[as.character(layer_pair)],
                               levels = lab_rows[levels(layer_pair)])]   # keep row order
  
  ## 4. One row per tissue pair x CpG: value in tissue 1 (v1) and tissue 2 (v2)
  w <- merge(pairs, m[, .(patient_id, tissue1 = source_tissue_celltype, cpg_site, category, v1 = value)],
             by = c("patient_id", "tissue1"), allow.cartesian = TRUE)
  w <- merge(w, m[, .(patient_id, tissue2 = source_tissue_celltype, cpg_site, v2 = value)],
             by = c("patient_id", "tissue2", "cpg_site"))
  
  ## Column titles with the number of CpGs
  nCpG <- m[, .(n = uniqueN(cpg_site)), by = category]
  labs_n <- setNames(sprintf("%s\n(n = %s)", set_labels,
                             format(nCpG$n[match(names(set_labels), nCpG$category)], big.mark = ",")),
                     names(set_labels))
  w[, set := factor(labs_n[category], levels = labs_n)]
  
  ## 5. Permutation test per panel (on <= max_cpg_test random CpGs per set, for speed)
  wt <- w
  if (is.finite(max_cpg_test)) {
    keep <- w[, .(cpg_site = { u <- unique(cpg_site)
    if (length(u) > max_cpg_test) sample(u, max_cpg_test) else u }),
    by = set]
    wt <- w[keep, on = .(set, cpg_site)]
  }
  testDT <- wt[, perm_test(v1, v2, pair, B), by = .(layer_pair, set)]
  testDT[, p_adj := p.adjust(p, "BH")]
  testDT[, stars := fcase(p_adj < 0.001, "***", p_adj < 0.01, "**", p_adj < 0.05, "*", default = "")]
  testDT[, label := ifelse(stars != "", sprintf("r = %.2f%s", r, stars), "")]
  print(testDT[order(layer_pair, set)])
  
  ## 6. Plot: one lm line per tissue pair, coloured by donor; dashed = y = x;
  
  ## Axis range: symmetric, covering all deviations in both cell types
  lim <- if (use_deviation) c(-1, 1) * max(abs(c(w$v1, w$v2)), na.rm = TRUE) else c(0, 1)
  
  p <- ggplot(w, aes(v1, v2, group = pair, colour = factor(patient_id))) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey50") +
    geom_smooth(method = "lm", se = FALSE, linewidth = 0.5, na.rm = TRUE) +
    facet_grid(layer_pair ~ set) +
    geom_text(data = testDT[label != ""], aes(x = -Inf, y = Inf, label = label),
              hjust = -0.05, vjust = 1.3, size = 4, inherit.aes = FALSE) +
    ## Same symmetric range on both axes -> square panels (no blank margins),
    ## and y = x stays at 45 degrees
    coord_equal(xlim = lim, ylim = lim) +
    scale_x_continuous(breaks = c(-0.5, 0, 0.5)) +   # avoids "1.0-1.0" overlapping between panels
    scale_y_continuous(breaks = c(-0.5, 0, 0.5)) +
    theme_minimal(base_size = 12) +
    theme(legend.position = "none") +
    labs(x = if (use_deviation) "DNAm deviation from other donors, cell type 1" else "DNAm, cell type 1",
         y = if (use_deviation) "DNAm deviation from other donors, cell type 2" else "DNAm, cell type 2")
  
  ##    red frame = mean r > 0.5 and significant
  if (redframe){
    p <- p +  geom_rect(data = testDT[!is.na(r) & r > 0.5 & p_adj < 0.05],
                        aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf),
                        fill = NA, colour = "red", linewidth = 1, inherit.aes = FALSE)  
  }
  
  ggsave(file, p, width = 2.5 + 2.2 * uniqueN(w$set), 
         height = 1.2 + 2.2 * uniqueN(w$layer_pair),
         bg = "white")
  list(testDT = testDT, plot = p, pairs = pairs)
}

## ---- Figure 1: candidate categories (as before) --------------------------------
if (!file.exists(here("gitignore/S05_testDT.RDS"))){
  set_labels <- c(control_none    = "Not hv\n(control)",
                  ecto_only       = "Ectoderm\nonly",
                  endo_only       = "Endoderm\nonly",
                  meso_only       = "Mesoderm\nonly",
                  endoecto        = "Endoderm +\nectoderm",
                  endomeso        = "Endoderm +\nmesoderm",
                  mesoecto        = "Mesoderm +\nectoderm",
                  control_3layers = "All 3 layers\n(control)")
  
  res_cat <- concordance_figure(
    meth, set_labels,
    file = here("B_MultiTissues/dataOut/figures/script05/tissueConcordanceWithinDonors.pdf"))
  #      layer_pair n_pairs n_donors
  # 1: Meso vs Meso      83        9
  # 2: Ecto vs Ecto       5        5
  # 3: Endo vs Endo      23       13
  # 4: Endo vs Meso       4        3
  
  saveRDS(res_cat$testDT, here("gitignore/S05_testDT.RDS"))
}

# ---- Figure 2: 180 top-1% hvCpGs on the array vs their 180 matched controls -----
if (!file.exists(here("gitignore/S05_testDT_180top1pc180controls.RDS"))){
  meth_top <- fread(here("gitignore/CpG2extractS05_180top1pc180controls.tsv"))
  
  ## Right file? Every extracted CpG must be one of the 180 + 180
  hv_ids   <- hvCpG_w_matched_control.1pc.df$hvCpG_name
  ctrl_ids <- hvCpG_w_matched_control.1pc.df$controlCpG_name
  stopifnot(all(unique(meth_top$cpg_site) %in% c(hv_ids, ctrl_ids)))
  stopifnot(!any(hv_ids %in% ctrl_ids))        # a CpG can't be both hv and control
  
  meth_top <- unique(meth_top, by = c("cpg_site", "patient_id", "source_tissue_celltype"))
  meth_top <- merge(meth_top, unique(loyfer[, .(source_tissue_celltype, germ_layer = `Germ layer`)]),
                    by = "source_tissue_celltype", all.x = TRUE)
  
  ## Category: hvCpG or its matched control (decides the column)
  meth_top[, category := fifelse(cpg_site %in% hv_ids, "top1pc_hv", "matched_control")]
  meth_top[, .(n_cpg = uniqueN(cpg_site)), by = category]   # expect 180 each
  
  ## Column order = order of set_labels: controls left, hvCpGs right
  res_top <- concordance_figure(
    meth_top,
    c(matched_control = "Matched controls\n(GoDMC)",
      top1pc_hv       = "Top 1% hvCpGs\n(on the array)"),
    file = here("B_MultiTissues/dataOut/figures/script05/tissueConcordanceWithinDonors_180top1pc180controls.pdf"),
    redframe = FALSE)
  ## (no max_cpg_test needed: only 180 CpGs per column)
  
  #      layer_pair n_pairs n_donors
  # 1: Meso vs Meso      83        9
  # 2: Ecto vs Ecto       5        5
  # 3: Endo vs Endo      23       13
  # 4: Endo vs Meso       4        3
  
  saveRDS(res_top$testDT, here("gitignore/S05_testDT_180top1pc180controls.RDS"))
}

# ---- Figure 3: full top 1% genome-wide hvCpGs (1 column) ------------------------
# if (!file.exists(here("gitignore/S05_testDT_top1pc.RDS"))){
#   meth_top <- fread(here("gitignore/CpG2extractS05_top1pc.tsv"))
#   stopifnot(all(unique(meth_top$cpg_site) %in% top1pc))   # right file?
#   meth_top <- unique(meth_top, by = c("cpg_site", "patient_id", "source_tissue_celltype"))
#   meth_top <- merge(meth_top, unique(loyfer[, .(source_tissue_celltype, germ_layer = `Germ layer`)]),
#                     by = "source_tissue_celltype", all.x = TRUE)
#   meth_top[, category := "top1pc"]
#   
#   res_top <- concordance_figure(
#     meth_top, c(top1pc = "Top 1% hvCpGs\n(all layers)"),
#     file = here("B_MultiTissues/dataOut/figures/script05/tissueConcordanceWithinDonors_top1pc.pdf"),
#     max_cpg_test = 10000, redframe = FALSE)          # test on 10k random CpGs; lines use all ~200k
#   #      layer_pair n_pairs n_donors
#   # 1: Meso vs Meso      83        9
#   # 2: Ecto vs Ecto       5        5
#   # 3: Endo vs Endo      23       13
#   # 4: Endo vs Meso       4        3
#   saveRDS(res_top$testDT, here("gitignore/S05_testDT_top1pc.RDS"))
# }

################################################################################
## PART C — within-layer systemic concordance per CpG                          ##
##   For a germ layer: per patient with >=2 tissues of that layer, pick 2       ##
##   tissues at random; for each CpG correlate those 2 tissues ACROSS patients. ##
##   High |r| = the between-individual variation is shared across that layer's  ##
##   tissues (systemic within the layer) -> early, clonally-propagated signal.  ##
################################################################################
layer_concordance <- function(meth, layer, seed = 1234) {
  d <- meth[germ_layer == layer, .(cpg_site, patient_id, source_tissue_celltype, methylation)]
  pts <- d[, uniqueN(source_tissue_celltype), by = patient_id][V1 >= 2, patient_id]
  d <- d[patient_id %in% pts]
  if (!nrow(d)) return(data.table(cpg_site = character()))
  set.seed(seed)
  picks <- unique(d[, .(patient_id, source_tissue_celltype)])[
    , .(source_tissue_celltype = sample(unique(source_tissue_celltype), 2),
        slot = c("A","B")), by = patient_id]                 # 2 random tissues per patient
  d <- merge(d, picks, by = c("patient_id","source_tissue_celltype"))
  w <- dcast(d, cpg_site + patient_id ~ slot, value.var = "methylation", fun.aggregate = mean)
  w[, {
    ok <- is.finite(A) & is.finite(B); n <- sum(ok)
    r  <- if (n >= 3 && sd(A[ok]) > 0 && sd(B[ok]) > 0) abs(cor(A[ok], B[ok])) else NA_real_
    .(abs_r = r, n_patients = n)
  }, by = cpg_site]
}

conc <- Reduce(function(a,b) merge(a,b, by = "cpg_site", all = TRUE), list(
  layer_concordance(meth_multi, "Endo")[, .(cpg_site, r_endo = abs_r, n_endo = n_patients)],
  layer_concordance(meth_multi, "Meso")[, .(cpg_site, r_meso = abs_r, n_meso = n_patients)],
  layer_concordance(meth_multi, "Ecto")[, .(cpg_site, r_ecto = abs_r, n_ecto = n_patients)]))
conc <- merge(conc, cpg_category, by = "cpg_site", all.x = TRUE)

## own-layer and other-layer concordance per CpG (mean |r| over the relevant layers)
## NB. only test categories whose defining layer(s) are actually sampled:
##   single-layer: fully powered;  endomeso: weak (4 donors);
##   endoecto / mesoecto: NOT testable (0 donors span those layer pairs) -> excluded
own_layers <- list(meso_only = "meso", endo_only = "endo", ecto_only = "ecto",
                   endomeso = c("endo","meso"))

conc[, own := mapply(function(cat,re,rm,rc){
  L <- own_layers[[cat]]; if (is.null(L)) NA_real_ else mean(c(endo=re,meso=rm,ecto=rc)[L], na.rm=TRUE)
}, category, r_endo, r_meso, r_ecto)]

conc[, other := mapply(function(cat,re,rm,rc){
  L <- own_layers[[cat]]; if (is.null(L)) NA_real_
  else mean(c(endo=re,meso=rm,ecto=rc)[setdiff(c("endo","meso","ecto"),L)], na.rm=TRUE)
}, category, r_endo, r_meso, r_ecto)]

## controls have no single "own" layer -> use the mean over all three layers
conc[category %in% c("control_none","control_3layers"),
     own := rowMeans(.SD, na.rm=TRUE), .SDcols=c("r_endo","r_meso","r_ecto")]

################################################################################
## PART D — tests                                                              ##
##  (i)  own-layer concordance of a category  vs  background, in the same layers ##
##  (ii) within category: own-layer  vs  other-layer concordance (specificity)  ##
################################################################################
test_tab <- rbindlist(lapply(names(own_layers), function(cat){
  cols <- paste0("r_", own_layers[[cat]])
  o   <- conc[category == cat, own];            o   <- o[is.finite(o)]
  bg  <- conc[category == "control_none",    rowMeans(.SD, na.rm=TRUE), .SDcols=cols]; bg  <- bg[is.finite(bg)]
  pos <- conc[category == "control_3layers", rowMeans(.SD, na.rm=TRUE), .SDcols=cols]; pos <- pos[is.finite(pos)]
  pr  <- conc[category == cat, .(own, other)][is.finite(own) & is.finite(other)]
  data.table(
    category = cat, n = length(o), n_bg = length(bg), n_pos = length(pos),
    median_own = if (length(o))   median(o)   else NA_real_,
    median_bg  = if (length(bg))  median(bg)  else NA_real_,
    median_pos = if (length(pos)) median(pos) else NA_real_,
    ## (i) own-layer concordance higher than background? (often NA: bg undefined, see note)
    p_vs_bg  = if (length(o)>=3 && length(bg)>=3)  wilcox.test(o, bg,  alternative="greater")$p.value else NA_real_,
    ## (ii) is it LESS concordant than systemic MEs? (both sets vary -> always computable)
    p_vs_pos = if (length(o)>=3 && length(pos)>=3) wilcox.test(o, pos, alternative="less")$p.value   else NA_real_,
    ## (iii) SPECIFICITY: own-layer vs other-layer, paired within the same CpGs (no background needed)
    p_own_gt_other = if (nrow(pr)>=3) wilcox.test(pr$own, pr$other, paired=TRUE, alternative="greater")$p.value else NA_real_)
}))
test_tab[, `:=`(p_vs_bg = p.adjust(p_vs_bg,"BH"),
                p_vs_pos = p.adjust(p_vs_pos,"BH"),
                p_own_gt_other = p.adjust(p_own_gt_other,"BH"))]
print(test_tab)
# category     n  n_bg n_pos median_own median_bg median_pos      p_vs_bg      p_vs_pos p_own_gt_other
# <char> <int> <int> <int>      <num>     <num>      <num>        <num>         <num>          <num>
#   1: meso_only    63  1000  1000  0.6794972 0.2979691  0.9485039 2.172921e-18  7.966678e-26   9.909766e-08
# 2: endo_only    18  1000  1000  0.6697061 0.2070183  0.9392622 3.074399e-06  1.514189e-10   4.936981e-02
# 3: ecto_only   297   993  1000  0.3979044 0.3548939  0.9420270 5.088392e-03 1.697848e-103   5.473281e-06
# 4:  endomeso    39  1000  1000  0.9240920 0.2721148  0.9363245 6.592574e-26  4.133471e-02   1.841363e-0

## Is the restricted categories' LOWER concordance vs the systemic hv control 
## (~0.94) just an effect of testing FEWER CpGs?      
## For each category, we take the systemic control (control_3layers) in the SAME 
## layer(s), subsample it down to that category's n, and recompute the median 
## |r| (B times). If the systemic median stays ~0.94 at that small n and sits 
## ABOVE the category's observed median, the gap is real, not a sample-size   
## artefact (the median is unbiased by n).                                    

set.seed(1234); B <- 2000L
downsample_check <- rbindlist(lapply(names(own_layers), function(cat){
  cols <- paste0("r_", own_layers[[cat]])
  own  <- conc[category == cat, own]; own <- own[is.finite(own)]            # restricted-category values
  pos  <- conc[category == "control_3layers",
               rowMeans(.SD, na.rm = TRUE), .SDcols = cols]                 # systemic, SAME layer(s)
  pos  <- pos[is.finite(pos)]
  n_cat <- length(own)
  med_sys_n <- replicate(B, median(sample(pos, n_cat)))                    # systemic median at the SAME small n
  data.table(
    category = cat, n = n_cat,
    median_own           = median(own),            # observed restricted median
    median_systemic_full = median(pos),            # systemic at full n (~980)
    systemic_at_n        = mean(med_sys_n),         # systemic subsampled to n
    sys_lo = quantile(med_sys_n, .025), sys_hi = quantile(med_sys_n, .975),
    ## is the category still BELOW the systemic control at the same n?
    below_systemic = median(own) < quantile(med_sys_n, .025))
}))
print(downsample_check, digits = 3)

#     category     n median_own median_systemic_full systemic_at_n sys_lo sys_hi below_systemic
# <char> <int>      <num>                <num>         <num>  <num>  <num>         <lgcl>
# 1: meso_only    63      0.679                0.949         0.948  0.930  0.962           TRUE
# 2: endo_only    18      0.670                0.939         0.937  0.898  0.963           TRUE
# 3: ecto_only   297      0.398                0.942         0.942  0.933  0.951           TRUE
# 4:  endomeso    39      0.924                0.936         0.935  0.913  0.952          FALSE

# NB. For every category the median per-CpG donor count is identical between the 
# restricted set and the systemic control in the same layer(s)

################################################################################
## PART E — list germ-layer-specific candidates + annotate                     ##
##   Candidates = CpGs in the testable restricted categories. Concordance is    ##
##   carried over where it could be computed; annotation added where available. ##
################################################################################
suppressPackageStartupMessages({
  library(TxDb.Hsapiens.UCSC.hg38.knownGene); library(org.Hs.eg.db); library(GenomicFeatures)
})

cand_cats  <- c("meso_only","endo_only","ecto_only","endomeso")
candidates <- rbindlist(lapply(cand_cats, function(c)
  data.table(cpg_site = cat_cpgs[[c]], category = c)))
## carry over concordance (own / other / per-layer r) where it was computed
candidates <- merge(candidates,
                    conc[, .(cpg_site, r_endo, r_meso, r_ecto, own, other)],
                    by = "cpg_site", all.x = TRUE)

## ---- feature sets (built once) ----------------------------------------------
txdb      <- TxDb.Hsapiens.UCSC.hg38.knownGene
genes_gr  <- genes(txdb); genes_gr$symbol <- mapIds(org.Hs.eg.db, names(genes_gr), "SYMBOL", "ENTREZID")
tss_gr    <- promoters(genes_gr, upstream = 0, downstream = 1)
prom_gr   <- promoters(txdb, upstream = 2000, downstream = 200)
exon_gr   <- reduce(exons(txdb))
intron_gr <- reduce(unlist(intronsByTranscript(txdb)))
if (!exists("te_regions")) {                       # reuse the TE block's object if present
  library(AnnotationHub); ah <- AnnotationHub(); rmsk <- ah[["AH111333"]]
  te_regions <- rmsk[mcols(rmsk)$repClass %in% c("LINE","SINE","LTR","DNA","RC","Retroposon")]
}

## ---- annotate each candidate CpG --------------------------------------------
cpg_to_gr <- function(cpg) GRanges(sub("_.*", "", cpg),
                                   IRanges(as.integer(sub(".*_", "", cpg)), width = 1), cpg_site = cpg)
g <- cpg_to_gr(candidates$cpg_site)
candidates[, `:=`(chr = as.character(seqnames(g)), pos = start(g))]

## nearest gene + distance
nr <- distanceToNearest(g, genes_gr, ignore.strand = TRUE)
candidates[, `:=`(gene = NA_character_, dist_to_gene = NA_integer_)]
candidates[queryHits(nr), `:=`(gene = genes_gr$symbol[subjectHits(nr)],
                               dist_to_gene = mcols(nr)$distance)]
## distance to nearest TSS
nt <- distanceToNearest(g, tss_gr, ignore.strand = TRUE)
candidates[, dist_to_tss := NA_integer_]
candidates[queryHits(nt), dist_to_tss := mcols(nt)$distance]
## genomic feature: promoter > exon > intron > intergenic
candidates[, feature := "intergenic"]
candidates[overlapsAny(g, intron_gr, ignore.strand = TRUE), feature := "intron"]
candidates[overlapsAny(g, exon_gr,   ignore.strand = TRUE), feature := "exon"]
candidates[overlapsAny(g, prom_gr,   ignore.strand = TRUE), feature := "promoter"]
## transposable element overlap (first TE per CpG, deterministic)
te <- findOverlaps(g, te_regions, ignore.strand = TRUE); te <- te[!duplicated(queryHits(te))]
candidates[, `:=`(in_TE = FALSE, TE_class = NA_character_, TE_family = NA_character_)]
candidates[queryHits(te), `:=`(in_TE = TRUE,
                               TE_class  = as.character(mcols(te_regions)$repClass [subjectHits(te)]),
                               TE_family = as.character(mcols(te_regions)$repFamily[subjectHits(te)]))]

## optional concordance flag (own-layer |r| >= 0.5; adjust threshold as you like)
candidates[, concordant := !is.na(own) & own >= 0.5]

## ---- tidy + save ------------------------------------------------------------
setcolorder(candidates, c("category","cpg_site","chr","pos","gene","dist_to_gene",
                          "feature","dist_to_tss","in_TE","TE_class","TE_family",
                          "own","other","r_endo","r_meso","r_ecto","concordant"))
setorder(candidates, category, -own, na.last = TRUE)   # most concordant first within category

fwrite(candidates, here("B_MultiTissues/dataOut/S05_layerSpecific_candidates_annotated.csv"))
message(sprintf("Wrote %d candidate CpGs", nrow(candidates)))
## Wrote 417 candidate CpGs

print(candidates[, .(n = .N, n_concordant = sum(concordant),
                     n_in_TE = sum(in_TE)), by = category])
# category     n n_concordant n_in_TE
# 1: ecto_only   297          121     110
# 2: endo_only    18           11      13
# 3:  endomeso    39           39      24
# 4: meso_only    63           48      24

## quick peek at the strongest per category
print(candidates[concordant == TRUE, head(.SD, 5),
                 by = category, .SDcols = c("cpg_site","gene","feature","in_TE","own")])

################################################################################
## PART F — best candidates: concordant WITHIN own layer, discordant in others ##
##   Per CpG: own_r must be HIGH in ALL its own layer(s); oth_r must be LOW (or  ##
##   undefined = doesn't even vary) in the other layer(s). A Fisher-z test       ##
##   compares own vs the strongest competing other layer.                        ##
################################################################################
sel <- conc[category %in% names(own_layers)]

## per CpG: own_r = MIN concordance over own layers (all must be high);
##          oth_r = MAX concordance over other layers (even the best must be low)
sel <- sel[, {
  L  <- own_layers[[category]]; O <- setdiff(c("endo","meso","ecto"), L)
  rv <- c(endo = r_endo, meso = r_meso, ecto = r_ecto)
  nv <- c(endo = n_endo, meso = n_meso, ecto = n_ecto)
  own_r <- if (all(is.na(rv[L]))) NA_real_ else min(rv[L], na.rm = TRUE)
  own_n <- if (all(is.na(nv[L]))) NA_real_ else min(nv[L], na.rm = TRUE)
  i     <- if (all(is.na(rv[O]))) NA_integer_ else which.max(rv[O])
  oth_r <- if (is.na(i)) NA_real_ else rv[O][i]       # NA = CpG doesn't vary in any other layer
  oth_n <- if (is.na(i)) NA_real_ else nv[O][i]
  .(own_r, own_n, oth_r, oth_n)
}, by = .(cpg_site, category)]

## Fisher-z test: is own-layer correlation GREATER than the best other-layer one?
## (only computable when the other layer actually varies, i.e. oth_r is defined)
sel[, z := (atanh(pmin(own_r, .999)) - atanh(pmin(oth_r, .999))) /
      sqrt(1/(own_n - 3) + 1/(oth_n - 3))]
sel[own_n > 3 & oth_n > 3, p_spec := pnorm(z, lower.tail = FALSE)]
sel[, p_spec_adj := p.adjust(p_spec, "BH")]

## ---- selection --------------------------------------------------------------
HI <- 0.5   # min own-layer |r| to count as "concordant within the layer"   (tune)
LO <- 0.3   # max other-layer |r| to count as "discordant in the others"    (tune)
sel[, best := !is.na(own_r) & own_r >= HI &
      (is.na(oth_r) | oth_r <= LO)]          # high own AND (no variation | low) in others

print(sel[, .(n = .N, n_best = sum(best),
              n_sig = sum(!is.na(p_spec_adj) & p_spec_adj < 0.05)), by = category])
best_candidates <- sel[best == TRUE][order(category, -own_r)]
print(best_candidates[, .(cpg_site, category, own_r, oth_r, p_spec_adj)])

## merge the specificity result onto the annotated candidates and write the best ones
candidates <- merge(candidates,
                    sel[, .(cpg_site, own_r, oth_r, p_spec_adj, best)],
                    by = "cpg_site", all.x = TRUE)

final2send <- candidates[best == TRUE][order(category, -own_r)]

fwrite(final2send,
       here("B_MultiTissues/dataOut/S05_bestLayerSpecific_candidates_annotated.csv"))
