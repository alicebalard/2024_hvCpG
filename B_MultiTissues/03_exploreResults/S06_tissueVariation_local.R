###################################################
## Plot cell type variability for high hv scores ##
###################################################

#####################################################################
## Prepare
library(here)
## Load libraries
source(here("B_MultiTissues", "quiet_library.R"))
library(data.table)
library(ggplot2)

## Load functions
if (!exists("functionsLoaded")) {
  source(here("B_MultiTissues/03_exploreResults", "functions.R"))}

## Final table of results
table3layers_coveredIn3dt <- readRDS(here("gitignore/table3layers_coveredIn3dt.RDS"))
#####################################################################

length(table3layers_coveredIn3dt$chr_pos) # 20249285

## On pchuckle, calculate SD for all 20249285 CpGs accross their 3 samples or more,
## and its percentile within each cell type -- all done in python (S01)

## Write the list of all CpGs (one chr_pos per line, no header)
fwrite(list(table3layers_coveredIn3dt$chr_pos),
       here("gitignore/CpG_all_coveredIn3.txt"), col.names = FALSE)
## --> Send to pchuckle gitignore

#########################
## Candidates to check ##
#########################

## A. Select hv positions with top 1%, top 5%, top 10% scores
top1pcCpGs <- table3layers_coveredIn3dt$chr_pos[table3layers_coveredIn3dt$percentile_logBF_per_ds_allLayers >= 99]
top5pcCpGs <- table3layers_coveredIn3dt$chr_pos[table3layers_coveredIn3dt$percentile_logBF_per_ds_allLayers >= 95]
top10pcCpGs <- table3layers_coveredIn3dt$chr_pos[table3layers_coveredIn3dt$percentile_logBF_per_ds_allLayers >= 90]

rm(table3layers_coveredIn3dt)

## B. Load germ layer specific hypervariable sites from script 05
germLayerCandidates <- readRDS(here("B_MultiTissues/dataOut/germLayerCandidates.RDS"))
table(germLayerCandidates$category) 
# control_3layers    control_none       ecto_only       endo_only        endoecto 
# 1000            1000             297              18              18 
# endomeso       meso_only        mesoecto 
# 39              63               3 
## control_none: 1000 random CpGs from each non-layer-specific class (in bottom 50%)
## control_3layers: hv (in top 1%) in all 3 layers

## Run on pchuckle. S01 does:
##  - coverage < 10 -> NA
##  - every beta file is one sample (samples from the same person NOT merged)
##  - SD only if >= 3 samples have a value, otherwise NA
##  - drops cell types with < 3 samples (they would be all NA)
##  - SD -> percentile within each cell type, against ALL CpGs
##   (same as ecdf(x)(x) * 100; NA stays NA), rounded DOWN to a whole
##   number (0-100), so "pct >= 99" is exactly "SD in the top 1%"

# source /share/apps/source_files/python/python-3.13.0a6.source
# cd /SAN/ghlab/epigen/Alice/hvCpG_project/code/2024_hvCpG/B_MultiTissues/03_exploreResults
# python3 computeSDperCellType.py \
#   --cpg_list /SAN/ghlab/epigen/Alice/hvCpG_project/code/2024_hvCpG/gitignore/CpG_all_coveredIn3.txt \
#   --cpg_bed /SAN/ghlab/epigen/Alice/hvCpG_project/data/WGBS_human/AtlasLoyfer/wgbs_tools/references/hg38/CpG.bed.gz \
#   --beta_files "/SAN/ghlab/epigen/Alice/hvCpG_project/data/WGBS_human/AtlasLoyfer/betaFiles/GSM*.hg38.beta" \
#   --meta /SAN/ghlab/epigen/Alice/hvCpG_project/code/2024_hvCpG/B_MultiTissues/01_dataPrep/SupTab1_Loyfer2023_amended.csv \
#   --output /SAN/ghlab/epigen/Alice/hvCpG_project/code/2024_hvCpG/gitignore/pctSD_perCellType_allCpGs.tsv \
#   --minCov 10 --minSamples 3

## 3. Load the SD percentiles: one row per CpG (all ~20M), one column per cell type.
##    Values are whole numbers, so they load as integers (~3.7 GB for 20M x 46).
pctSD <- fread(here("gitignore/pctSD_perCellType_allCpGs.tsv"))
cellTypes <- setdiff(names(pctSD), "chr_pos")
length(cellTypes) # cell types with >= 3 samples (expect 46)

## Index the table by CpG, so any set of targets can be pulled out quickly
setkey(pctSD, chr_pos)

## Small helper function that pulls out the rows of pctSD for a given list of CpGs, 
## quickly and without copying the whole table, as a data.table (J() is short for data.table())
getTargets <- function(cpgs) pctSD[J(cpgs), nomatch = NULL]

################################################################################
## Histogram with 3 colours (top 1, 5, 10% hvCpGs):
## x = SD percentile (in bins), y = average number of cell types (out of 46)
## in which the CpGs have their SD in that bin

binWidth <- 10  # percentile bin size (e.g. 5 or 10)

## For a set of CpGs, take ALL (CpG x cell type) SD percentiles together and
## compute the **proportion** falling in each percentile bin -> a histogram that
## sums to 1 (100%) per set of CpGs.
## Column by column with tabulate(), so the big table is never copied in full.
## Percentile 100 (the maximum) goes into the last bin; NAs are ignored.
nBins <- 100 / binWidth
countPerBin <- function(cpgs) {
  m <- getTargets(cpgs)
  counts <- Reduce(`+`, lapply(cellTypes, function(ct) {
    binIndex <- pmin(m[[ct]] %/% binWidth, nBins - 1L) + 1L  # 0-9 -> 1, ..., 90-100 -> 10
    tabulate(binIndex, nbins = nBins)
  }))
  data.table(bin  = (seq_len(nBins) - 1) * binWidth,
             prop = counts / sum(counts))                     # proportion of all pairs
}

pctBinDT <- rbind(
  data.table(group = "Top 1%",  countPerBin(top1pcCpGs)),
  data.table(group = "Top 5%",  countPerBin(top5pcCpGs)),
  data.table(group = "Top 10%", countPerBin(top10pcCpGs)))
pctBinDT[, group := factor(group, levels = c("Top 1%", "Top 5%", "Top 10%"))]

## Expected for random CpGs: SD percentiles are spread evenly across bins,
## so each bin holds 1 / nBins of all (CpG x cell type) pairs (10% with bins of 10)
expectedRandomBin <- 1 / nBins

## Plot
plot <- ggplot(pctBinDT, aes(x = bin + binWidth / 2, y = prop, fill = group)) +
  geom_col(position = "dodge", width = binWidth * 0.9) +
  geom_hline(yintercept = expectedRandomBin, linetype = "dashed", colour = "grey40") +
  scale_x_continuous(breaks = seq(0, 100, by = binWidth)) +
  scale_y_continuous(labels = scales::percent) +              # 0.1 -> "10%"
  scale_fill_brewer(palette = "Pastel1") +
  labs(x = "SD percentile (within cell type)",
       y = "% of (CpG x cell type) pairs",
       fill = "hvCpG score") +
  theme_minimal() +
  theme(legend.position = "inside", 
        legend.position.inside = c(0.02, 0.98),  # x, y as fractions of the panel
        legend.justification = c(0, 1),           # anchor the legend by its top-left corner
        legend.background = element_rect(fill = "white", colour = NA))
plot

ggplot2::ggsave(
  filename = here::here("B_MultiTissues/dataOut/figures/script06/SDaccrossTissues.pdf"),
  plot = plot, width = 5, height = 5)

#####***************************#####
## Save as Figure 2 in "Final" folder
#####***************************#####
file.copy(from = here("B_MultiTissues/dataOut/figures/script06/SDaccrossTissues.pdf"),
          to   = here("B_MultiTissues/dataOut/figures/final/Figure2_script06_SDaccrossTissues.pdf"),
          overwrite = TRUE)   # replace the copy if it already exists

################################################################################
## Numbers for the Fig. 2 results text

## Share of (CpG x cell type) pairs in the top SD bin (90-100), and fold vs chance
topDT <- pctBinDT[bin == 100 - binWidth, .(group, pctTop = 100 * prop)]
topDT[, foldVsChance := pctTop / (100 * expectedRandomBin)]   # chance = 10%

## Highest share in any bin below the 60th percentile
lowDT <- pctBinDT[bin < 60, .(maxLow = 100 * max(prop)), by = group]

topDT
lowDT

## Fill in the text
g <- function(dt, grp, col) dt[group == grp][[col]]
cat(sprintf(paste0(
  "For top 1%% hvCpGs, %.0f%% of (CpG x cell type) SD values fell in the top %d%% of their ",
  "cell type, about %.0f times the %.0f%% expected by chance. This enrichment weakened as ",
  "the threshold was relaxed: %.0f%% for the top 5%% and %.0f%% for the top 10%%. ",
  "Each bin below the 60th percentile held at most %.1f%% of values.\n"),
  g(topDT, "Top 1%", "pctTop"), binWidth, g(topDT, "Top 1%", "foldVsChance"),
  100 * expectedRandomBin,
  g(topDT, "Top 5%", "pctTop"), g(topDT, "Top 10%", "pctTop"),
  max(lowDT$maxLow)))

#################################################
## Same plot, but for the germlayer candidates ##
#################################################

## One block per category, using the same countPerBin() as for Fig. 2
categories <- c("control_none", "ecto_only", "endo_only", "meso_only",
                "endoecto", "endomeso", "mesoecto", "control_3layers")

## Display names for the categories (edit the right-hand side as you like)
catLabels <- c(
  control_none    = "Not hypervariable anywhere",
  ecto_only       = "Ectoderm hv only",
  endo_only       = "Endoderm hv only",
  meso_only       = "Mesoderm hv only",
  endoecto        = "Endoderm + ectoderm hv",
  endomeso        = "Endoderm + mesoderm hv",
  mesoecto        = "Mesoderm + ectoderm hv",
  control_3layers = "All 3 germ layers hv")

glBinDT <- rbindlist(lapply(categories, function(cat) {
  cpgs <- germLayerCandidates[category == cat, cpg_site]
  nFound <- nrow(getTargets(cpgs))   # CpGs present in pctSD
  data.table(group = sprintf("%s\n(n = %d)", catLabels[[cat]], nFound), countPerBin(cpgs))
}))
glBinDT[, group := factor(group, levels = unique(group))]  # keep the order of `categories`

## Plot: one panel per category (8 groups side by side would be too crowded)
plotGL <- ggplot(glBinDT, aes(x = bin + binWidth / 2, y = prop, fill = group)) +
  geom_col(width = binWidth * 0.9) +
  geom_hline(yintercept = expectedRandomBin, linetype = "dashed", colour = "grey40") +
  facet_wrap(~ group, ncol = 4) +
  scale_x_continuous(breaks = seq(0, 100, by = 20)) +
  scale_fill_brewer(palette = "Pastel1") +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "SD percentile (within cell type)",
       y = "% of (CpG x cell type) pairs") +
  theme_minimal() +
  theme(legend.position = "none")   # the panel titles already name the groups
plotGL

ggplot2::ggsave(
  filename = here::here("B_MultiTissues/dataOut/figures/script06/SDaccrossTissues_germLayerCandidates.pdf"),
  plot = plotGL, width = 10, height = 5)

################################################################################
## Example CpG for a talk: hypervariable in ONE germ layer only
## Histogram of its SD percentile across cell types, split into
## (left) cell types of its own germ layer, (right) all other cell types
################################################################################
exampleCat   <- "meso_only"   # category to take the example from (e.g. "ecto_only")
exampleLayer <- "Meso"        # its germ layer, spelled as in the metadata ("Endo"/"Meso"/"Ecto")
layerNames   <- c(Endo = "Endoderm", Meso = "Mesoderm", Ecto = "Ectoderm")

## 1. Germ layer of each cell type (label built as in S01: "Source Tissue - Cell type")
meta <- fread(here("B_MultiTissues/01_dataPrep/SupTab1_Loyfer2023_amended.csv"))
meta[, cellType := paste(`Source Tissue`, `Cell type`, sep = " - ")]
ctLayer <- unique(meta[cellType %in% cellTypes, .(cellType, germLayer = `Germ layer`)])
stopifnot(!anyDuplicated(ctLayer$cellType))   # one germ layer per cell type
table(ctLayer$germLayer)                      # number of cell types per layer

## 2. SD percentiles of all CpGs in the category, one row per CpG x cell type
cand <- getTargets(germLayerCandidates[category == exampleCat, cpg_site])
candLong <- melt(cand, id.vars = "chr_pos", measure.vars = cellTypes,
                 variable.name = "cellType", value.name = "pctSD", na.rm = TRUE)
candLong[, cellType := as.character(cellType)]
candLong <- merge(candLong, ctLayer, by = "cellType")
candLong[, own := germLayer == exampleLayer]  # TRUE = cell type of its own layer

## 3. Pick the clearest example: largest gap between its mean SD percentile in
##    own-layer cell types and in the other cell types (needs >= 5 of each)
contrast <- candLong[, .(meanOwn   = mean(pctSD[own]),  nOwn   = sum(own),
                         meanOther = mean(pctSD[!own]), nOther = sum(!own)),
                     by = chr_pos][nOwn >= 5 & nOther >= 5]
contrast <- contrast[order(-(meanOwn - meanOther))]
head(contrast)   # check the top few
exampleCpG <- contrast$chr_pos[1]

## 4. Data for the plot: one row per cell type of the example CpG
ex <- candLong[chr_pos == exampleCpG]

## Panel labels with the number of cell types (= 100% of each panel)
ownLabel   <- sprintf("%s cell types (n = %d)", layerNames[exampleLayer], ex[own == TRUE, .N])
otherLabel <- sprintf("%s cell types (n = %d)",
                      paste(layerNames[setdiff(names(layerNames), exampleLayer)], collapse = " + "),
                      ex[own == FALSE, .N])
ex[, panel := factor(ifelse(own, ownLabel, otherLabel), levels = c(ownLabel, otherLabel))]

## Bin the SD percentiles (0-9 -> 0, ..., 90-100 -> 90; percentile 100 goes into the last bin)
ex[, bin := pmin(pctSD %/% binWidth, nBins - 1L) * binWidth]

## Count cell types per panel x bin, including empty bins (so every bar position exists)
histDT <- ex[CJ(panel = levels(panel), bin = (seq_len(nBins) - 1L) * binWidth),
             on = .(panel, bin), .N, by = .EACHI]
histDT[, panel := factor(panel, levels = c(ownLabel, otherLabel))]

## Percentage WITHIN each panel: divided by that panel's own number of cell types
histDT[, pct := 100 * N / sum(N), by = panel]
histDT[, label := ifelse(N > 0, sprintf("%.0f%%\n(%d)", pct, N), "")]  # "% (count)" on bars
histDT

## 5. Plot: bars = % of cell types in each SD percentile bin, separately per panel
p_ex <- ggplot(histDT, aes(x = bin + binWidth / 2, y = pct, fill = panel)) +
  geom_col(width = binWidth * 0.95) +
  geom_text(aes(label = label), vjust = -0.3, size = 3, lineheight = 0.9) +
  geom_hline(yintercept = 100 / nBins, linetype = "dashed", colour = "grey40") +  # 10% = even spread
  facet_wrap(~ panel) +
  scale_x_continuous(breaks = seq(0, 100, by = 20)) +
  scale_y_continuous(labels = function(x) paste0(x, "%"),
                     expand = expansion(mult = c(0, 0.15))) +   # room for the labels
  scale_fill_manual(values = c("firebrick", "grey60")) +
  labs(title = sprintf("%s: hypervariable in %s only", exampleCpG,
                       tolower(layerNames[exampleLayer])),
       x = "SD percentile (within cell type)", y = "% of cell types") +
  theme_minimal(base_size = 13) +
  theme(legend.position = "none")
p_ex

ggplot2::ggsave(
  filename = here::here(sprintf("B_MultiTissues/dataOut/figures/script06/exampleCpG_%s.pdf", exampleCat)),
  plot = p_ex, width = 9, height = 4.5)