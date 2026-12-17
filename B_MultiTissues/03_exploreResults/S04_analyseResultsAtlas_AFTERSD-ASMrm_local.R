#################################################
## Plot results of algorithm ran on atlas data ##
#################################################
## New run: SNPs MAF 1% excluded

#####################################################################
## QUICK CHECK, runs on its own (select down to "end of chrX check"; needs only
## the saved table gitignore/table3layers_coveredIn3dt.RDS, made further down):
## are the sex chromosomes over-represented among the top 1% hvCpGs? The atlas
## mixes male and female donors, so X-inactivation (women only) can make chrX
## CpGs look hypervariable. Compare each chromosome's share of the top 1% with
## its share of all scored CpGs (fold > 1 = over-represented), and test chrX vs
## autosomes.
library(here)
library(data.table)
local({
  tab3layers <- readRDS(here("gitignore/table3layers_coveredIn3dt.RDS"))
  chr_all <- sub("_.*", "", tab3layers$chr_pos)
  chr_top <- chr_all[which(tab3layers$percentile_logBF_per_ds_allLayers >= 99)]   # top 1% (202,493)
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
                  format(topX, big.mark = ","), format(length(chr_top), big.mark = ","),
                  100 * topX / length(chr_top), 100 * mean(isX),
                  100 * topX / sum(isX), 100 * topA / sum(isA), ftX$estimate, ftX$p.value))
  
  ## Fold enrichment of the top 1% per autosome vs gene density (genes per Mb)
  library(TxDb.Hsapiens.UCSC.hg38.knownGene)
  gn   <- GenomicFeatures::genes(TxDb.Hsapiens.UCSC.hg38.knownGene)
  gden <- data.table(chr = names(table(as.character(GenomicRanges::seqnames(gn)))),
                     n_genes = as.vector(table(as.character(GenomicRanges::seqnames(gn)))))
  gden[, len_Mb := GenomeInfoDb::seqlengths(TxDb.Hsapiens.UCSC.hg38.knownGene)[chr] / 1e6]
  d <- merge(chrTab[chr %in% paste0("chr", 1:22)], gden, by = "chr")
  d[, gene_density := n_genes / len_Mb]
  print(cor.test(d$fold, d$gene_density, method = "spearman"))
})
invisible(gc())

# chrX: 12,603 of 202,493 top 1% CpGs (6.2%) vs 3.0% of all scored CpGs; 2.10% of
# chrX CpGs vs 0.97% of autosomal CpGs are in the top 1% (OR = 2.20, P = 0)

# Spearman's rank correlation rho
# 
# data:  d$fold and d$gene_density
# S = 3134, p-value = 4.258e-05
# alternative hypothesis: true rho is not equal to 0
# sample estimates:
#        rho 
# -0.7696217 

## end of chrX check
#####################################################################

#####################################################################
## Prepare
library(here)
## Load libraries
source(here("B_MultiTissues", "quiet_library.R"))

## Load functions
if (!exists("functionsLoaded")) {
  source(here("B_MultiTissues/03_exploreResults", "functions.R"))}

## Add previous MEs including Maria's results
## Load the set of previously tested MEs & vmeQTL
if (!exists("previousSIVprepared")) {
  source(here("B_MultiTissues/03_exploreResults/prepPreviousSIV.R"))}
#####################################################################

variant <- "SNP_SDASMrm"
prep_dir <- here("gitignore/resultsAtlasPrepared", variant)
fr <- function(f) readRDS(file.path(prep_dir, f)) # short reader

## --> Jump top "checkpoint" if table3layers_coveredIn3 has been saved in gitignore
table3layers_coveredIn3_saved = TRUE

if (table3layers_coveredIn3_saved == FALSE){
  
  ## Load array results
  if (!exists("resArray")) {
    resArray <- readRDS(here("B_MultiTissues/dataOut/resArray_0_8p0_0_65p1.RDS"))
  }
  
  #######################
  ## Data in WGBS atlas:
  
  ## from the CS cluster: 
  ## /SAN/ghlab/epigen/Alice/hvCpG_project/data/WGBS_human/AtlasLoyfer/output_atlas_general/sample_metadata.tsv
  sample_groups <- read.table(
    here("B_MultiTissues/dataIn/sample_metadata.tsv"), 
    sep = "\t", header = T)
  
  sample_groups %>% group_by(dataset) %>% summarise(n = n()) %>% 
    ggplot(aes(x = n)) +
    geom_histogram(bins = 100, fill = "steelblue", color = "white") +
    theme_minimal(base_size = 14) +
    labs(
      title = "Distribution of number of samples per dataset",
      x = "Number of samples",
      y = "Count of datasets"
    ) +
    scale_x_continuous(breaks = seq(0, 10, by = 1))
  
  SupTab1_Loyfer2023 <- read.csv(here("B_MultiTissues/dataIn/SupTab1_Loyfer2023.csv"))
  SupTab1_Loyfer2023$group <- paste(SupTab1_Loyfer2023$Source.Tissue, SupTab1_Loyfer2023$Cell.type, sep = " - ")
  table(table(SupTab1_Loyfer2023$group)[table(SupTab1_Loyfer2023$group) >=3])
  # 3  4  5  6 10 
  # 33  9  2  1  1 
  
  ##################################
  ## Save all data in RDS objects ##
  ##################################
  
  subdirs <- list.files(file.path(here("B_MultiTissues/resultsDir_gitIgnored/Atlas"), variant))
  for (subdir in subdirs) {
    savePrepedAtlasFile(subdir, p0 = "0_8", p1 = "0_65", variant = variant)
  }
  # OK   02_rmMultSamples - 88 batches.
  # saved: /home/alice/Documents/Research/GIT/2024_hvCpG/gitignore/resultsAtlasPrepared/SNP_SDASMrm/fullres_0_8p0_0_65p1_02_rmMultSamples.rds                    %
  # OK   12_2_endo6gp - 86 batches.
  # saved: /home/alice/Documents/Research/GIT/2024_hvCpG/gitignore/resultsAtlasPrepared/SNP_SDASMrm/fullres_0_8p0_0_65p1_12_2_endo6gp.rds                        %
  # OK   12_endo - 85 batches.
  # saved: /home/alice/Documents/Research/GIT/2024_hvCpG/gitignore/resultsAtlasPrepared/SNP_SDASMrm/fullres_0_8p0_0_65p1_12_endo.rds                             %
  # OK   13_2_meso6gp - 90 batches.
  # saved: /home/alice/Documents/Research/GIT/2024_hvCpG/gitignore/resultsAtlasPrepared/SNP_SDASMrm/fullres_0_8p0_0_65p1_13_2_meso6gp.rds                        %
  # OK   13_meso - 86 batches.
  # saved: /home/alice/Documents/Research/GIT/2024_hvCpG/gitignore/resultsAtlasPrepared/SNP_SDASMrm/fullres_0_8p0_0_65p1_13_meso.rds                             %
  # OK   14_ecto - 92 batches.
  # saved: /home/alice/Documents/Research/GIT/2024_hvCpG/gitignore/resultsAtlasPrepared/SNP_SDASMrm/fullres_0_8p0_0_65p1_14_ecto.rds                             %
  # OK   atlas_general - 81 batches.
  # saved: /home/alice/Documents/Research/GIT/2024_hvCpG/gitignore/resultsAtlasPrepared/SNP_SDASMrm/fullres_0_8p0_0_65p1_atlas_general.rds                       %
  
  ###################
  ## rmMultSamples ## 
  ###################
  
  if (!file.exists(here(paste0("B_MultiTissues/dataOut/figures/script04/rmMultipleSamples.pdf")))){
    # Some individuals have multiple cells sampled. Does that affect our results? NOPE
    plotrmtest <- makeCompPlot(
      minplot = 100000, # plot all
      X = file.path(prep_dir, "fullres_0_8p0_0_65p1_atlas_general.rds"),
      Y = file.path(prep_dir, "fullres_0_8p0_0_65p1_02_rmMultSamples.rds"),
      whichX = "logBF_per_ds",
      whichY = "logBF_per_ds",
      title = "Effect of keeping only one cell type per individual (100k CPGs plotted)",
      xlab = "Hypervariability score calculated on WGBS atlas datasets",
      ylab = "Hypervariability score calculated on WGBS atlas datasets keeping 1 cell type/individual only")
    
    ggplot2::ggsave(
      filename = here::here(paste0("B_MultiTissues/dataOut/figures/script04/rmMultipleSamples.pdf")),
      plot = plotrmtest, width = 9, height = 9)
  }
  
  ################################################################################
  ## Load layer-specific analyses                                               ##
  ################################################################################
  
  endo <- fr("fullres_0_8p0_0_65p1_12_endo.rds")
  meso <- fr("fullres_0_8p0_0_65p1_13_meso.rds")
  ecto <- fr("fullres_0_8p0_0_65p1_14_ecto.rds")
  
  ################################
  ## Test: are 6 groups enough? ##
  ################################
  
  endo6gp <- fr("fullres_0_8p0_0_65p1_12_2_endo6gp.rds")
  meso6gp <- fr("fullres_0_8p0_0_65p1_13_2_meso6gp.rds")
  # ecto6gp is ecto
  
  if (!file.exists(here::here(
    "B_MultiTissues/dataOut/figures/script04/correlation_endomesoFullvsReduced6gp.pdf"))){
    
    ## Use data table to handle large data
    setDT(endo6gp)
    setDT(endo)
    
    x <- endo6gp[, .(name, logBF_per_ds_6gp = logBF_per_ds)]; setkey(x, name)
    y <- endo[, .(name, logBF_per_ds_endo = logBF_per_ds)]; setkey(y, name)
    
    m <- x[y, nomatch = 0]   # keeps matched names only
    mycor <- cor(m$logBF_per_ds_6gp, m$logBF_per_ds_endo, use = "complete.obs")
    set.seed(1234)
    p1 <- ggplot(m[sample(nrow(m), 100000),], aes(x = logBF_per_ds_6gp, y = logBF_per_ds_endo))+
      geom_point(pch = 21, alpha = 0.1) +
      geom_smooth(method = "lm") +
      theme_minimal(base_size = 14) +
      annotate("text", x = .2, y = .9, label = sprintf("Pearson correlation: r = %.2f\n", mycor)) +
      labs(title = "Hypervariability score in WGBS atlas endoderm cell types",
           subtitle = "(100k random CpG plotted)",
           x = "Hypervariability score calculated on a subset of cell types (N=6)",
           y = "Hypervariability score calculated on all cell types (N=21)")
    
    setDT(meso6gp)
    setDT(meso)
    
    x <- meso6gp[, .(name, logBF_per_ds_6gp = logBF_per_ds)]; setkey(x, name)
    y <- meso[, .(name, logBF_per_ds_meso = logBF_per_ds)]; setkey(y, name)
    
    m <- x[y, nomatch = 0]   # keeps matched names only
    mycor <- cor(m$logBF_per_ds_6gp, m$logBF_per_ds_meso, use = "complete.obs")
    
    p2 <- ggplot(m[sample(nrow(m), 100000),], aes(x = logBF_per_ds_6gp, y = logBF_per_ds_meso))+
      geom_point(pch = 21, alpha = 0.1) +
      geom_smooth(method = "lm") +
      theme_minimal(base_size = 14) +
      annotate("text", x = .2, y = .9, label = sprintf("Pearson correlation: r = %.2f\n", mycor)) +
      labs(title = "Hypervariability score in WGBS atlas mesoderm cell types",
           subtitle = "(100k random CpG plotted)",
           x = "Hypervariability score calculated on a subset of cell types (N=6)",
           y = "Hypervariability score calculated on all cell types (N=19)")
    
    ggplot2::ggsave(
      filename = here::here(paste0("B_MultiTissues/dataOut/figures/script04/correlation_endomesoFullvsReduced6gp.pdf")),
      plot = cowplot::plot_grid(p1, p2, labels = c("A", "B")), width = 17, height = 8)
    
    rm(x, y, m, mycor, p1, p2)
  }
  
  ######################################################################
  ## Compare algo ran on all datasets with mean                       ##
  ######################################################################
  
  endoGR <- GRanges(seqnames = endo$chr,
                    ranges = IRanges(start = endo$pos, end = endo$pos),
                    logBF_per_ds_endo = endo$logBF_per_ds)
  
  ectoGR <- GRanges(seqnames = ecto$chr,
                    ranges = IRanges(start = ecto$pos, end = ecto$pos),
                    logBF_per_ds_ecto = ecto$logBF_per_ds)
  
  mesoGR <- GRanges(seqnames = meso$chr,
                    ranges = IRanges(start = meso$pos, end = meso$pos),
                    logBF_per_ds_meso = meso$logBF_per_ds)
  
  Atlas_dt <- fr("fullres_0_8p0_0_65p1_atlas_general.rds")
  allLayersGR <- GRanges(seqnames = Atlas_dt$chr,
                         ranges = IRanges(start = Atlas_dt$pos, end = Atlas_dt$pos),
                         logBF_per_ds_allLayers = Atlas_dt$logBF_per_ds)
  
  endo6gpGR <- GRanges(seqnames = endo6gp$chr,
                       ranges = IRanges(start = endo6gp$pos, end = endo6gp$pos),
                       logBF_per_ds_endo6gp = endo6gp$logBF_per_ds)
  
  meso6gpGR <- GRanges(seqnames = meso6gp$chr,
                       ranges = IRanges(start = meso6gp$pos, end = meso6gp$pos),
                       logBF_per_ds_meso6gp = meso6gp$logBF_per_ds)
  
  ####################################################################
  ## Create a table with all CpG sites & score for each germ layer ##
  ###################################################################
  
  ## 1. Create union of all unique CpG positions
  table3layers <- union(union(union(union(allLayersGR, union(ectoGR, mesoGR)), endoGR), endo6gpGR), meso6gpGR)
  
  ## 2. Use findOverlaps to map logBF_per_ds values back
  # we want endoGR[i] -> table3layers[endoHits[[i]]] for each i, etc.
  
  endoHits <- findOverlaps(endoGR, table3layers, select = "first")
  ectoHits <- findOverlaps(ectoGR, table3layers, select = "first")
  mesoHits <- findOverlaps(mesoGR, table3layers, select = "first")
  allLayersHits <- findOverlaps(allLayersGR, table3layers, select = "first")
  endo6gpHits <- findOverlaps(endo6gpGR, table3layers, select = "first")
  meso6gpHits <- findOverlaps(meso6gpGR, table3layers, select = "first")
  
  # initialize columns with NA
  mcols(table3layers)$logBF_per_ds_endo <- NA_real_
  mcols(table3layers)$logBF_per_ds_ecto <- NA_real_
  mcols(table3layers)$logBF_per_ds_meso <- NA_real_
  mcols(table3layers)$logBF_per_ds_allLayers <- NA_real_
  mcols(table3layers)$logBF_per_ds_endo6gp <- NA_real_
  mcols(table3layers)$logBF_per_ds_meso6gp <- NA_real_
  
  # copy only the hits
  mcols(table3layers)$logBF_per_ds_endo[endoHits]   <- mcols(endoGR)$logBF_per_ds_endo
  mcols(table3layers)$logBF_per_ds_ecto[ectoHits]   <- mcols(ectoGR)$logBF_per_ds_ecto
  mcols(table3layers)$logBF_per_ds_meso[mesoHits]   <- mcols(mesoGR)$logBF_per_ds_meso
  mcols(table3layers)$logBF_per_ds_allLayers[allLayersHits]   <- mcols(allLayersGR)$logBF_per_ds_allLayers
  mcols(table3layers)$logBF_per_ds_endo6gp[endo6gpHits]   <- mcols(endo6gpGR)$logBF_per_ds_endo6gp
  mcols(table3layers)$logBF_per_ds_meso6gp[meso6gpHits]   <- mcols(meso6gpGR)$logBF_per_ds_meso6gp
  
  ## Add chr_pos column to identify positions
  table3layers$chr_pos <- paste0("chr", table3layers@seqnames,
                                 "_", table3layers@ranges@start)
  
  ################################################################################
  ### SAVED ###
  save(table3layers, file =
         here(paste0("gitignore/fulltable3layersPreMean_", format(Sys.Date(), "%d_%m_%y"), ".Rda")))
  
  # load(here("gitignore/fulltable3layersPreMean_30_11_26.Rda"))
  
  ################################################################################
  ## Arithmetic sum to stay in interpretable log-BF units
  m <- as.matrix(mcols(table3layers)[, c("logBF_per_ds_endo",
                                         "logBF_per_ds_ecto",
                                         "logBF_per_ds_meso")])
  
  table3layers$logBF_per_ds_mean3layers <- rowMeans(m, na.rm = FALSE)
  
  ### SAVED ###
  save(table3layers, file =
         here(paste0("gitignore/fulltable3layers_", format(Sys.Date(), "%d_%m_%y"), ".Rda")))
  
  load(here(paste0("gitignore/fulltable3layers_30_11_26.Rda")))
  length(table3layers$chr_pos) #23 171 385
  # length(table3layersOLD$chr_pos) #23 064 000 (previous version)
  
  ################################################################################
  ## Plot the difference between the mean between layers and the logBF per ds 
  ## calculated on all datasets together
  ################################################################################
  
  if (!file.exists(here("B_MultiTissues/dataOut/figures/script04/mean3layers_vs_all.png"))){
    df <- as.data.frame(table3layers)
    
    set.seed(1234)
    p <- ggplot(df[sample(nrow(df), 100000),],
                aes(x = logBF_per_ds_mean3layers, y = logBF_per_ds_allLayers)) +
      geom_point(pch = 21, alpha = 0.1) +
      geom_abline(slope = 1) +
      theme_minimal(base_size = 14) +
      labs(title = "Hypervariability score using either all layers jointly or separately",
           x = "Average of the three layers hypervariability score",
           y = "Hypervariability score calculated on all cell types",
           subtitle = "(100k random CpG plotted)")
    
    ggplot2::ggsave(
      filename = here::here("B_MultiTissues/dataOut/figures/script04/mean3layers_vs_all.png"),
      plot = p, width = 8, height = 8,
      dpi = 300, bg = "white")
    
    rm(df, p)
  }
  
  ## We select only the sites covered in the 3 germ layer analyses and will use logBF_per_ds
  m <- as.matrix(mcols(table3layers)[, c("logBF_per_ds_endo",
                                         "logBF_per_ds_ecto",
                                         "logBF_per_ds_meso")])
  
  table3layers$n_layers <- rowSums(!is.na(m))
  table(table3layers$n_layers)
  #      0        1        2        3 
  # 103743   857606  1960751 20249285 
  
  ## Select only rows covered in the 3 layers!
  table3layers_coveredIn3 <- table3layers[table3layers$n_layers %in% 3,]
  table(table3layers_coveredIn3$n_layers)
  ## 20.249.285
  
  # Fix chromosome names in geomMeanGR (1 -> chr1)
  if (sum(grepl("chr", seqlevels(table3layers_coveredIn3))) == 0){
    seqlevels(table3layers_coveredIn3) <- paste0("chr", seqlevels(table3layers_coveredIn3))
  }
  
  ### SAVED ###
  save(table3layers_coveredIn3, file =
         here(paste0("gitignore/table3layers_coveredIn3_", format(Sys.Date(), "%d_%m_%y"), ".Rda")))
}

################################################################################
################################## CHECKPOINT ##################################
################################################################################
load(here(paste0("gitignore/table3layers_coveredIn3_30_11_26.Rda")))

##################################
## Distribution of logBF_per_ds ##
##################################

if (!file.exists(here("B_MultiTissues/dataOut/figures/script04/DistributionProba.pdf"))){
  makeplotdist <- function(x = "logBF_per_ds_allLayers"){
    qa <- quantile(mcols(table3layers_coveredIn3)[[x]],
                   probs = c(0.5, 0.9, 0.95, 0.98, 0.99), na.rm = TRUE)
    
    qa_df <- data.frame(quantile = c("50th percentile", "90th percentile", 
                                     "95th percentile", "98th percentile", "99th percentile"),
                        value = as.numeric(qa))
    
    pdist <- ggplot(data.frame(table3layers_coveredIn3), aes(x = .data[[x]])) +
      geom_histogram(bins = 60, fill = "grey80", colour = "white") +
      geom_vline(data = qa_df, aes(xintercept = value, colour = quantile),
                 linetype = "dashed",linewidth = 0.8) +
      geom_text(data = qa_df, aes(
        x = value, y = Inf, label = paste0(quantile, " = ",format(round(value, 3), nsmall = 3)),
        colour = quantile), angle = 90, vjust = 1.2, hjust = 1.1, show.legend = FALSE) +
      labs(x = "Atlas score", y = "Number of CpGs", title = "Distribution of atlas scores",
           subtitle = x) +
      theme_bw() + theme(legend.position = "none")
    
    return(pdist)
  }
  
  ggsave(here("B_MultiTissues/dataOut/figures/script04/DistributionProba.pdf"),
         plot = cowplot::plot_grid(
           makeplotdist(x = "logBF_per_ds_allLayers"), 
           makeplotdist(x = "logBF_per_ds_meso"),
           makeplotdist(x = "logBF_per_ds_endo"),
           makeplotdist(x = "logBF_per_ds_ecto"),
           nrow = 2, labels = c("A", "B", "C", "D")),
         width = 12, height = 6, dpi = 300, bg = "white")
}

################################################
## Get the top 99% quantile for logBF_per_ds ##
################################################

top99q <- quantile(table3layers_coveredIn3$logBF_per_ds_allLayers, probs = 0.99, na.rm = FALSE)
top99q_CpGs <- table3layers_coveredIn3[table3layers_coveredIn3$logBF_per_ds_allLayers >= top99q, ]$chr_pos

message(paste0("Total CpG sites: ", length(table3layers_coveredIn3)))
message(paste0("Total top99q CpG sites: ", length(top99q_CpGs), " (",
               round(length(top99q_CpGs)/length(table3layers_coveredIn3)*100,2), "% of total)"))
# Total CpG sites: 20249285
# Total top99q CpG sites: 202493(1% of total)

## What is the top 1% in the 3 layers (overlap)?
top99q_endo <- quantile(table3layers_coveredIn3$logBF_per_ds_endo, probs = 0.99, na.rm = FALSE)
top99q_ecto <- quantile(table3layers_coveredIn3$logBF_per_ds_ecto, probs = 0.99, na.rm = FALSE)
top99q_meso <- quantile(table3layers_coveredIn3$logBF_per_ds_meso, probs = 0.99, na.rm = FALSE)

top99q_in3layersoverlap_CpGs <- table3layers_coveredIn3[
  table3layers_coveredIn3$logBF_per_ds_endo >= top99q_endo &
    table3layers_coveredIn3$logBF_per_ds_ecto >= top99q_ecto &
    table3layers_coveredIn3$logBF_per_ds_meso >= top99q_meso, ]$chr_pos

message(paste0("Total top99q in3layersoverlap CpG sites: ", length(top99q_in3layersoverlap_CpGs), " (",
               round(length(top99q_in3layersoverlap_CpGs)/length(table3layers_coveredIn3)*100,2), "% of total)"))
# Total top99q in3layersoverlap CpG sites:  60427 (0.3% of total)
length(intersect(top99q_in3layersoverlap_CpGs, top99q_CpGs)) # 60427

if (!file.exists(here(paste0("gitignore/top99q_CpGs_", variant, ".RDS")))){
  saveRDS(top99q_CpGs, here(paste0("gitignore/top99q_CpGs_", variant, ".RDS")))  
}

if (!file.exists(here(paste0("gitignore/top99q_in3layersoverlap_CpGs_", variant, ".RDS")))){
  saveRDS(top99q_in3layersoverlap_CpGs, here(paste0("gitignore/top99q_in3layersoverlap_CpGs_", variant, ".RDS")))  
}

## To use for testFetalSIV_ingp5.R

##################################
## Make GR object as data.table ##
##################################

table3layers_coveredIn3dt <- as.data.table(table3layers_coveredIn3)
names(table3layers_coveredIn3dt)[names(table3layers_coveredIn3dt) %in% "seqnames"] <- "chr"
names(table3layers_coveredIn3dt)[names(table3layers_coveredIn3dt) %in% "start"] <- "pos"

# Compute cumulative position offsets for Manhattan plot
setorder(table3layers_coveredIn3dt, chr, pos)

offsets <- table3layers_coveredIn3dt[, .(max_pos = max(pos, na.rm = TRUE)), by = chr]
offsets[, cum_offset := c(0, head(cumsum(as.numeric(max_pos)), -1))]

table3layers_coveredIn3dt <- merge(table3layers_coveredIn3dt,
                                   offsets[, .(chr, cum_offset)], 
                                   by = "chr", all.x = TRUE, sort = FALSE)

## Mark group membership in dt
table3layers_coveredIn3dt[, group := NA_character_]
table3layers_coveredIn3dt[chr_pos %in% DerakhshanhvCpGs_hg38, group := "hvCpG_Derakhshan"]
table3layers_coveredIn3dt[chr_pos %in% mQTLcontrols_hg38, group := "mQTLcontrols"]

# Convert to integer/numeric if not already
table3layers_coveredIn3dt[, cum_offset := as.numeric(cum_offset)]
table3layers_coveredIn3dt[, pos2 := pos + cum_offset]

## Add percentile for logBF
table3layers_coveredIn3dt$percentile_logBF_per_ds_allLayers <- ecdf(
  table3layers_coveredIn3dt$logBF_per_ds_allLayers)(table3layers_coveredIn3dt$logBF_per_ds_allLayers)*100

############################################################################
## Overlap of our top 1% / top 10% hvCpGs on the 450K and EPIC arrays with ##
## Derakhshan et al. 2022 hvCpGs                                           ##
############################################################################
## All 4,143 hvCpGs of their Supplementary Table 5 (NB: DerakhshanhvCpGs_hg38
## above holds only the 3,644 hvCpGs that have an mQTL-matched control)
Derakhshan4143_hg38 <- na.omit(dico$chrpos_hg38[match(read.csv(here(
  "B_MultiTissues/01_dataPrep/prepDatasetsMaria_LSHTMserver/Derakhshan2022_ST5_hvCpG.txt"))$CpG, dico$CpG)])
arrayCpGs <- list("450K" = dico$chrpos_hg38[dico$array %in% c("450k", "450k and EPIC")],
                  "EPIC" = dico$chrpos_hg38[dico$array %in% c("EPIC", "450k and EPIC")])

overlapDerakhshan <- rbindlist(lapply(names(arrayCpGs), function(arr) {
  onArray <- table3layers_coveredIn3dt[chr_pos %in% arrayCpGs[[arr]]]   # our scored CpGs on this array
  hvD     <- intersect(Derakhshan4143_hg38, onArray$chr_pos)            # their hvCpGs that we scored
  rbindlist(lapply(c(top1pc = 99, top10pc = 90), function(thr) {
    top <- onArray[percentile_logBF_per_ds_allLayers >= thr, chr_pos]   # same definition as S05
    ov  <- length(intersect(top, hvD))
    data.table(array = arr, n_scored_on_array = nrow(onArray), n_our_top = length(top),
               n_Derakhshan_scored = length(hvD), n_overlap = ov,
               pct_of_our_top = round(100 * ov / length(top), 1),
               pct_of_Derakhshan = round(100 * ov / length(hvD), 1),
               fold_vs_random = round(ov / (length(top) * length(hvD) / nrow(onArray)), 1))
  }), idcol = "top")
}))
print(overlapDerakhshan)
#        top  array n_scored_on_array n_our_top n_Derakhshan_scored n_overlap pct_of_our_top pct_of_Derakhshan fold_vs_random
# 1:  top1pc   450K            320396      1244                1862       106            8.5               5.7           14.7
# 2: top10pc   450K            320396     28115                1862      1265            4.5              67.9            7.7
# 3:  top1pc   EPIC            629168      1976                1756        95            4.8               5.4           17.2
# 4: top10pc   EPIC            629168     58947                1756      1186            2.0              67.5            7.2

#########################################
## Save main object for other scripts: ##
#########################################
if (!file.exists(here(paste0("gitignore/table3layers_coveredIn3dt.RDS")))){
  saveRDS(table3layers_coveredIn3dt, here(paste0("gitignore/table3layers_coveredIn3dt.RDS")))  
}
## sent from local to pchuckle
## sanput ~/Documents/Research/GIT/2024_hvCpG/gitignore/table3layers_coveredIn3dt.RDS /SAN/ghlab/epigen/Alice/hvCpG_project/code/2024_hvCpG/gitignore/.

table3layers_coveredIn3dt <- readRDS("~/Documents/Research/GIT/2024_hvCpG/gitignore/table3layers_coveredIn3dt.RDS")

#################################################
## Figure "Compare with Derakhshan's results"  ##
#################################################

if (!file.exists(here("B_MultiTissues/dataOut/figures/script04/CompareWithResultsDerakhshan.png"))){
  
  ## Load array results
  if (!exists("resArray")) {
    resArray <- readRDS(here("B_MultiTissues/dataOut/resArray_0_8p0_0_65p1.RDS"))
  }
  
  if (!exists("resArray3ind")) {
    resArray3ind <- readRDS(here("B_MultiTissues/dataOut/resArray3ind_0_8p0_0_65p1.RDS"))
  }
  
  ###################################################################
  ## Calculate proba hvCpG minus matching control: is it always +? ##
  data <- read.table(
    here("B_MultiTissues/01_dataPrep/prepDatasetsMaria_LSHTMserver/cistrans_GoDMC_hvCpG_matched_control.txt"), header = T)
  
  x = dico$chrpos_hg38[match(data$hvCpG_name, dico$CpG)]
  y = dico$chrpos_hg38[match(data$controlCpG_name, dico$CpG)]
  
  # Build mapping from hvCpG -> control
  pairs <- data.frame(
    hvCpG = x,
    control = y,
    stringsAsFactors = FALSE
  )
  
  # How many of both are recovered?
  nrow(is.na(pairs))
  # 3644
  
  # Merge hvCpG logBF_per_ds
  res <- table3layers_coveredIn3dt[!is.na(group)]
  
  message("We shift the score so it starts at zero")
  res[["logBF_per_ds"]] <- res[["logBF_per_ds_allLayers"]] + abs(min(res[["logBF_per_ds_allLayers"]]))
  
  hv_logBF_per_ds <- res[, c("chr_pos", "logBF_per_ds")]
  colnames(hv_logBF_per_ds) <- c("hvCpG", "logBF_per_ds_hvCpG")
  
  # Merge control logBF_per_ds
  ctrl_logBF_per_ds <- res[, c("chr_pos", "logBF_per_ds")]
  colnames(ctrl_logBF_per_ds) <- c("control", "logBF_per_ds_control")
  
  # Join everything
  merged <- pairs %>%
    left_join(hv_logBF_per_ds, by = "hvCpG") %>%
    left_join(ctrl_logBF_per_ds, by = "control") %>%
    mutate(difflogBF_per_ds=logBF_per_ds_hvCpG-logBF_per_ds_control)
  
  merged <- merged %>%
    mutate(chr = str_extract(hvCpG, "^chr[0-9XYM]+"))%>%
    filter(!is.na(difflogBF_per_ds))
  
  # DifferenceOfProbabilityForhvCpG-matching_controlInAtlas
  pdiffhv_controls <- ggplot(merged, aes(x="", y=difflogBF_per_ds))+
    geom_jitter(data=merged[merged$difflogBF_per_ds>=0,], col="black", alpha=.5)+
    geom_jitter(data=merged[merged$difflogBF_per_ds<0,], fill="yellow",col="black",pch=21, alpha=.5)+
    geom_violin(width=.5, fill = "grey", alpha=.8) +
    geom_boxplot(width=0.1, color="black", fill = "grey", alpha=0.8) +
    theme_minimal(base_size = 16)+
    theme(axis.title.x = element_blank(), axis.text.x = element_blank())+
    ggtitle("Difference of score between Derakhshan\nhvCpGs and matching controls")+
    ylab("Difference of hypervariability score shifted to start at zero")
  
  plotManhattan_Derakh <- plotManhattanFromdt(
    table3layers_coveredIn3dt[!chr %in% c("M", "Y"),], plotDerakhshan = TRUE, centro = centro) +
    ggtitle("Hypervariability score along the genome") +
    ylab("Hypervariability score")
  om
  compPlotArrayAtlas <- makeCompPlot(
    X = resArray,
    Y = file.path(prep_dir, "fullres_0_8p0_0_65p1_atlas_general.rds"),
    whichX = "logBF_per_ds", whichY = "logBF_per_ds",
    title = "Derakhshan datasets vs Loyfer datasets",
    xlab = "Hypervariability score (Derakhshan datasets)",
    ylab = "Hypervariability score (Loyfer datasets)",
    minplot = 1e5)
  
  compPlotArrayAtlasRED <- makeCompPlot(
    X = resArray3ind,
    Y = file.path(prep_dir, "fullres_0_8p0_0_65p1_atlas_general.rds"),
    whichX = "logBF_per_ds", whichY = "logBF_per_ds",
    title = "Reduced Derakhshan datasets vs Loyfer datasets",
    xlab = "Hypervariability score (Derakhshan datasets reduced to 3 ind/ds)",
    ylab = "Hypervariability score (Loyfer datasets)",
    minplot = 1e5)
  
  row2 <- cowplot::plot_grid(pdiffhv_controls, compPlotArrayAtlas, compPlotArrayAtlasRED, 
                             labels = c("B", "C","D"), ncol = 3)
  
  ggsave(here("B_MultiTissues/dataOut/figures/script04/CompareWithResultsDerakhshan.png"),
         plot = cowplot::plot_grid(plotManhattan_Derakh, row2,
                                   nrow = 2, rel_heights = c(1,1.5), labels = c("A", "")),
         width = 20, height = 12, dpi = 300, bg = "white")
}

###############################################################################
## Figure : MappingVariability                                               ##
###############################################################################

####################################
## Plot Manhattan of logBF_per_ds ##

if (!file.exists(here(paste0("gitignore/plotManhattan_noDerakh_", variant, ".RDS")))){
  plotManhattan_noDerakh <- plotManhattanFromdt(
    table3layers_coveredIn3dt, plotDerakhshan = FALSE, centro = centro) 
  saveRDS(plotManhattan_noDerakh, here(paste0("gitignore/plotManhattan_noDerakh_", variant, ".RDS")))
}

##########################################
## What are the gaps in Manhattan plot? ##
# Compute the gap between consecutive CpGs on the same chromosome
table3layers_coveredIn3dt[, gap := pos - data.table::shift(pos), by = chr]

# Identify large gaps (>= 500k bp)
gaps_dt <- table3layers_coveredIn3dt[gap >= 500000, .(
  chr,
  gap_start = data.table::shift(pos),
  gap_end = pos,
  gap_size = gap
)]

# Drop first NA (since shift introduces one per chromosome)
gaps_dt[!is.na(gap_size)]

# chr gap_start   gap_end gap_size
# <fctr>     <int>     <int>    <int>
# 1:      1        NA 124793275  2292432
# 2:      1 124793275 143184605 18000029
# 3:      2 143184605  91406100  1003595
# 4:      5  91406100  49592147  2283407
# 5:      9  49592147  60518620 15041410
# 6:     14  60518620  18223731  2127270
# 7:     16  18223731  46380693  8100344
# 8:     19  46380693  27240939  2332752
# 9:     21  27240939   6070102   677715
# 10:     21   6070102  12966132  2151768
# 11:     22  12966132  15158090  2253761
# 12:      X  15158090  60274012   786392
# 13:      X  60274012  61918466   981691
# 14:      Y  61918466   5043719   914090
# 15:      Y   5043719   5765474   721626
# 16:      Y   5765474   6533721   768247
# 17:      Y   6533721   7395909   860254
# 18:      Y   7395909   8138220   742288
# 19:      Y   8138220  10087019  1948799
# 20:      Y  10087019  13725309  1975980
# 21:      Y  13725309  17064135  3338784
# 22:      Y  17064135  26436653  9337728
# 23:      Y  26436653  56677947 30022457

####################################
## Mitochondrial DNAm variability ##
####################################
# https://bmcgenomics.biomedcentral.com/articles/10.1186/s12864-023-09541-9?utm_source=chatgpt.com
## Near absence of 5mC, so expected

ggplot() +
  geom_point(data = table3layers_coveredIn3dt[table3layers_coveredIn3dt$chr == "M",], 
             aes(x = pos2, y = logBF_per_ds_allLayers),
             color = "black", size = 1, alpha = .5)+
  theme_classic() + theme(legend.position = "none") +
  labs(x = "Chromosome", y = "Hypervariability score")+
  theme_minimal(base_size = 14)

###################################
## Y chromosome DNAm variability ##
###################################
ggplot() +
  geom_point(data = table3layers_coveredIn3dt[table3layers_coveredIn3dt$chr == "Y",], 
             aes(x = pos2, y = logBF_per_ds_allLayers),
             color = "black", size = 1, alpha = .5)+
  theme_classic() + theme(legend.position = "none") +
  labs(x = "Chromosome", y = "Hypervariability score")+
  theme_minimal(base_size = 14)

# logBF_per_ds in 3 regions

#######################################################
## Test enrichment of features for high logBF_per_ds ##
#######################################################

if (!file.exists(here(paste0("gitignore/pfeatures_", variant, ".RDS")))){
  
  # Create GRanges
  gr_cpg <- GRanges(
    seqnames = table3layers_coveredIn3dt$chr,
    ranges = IRanges(start = table3layers_coveredIn3dt$pos, end = table3layers_coveredIn3dt$pos),
    logBF_per_ds = table3layers_coveredIn3dt$logBF_per_ds_allLayers
  )
  length(gr_cpg) # 20.249.285 CpGs
  
  # restrict to autosomes and chr X
  gr_cpg <- gr_cpg[gr_cpg@seqnames %in% c(paste0("chr", 1:22), "chrX"),]
  length(gr_cpg) # 20.244.366 CpGs
  
  # Annotate CpGs and see which regions have higher logBF_per_ds_allLayers (takes long)
  if (!file.exists(here("gitignore/anno_result.RDS"))){
    # Import bed file
    bed_features <- genomation::readTranscriptFeatures(here("gitignore/hg38_GENCODE_V47.bed"))
    
    anno_result <- genomation::annotateWithGeneParts(
      target = gr_cpg, feature = bed_features)
    
    saveRDS(anno_result, here("gitignore/anno_result.RDS"))
  } else {
    anno_result <- readRDS(here("gitignore/anno_result.RDS"))
  }
  
  anno_result@perc.of.OlapFeat
  # promoter     exon   intron 
  # 93.03910 70.03687 87.28694 
  
  ## Add info from annotation to our GRange object
  gr_cpg$featureType <- ifelse(anno_result@members[, "prom"] == 1, "promoter",
                               ifelse(anno_result@members[, "exon"] == 1, "exon",
                                      ifelse(anno_result@members[, "intron"] == 1, "intron", "intergenic")))
  
  mcols(gr_cpg) %>% as.data.frame() %>%
    dplyr::group_by(featureType) %>%
    dplyr::summarise(meanlogBF_per_ds = mean(logBF_per_ds, na.rm=T),
                     medianlogBF_per_ds = median(logBF_per_ds, na.rm=T))
  # featureType    meanlogBF_per_ds medianlogBF_per_ds
  # 1 exon                  -0.313             -0.408
  # 2 intergenic            -0.184             -0.244
  # 3 intron                -0.291             -0.383
  # 4 promoter              -0.343             -0.459
  
  dt <- as.data.table(mcols(gr_cpg))[!is.na(logBF_per_ds)]
  
  # global quantile breaks:
  probs <- seq(0, 1, 0.1)
  qs    <- quantile(dt$logBF_per_ds, probs, na.rm = TRUE)
  
  dt[, band := cut(logBF_per_ds, breaks = qs, include.lowest = TRUE,
                   labels = c("Bottom 10%", "10–20th", "20–30th", "30–40th",
                              "40–50th", "50–60th", "60–70th", "70–80th", "80–90th", "Top 10%"))]
  
  frac <- dt[!is.na(band), .N, by = .(featureType, band)][
    , pct := 100 * N / sum(N), by = featureType]     # denominator = all CpGs in the feature
  
  pfeatures <- ggplot(frac, aes(featureType, pct, fill = band)) +
    geom_col(position = "dodge") +
    labs(y = "% of CpGs in feature", x = NULL, fill = "Hypervariability score\n(percentile)") +
    scale_fill_viridis_d() +
    theme_minimal(base_size = 14) +
    geom_hline(yintercept = 10, linetype = 3, linewidth = 0.3) +
    ggtitle("Distribution of CpG hypervariability across feature types")
  
  saveRDS(pfeatures, here(paste0("gitignore/pfeatures_", variant, ".RDS")))
  
  ## Option 2:
  ## order the bands low -> high so the stack reads Bottom 10% (bottom) to Top 10% (top)
  band_levels <- c("Bottom 10%", "10–20th", "20–30th", "30–40th", "40–50th",
                   "50–60th", "60–70th", "70–80th", "80–90th", "Top 10%")
  frac$band <- factor(frac$band, levels = band_levels)
  
  pfeatures2 <- ggplot(frac, aes(featureType, N, fill = band)) +
    geom_col(position = "fill", width = 0.8) +              # normalises each feature to 100%
    scale_y_continuous(labels = percent_format(), expand = c(0, 0)) +
    scale_fill_viridis_d() + 
    labs(y = "Proportion of CpGs in feature", x = NULL,
         fill = "Hypervariability score\n(percentile)") +
    ggtitle("Hypervariability-score composition within each feature type") +
    theme_minimal(base_size = 14) +
    theme(panel.grid.major.x = element_blank())
  
  pfeatures2
  saveRDS(pfeatures2, here(paste0("gitignore/pfeatures2_", variant, ".RDS")))
  
  ## third option:
  band_levels <- c("Bottom 10%", "10–20th", "20–30th", "30–40th", "40–50th",
                   "50–60th", "60–70th", "70–80th", "80–90th", "Top 10%")
  feat_levels <- c("promoter", "exon", "intron", "intergenic")
  
  frac$band        <- factor(frac$band,        levels = band_levels)
  frac$featureType <- factor(frac$featureType, levels = rev(feat_levels))  # promoter on top
  frac$log2enr     <- log2(frac$pct / 10)                                  # obs / 10% expected
  
  lim <- max(abs(frac$log2enr))
  
  pheat <- ggplot(frac, aes(band,featureType, fill = log2enr)) +
    geom_tile(colour = "white", linewidth = 0.6) +
    geom_text(aes(label = sprintf("%+.2f", log2enr)), size = 3) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                         midpoint = 0, limits = c(-lim, lim),
                         name = expression(log[2]*"(observed / 10% expected)")) +
    labs(x = "Hypervariability score (percentile band)", y = NULL,
         title = "Hypervariability-score enrichment by feature type",
         subtitle = expression(log[2]*"(observed / 10% expected)")) +
    coord_fixed() +
    theme_minimal(base_size = 14) +
    theme(axis.text.x = element_text(angle = 35, hjust = 1),
          panel.grid = element_blank(), legend.position = "none")
  
  pheat
  saveRDS(pheat, here(paste0("gitignore/pheat_", variant, ".RDS")))
}

# Distribution of CpG hypervariability across feature types. CpGs were binned into quantiles 
# of the per-dataset log Bayes factor (logBF per ds) computed genome-wide, and for each
# feature type the percentage of its CpGs falling in each upper quantile is shown 
# (the bottom quintile is omitted; percentages are of all CpGs in the feature). 
# Bars exceeding 10% (the expected share under no enrichment) indicate feature types enrichement.

#######################
## Enrichement in TE ##
#######################

if (!file.exists(here(paste0("gitignore/TEplot_plotclass_", variant, ".RDS")))){
  
  # UCSC RepeatMasker annotations (Oct2022) for Human (hg38) from AnnotationHub
  ah <- AnnotationHub()
  query(ah, c("UCSC", "RepeatMasker", "Homo sapiens"))
  
  # Retrieve the desired resource, UCSC RepeatMasker annotations for hg38:
  rmskhg38 <- ah[["AH111333"]]
  
  te_classes <- c("LINE", "SINE", "LTR", "DNA", "RC", "Retroposon")
  te_regions <- rmskhg38[mcols(rmskhg38)$repClass %in% te_classes]
  
  # View summary
  table(mcols(te_regions)$repFamily, mcols(te_regions)$repClass)
  length(te_regions)  # Total TE regions: 4.815.861
  
  top99q_CpGs_GR <- makeGRfromMyCpGPos(top99q_CpGs, "top99q_CpGs")
  top99q_in3layersoverlap_CpGs_GR <- makeGRfromMyCpGPos(top99q_in3layersoverlap_CpGs, "top99q_in3layersoverlap_CpGs")
  totalSites_GR  <- makeGRfromMyCpGPos(table3layers_coveredIn3dt$chr_pos, "totalSites")
  
  ## =====================================================================
  ## Load CpG-corrected Kimura age and attach to te_regions  (MOVED UP so
  ## the family/class enrichment plot below can order/colour by real age)
  ## =====================================================================
  ## reads the TSV and removes implausible/saturated Kimura values (keeps 0-60%),
  ## then makes one genomic interval per element carrying its age proxy.
  kim <- fread(here("gitignore/TEage/hg38_rmsk_kimura.tsv"),
               col.names = c("chr","start","end","strand","repName","repClassFam","kimura"))
  kim <- kim[is.finite(kimura) & kimura >= 0 & kimura <= 60]   # drop runaway/saturated K2P
  kim_gr <- GRanges(kim$chr, IRanges(kim$start, kim$end),
                    strand = ifelse(kim$strand == "C", "-", kim$strand),
                    kimura = kim$kimura)
  
  ## attach age to te_regions by maximal genomic overlap
  ov    <- findOverlaps(te_regions, kim_gr, ignore.strand = TRUE)
  ov_dt <- data.table(q = queryHits(ov), s = subjectHits(ov),
                      w = width(pintersect(te_regions[queryHits(ov)],
                                           kim_gr[subjectHits(ov)], ignore.strand = TRUE)))
  best  <- ov_dt[order(q, -w)][, .SD[1], by = q]        # best-overlap element
  mcols(te_regions)$kimuraDiv <- NA_real_
  mcols(te_regions)$kimuraDiv[best$q] <- mcols(kim_gr)$kimura[best$s]
  cat("Kimura matched to", sum(!is.na(mcols(te_regions)$kimuraDiv)),
      "of", length(te_regions), "elements\n")
  # Kimura matched to 4666611 of 4815861 elements  (96.9%)
  
  ## sanity: family age ordering should be biological (Alu/SVA young, L2/MIR/CR1 old)
  md <- as.data.frame(mcols(te_regions))
  sort(tapply(md$kimuraDiv, md$repFamily, median, na.rm = TRUE))
  # SVA/Alu/ERVK youngest ... L2/MIR/CR1 oldest -> correct.
  
  ## Age of MER11C:
  mean(md[md$repName %in% "MER11C","kimuraDiv"], na.rm = T) # 8.379842
  range(md[md$repName %in% "MER11C","kimuraDiv"], na.rm = T) # 0.00 to 40.98
  
  MER11Cplot <- ggplot(md[md$repName %in% "MER11C", ], aes(x = kimuraDiv)) +
    geom_histogram(binwidth = 1, fill = "steelblue", colour = "white") +
    labs(
      title = "Age of MER11C copies",
      x = "Kimura divergence (%)",
      y = "Frequency"
    ) +
    theme_minimal()
  ggplot2::ggsave(
    filename = here::here("B_MultiTissues/dataOut/figures/script04/MER11Cplot.pdf"),
    plot = MER11Cplot, width = 6, height = 3, dpi = 300, bg = "white")
  
  if (!file.exists(here("gitignore/TEplot_res_dt_fam.RDS"))){
    
    ## ---- makeTEplot: distance-from-CENTRE rings + size + age ------------------
    makeTEplot <- function(top = top99q_CpGs_GR, whichtop = "top99q_CpGs",
                           famorclass = c("family","class")) {
      famorclass <- match.arg(famorclass)
      
      bg_only_GR <- makeGRfromMyCpGPos(table3layers_coveredIn3dt$chr_pos[
        !table3layers_coveredIn3dt$chr_pos %in% top], "bg_only")
      res_cols <- c("label","pvalue","odds_ratio","conf_low","conf_high")
      
      grp_col <- if (famorclass == "family") mcols(te_regions)$repFamily
      else                        mcols(te_regions)$repClass
      gr_by   <- split(te_regions, grp_col)
      
      grp_tab <- table(grp_col)
      keep <- if (famorclass == "family")
        names(grp_tab)[grp_tab >= 1000 & !grepl("\\?$", names(grp_tab))]
      else names(grp_tab)
      
      ## >>> distance-from-CENTRE ring windows: REDUCED to 0-1kb only <<<
      bounds <- list("0-1kb" = c(0, 1000))
      build <- function(gr, w) {
        b   <- bounds[[w]]
        ## Get geometric midpoint of the annotated element on the genome
        ctr <- GenomicRanges::resize(gr, width = 1L, fix = "center")   # 1 point / element
        outer <- reduce(trim(ctr + b[2]))
        if (b[1] == 0) outer
        else GenomicRanges::setdiff(outer, reduce(trim(ctr + b[1])))   # the ring only
      }
      
      run_one <- function(w) {
        res <- lapply(keep, function(f)
          fisher_test_te(build(gr_by[[f]], w), top, bg_only_GR,
                         label = f, nameTarget = whichtop))
        dt <- data.table::rbindlist(lapply(res, `[`, res_cols)); dt[, window := w]; dt
      }
      
      res_dt <- data.table::rbindlist(lapply(names(bounds), run_one))
      res_dt[, window := factor(window, levels = names(bounds))]
      res_dt[, p.adj  := p.adjust(pvalue, "BH")]
      res_dt[, log2OR := log2(odds_ratio)]
      ## >>> finer star tiers (on BH-adjusted p) <<<
      res_dt[, stars := as.character(cut(p.adj,
                                         breaks = c(-Inf, .001, .01, .05, .1, Inf),
                                         labels = c("***","**","*","\u00b7","")))]   # ***  **  *  ·  (blank)
      
      ## >>> per-group metadata: mean element SIZE + AGE (CpG-corrected Kimura %) <<<
      has_div <- "kimuraDiv" %in% names(mcols(te_regions))
      meta <- data.table::data.table(
        label  = keep,
        meanW  = as.numeric(tapply(width(te_regions), grp_col, mean)[keep]),
        divpct = if (has_div)
          as.numeric(tapply(mcols(te_regions)$kimuraDiv, grp_col, mean, na.rm = TRUE)[keep])
        else NA_real_)
      if (!has_div)
        warning("kimuraDiv not in mcols(te_regions): rows ordered by log2OR, not age.")
      
      ## order y by AGE (youngest at top, oldest at bottom); fallback = log2OR
      ord <- if (has_div) meta[order(divpct), label]
      else res_dt[window == "0-1kb"][order(log2OR), as.character(label)]
      res_dt[, label := factor(as.character(label), levels = ord)]
      meta[ , label := factor(as.character(label), levels = ord)]
      if (has_div)
        meta[, age_class := cut(divpct, quantile(divpct, c(0, 1/3, 2/3, 1), na.rm = TRUE),
                                labels = c("young","mid","old"), include.lowest = TRUE)]
      
      list(res = res_dt[], meta = meta[], bounds = bounds)
    }
    
    ## ---- plotting helper: tiles + avg-size box + age strip --------------------
    plot_te <- function(out, title) {
      res <- out$res; meta <- out$meta; bounds <- out$bounds
      win_lv <- names(bounds); K <- length(win_lv)
      
      ## map a distance in bp onto the continuous 1..K tile axis
      dist_to_x <- function(d) vapply(d, function(dd) {
        xi <- 0.5
        for (j in seq_len(K)) {
          inr <- bounds[[j]][1]; o <- bounds[[j]][2]
          if (dd >= o) { xi <- j + 0.5; next }
          xi <- (j - 0.5) + (dd - inr) / (o - inr); break
        }
        min(xi, K + 0.5)
      }, numeric(1))
      
      res[ , `:=`(xidx = as.integer(window), yidx = as.integer(label))]
      meta[, `:=`(yidx = as.integer(label), xbox = dist_to_x(meanW / 2))]  # avg half-size
      
      p <- ggplot() +
        geom_tile(data = res, aes(xidx, yidx, fill = log2OR),
                  colour = "white", linewidth = 0.4) +
        geom_text(data = res, aes(xidx, yidx, label = stars), vjust = 0.72, size = 5) +
        ## black box = distances inside the AVERAGE element (centre -> mean edge)
        geom_rect(data = meta, aes(xmin = 0.5, xmax = xbox,
                                   ymin = yidx - 0.5, ymax = yidx + 0.5),
                  fill = NA, colour = "black", linewidth = 0.5) +
        scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#DC3220",
                             midpoint = 0, name = expression(log[2]~OR)) +
        scale_x_continuous(breaks = seq_len(K), labels = win_lv, expand = c(0, 0),
                           limits = c(-0.3, K + 0.6)) +
        scale_y_continuous(breaks = meta$yidx, labels = as.character(meta$label),
                           expand = c(0, 0)) +
        labs(x = "distance from TE centre", y = NULL, title = title, 
             subtitle = "(black box = mean element size)") +
        theme_minimal(base_size = 12) +
        theme(panel.grid = element_blank(),
              axis.text.x = element_text(angle = 30, hjust = 1)) 
      
      ## left-hand AGE gradient (continuous mean Kimura divergence; needs ggnewscale)
      if (!all(is.na(meta$divpct)) && requireNamespace("ggnewscale", quietly = TRUE)) {
        p <- p + ggnewscale::new_scale_fill() +
          geom_tile(data = meta, aes(x = -0.05, y = yidx, fill = divpct), width = 0.3) +
          scale_fill_viridis_c(option = "mako", direction = -1,
                               name = "Mean Kimura divergence\n(CpG-corrected %)\nas proxy for age",
                               na.value = "grey80")
      }
      p
    }
    
    out_class <- makeTEplot(top99q_CpGs_GR, "top99q_CpGs", famorclass = "class")
    out_fam   <- makeTEplot(top99q_CpGs_GR, "top99q_CpGs", famorclass = "family")
    
    TEplotclass <- plot_te(out_class, "TE class enrichment of top 1% hvCpGs (0-1kb from centre)")
    TEplotfam   <- plot_te(out_fam,   "TE family enrichment of top 1% hvCpGs (0-1kb from centre)")
    
    saveRDS(out_class, here("gitignore/TEplot_res_dt_class.RDS"))
    saveRDS(out_fam, here("gitignore/TEplot_res_dt_fam.RDS"))
    saveRDS(TEplotclass, here(paste0("gitignore/TEplot_plotclass_", variant, ".RDS")))
    saveRDS(TEplotfam, here(paste0("gitignore/TEplot_plotfam_", variant, ".RDS")))
  }
  
  ## =============================================================================
  ## hvCpG rate vs TE age: is it a steep decline that then flattens (a breakpoint)?
  ## Test = segmented (piecewise) regression. Unit = AGE BINS, not raw elements
  ## (millions of elements within a few families would be pseudoreplicated).
  ## Alu is excluded: it is young (Kimura ~8) yet hv-DEPLETED, a known SINE effect,
  ## and as a 1.3M-element outlier it distorts any element-level slope.
  ## =============================================================================
  
  ## ---- 1. flag every covered CpG as hypervariable (top 1%) + genome-wide rate p0 ----
  pct_col <- "percentile_logBF_per_ds_allLayers"
  cpg_gr  <- makeGRfromMyCpGPos(table3layers_coveredIn3dt$chr_pos, "cpg")
  mcols(cpg_gr)$hv <- table3layers_coveredIn3dt[[pct_col]] >= 99     # top 1% = hv
  p0 <- mean(mcols(cpg_gr)$hv)                                       # baseline hv rate (~0.01)
  
  ## ---- 2. one ±1 kb window per element; count CpGs (n) & hvCpGs (k); attach family + age ----
  win <- trim(resize(te_regions, width = 1L, fix = "center") + 1000L)   # 2001 bp, element-centred (1:1 with te_regions)
  ov  <- findOverlaps(cpg_gr, win, ignore.strand = TRUE)
  cnt <- data.table(elem = subjectHits(ov), hv = mcols(cpg_gr)$hv[queryHits(ov)])
  per_elem <- cnt[, .(n = .N, k = sum(hv)), by = elem]
  per_elem[, repFamily := as.character(mcols(te_regions)$repFamily[elem])]   # elem indexes te_regions
  per_elem[, divpct    := mcols(te_regions)$kimuraDiv[elem]]
  per_elem[, prop_hv   := k / n]
  per_elem <- per_elem[!is.na(divpct) & n >= 3]
  
  ## ---- 3. aggregate into 2%-divergence age bins (Alu excluded); weight = CpGs in bin ----
  de <- per_elem[repFamily != "Alu"]
  de[, age_bin := cut(divpct, breaks = seq(0, 60, 2), include.lowest = TRUE)]
  binned <- de[, .(age     = weighted.mean(divpct, n),              # mean age in the bin
                   hv_rate = weighted.mean(prop_hv, n),             # CpG-weighted hv rate
                   n_cpg   = sum(n)), by = age_bin][order(age)]
  
  ## ---- 4. segmented regression: one breakpoint, slope each side ----
  lin <- lm(hv_rate ~ age, data = binned, weights = n_cpg)          # straight-line baseline
  print(davies.test(lin, ~ age))                                    # is there a breakpoint at all?
  #   Davies' test for a change in the slope
  # 
  # data:  formula = hv_rate ~ age ,   method = lm 
  # model = gaussian , link = identity  
  # segmented variable = age
  # 'best' at = 27.039, n.points = 10, p-value = 1.236e-09
  # alternative hypothesis: two.sided
  
  seg <- segmented(lin, seg.Z = ~ age, psi = 30)                    # fit a breakpoint (psi = start guess)
  print(summary(seg))
  # ***Regression Model with Segmented Relationship(s)***
  #   
  #   Call: 
  #   segmented.lm(obj = lin, seg.Z = ~age, psi = 30)
  # 
  # Estimated Break-Point(s):
  #   Est. St.Err
  # psi1.age 28.275  1.058
  # 
  # Coefficients of the linear terms:
  #   Estimate Std. Error t value Pr(>|t|)    
  # (Intercept)  1.286e-02  1.372e-04   93.70  < 2e-16 ***
  #   age         -9.999e-05  7.054e-06  -14.18  9.6e-14 ***
  #   U1.age       1.063e-04  9.642e-06   11.03       NA    
  
  print(slope(seg))      # slope1 (young, steep) vs slope2 (old); plateau if slope2 CI spans 0
  # $age
  # Est.    St.Err.   t value   CI(95%).l   CI(95%).u
  # slope1 -9.9992e-05 7.0537e-06 -14.17600 -1.1449e-04 -8.5493e-05
  # slope2  6.3300e-06 6.5741e-06   0.96288 -7.1832e-06  1.9843e-05
  
  print(confint(seg))    # 95% CI of the breakpoint age
  # Est. CI(95%).low CI(95%).up
  # psi1.age 28.2759     26.1006    30.4513
  # 
  bp <- seg$psi[, "Est."]; sl <- slope(seg)$age[, "Est."]
  
  ## ---- 5. plot: binned hv rate + fitted broken line + breakpoint + baseline ----
  grid <- data.frame(age = seq(min(binned$age), max(binned$age), length.out = 200))
  grid$fit <- predict(seg, newdata = grid)
  
  TEslopeAge <- ggplot(binned, aes(age, hv_rate)) +
    geom_hline(yintercept = p0, linetype = 3, colour = "grey50") +           # genome-wide baseline
    geom_vline(xintercept = bp, linetype = 2, colour = "grey40") +           # fitted breakpoint
    geom_point(aes(size = n_cpg), alpha = .8) +
    geom_line(data = grid, aes(age, fit), colour = "#2166AC", linewidth = 1) +
    annotate("text", x = bp, y = max(binned$hv_rate), hjust = -0.1, vjust = 1, size = 3,
             label = sprintf("breakpoint \u2248 %.0f%%", bp)) +
    scale_size_continuous(name = "CpGs in bin") +
    labs(x = "TE age  (mean CpG-corrected Kimura %, higher = older)",
         y = "hv rate  (weighted mean prop. of CpGs that are hv)",
         title = "hvCpG rate declines with TE age, then plateaus at baseline",
         subtitle = "NB: Alu elements excluded (strong outlier family)") +
    theme_minimal(base_size = 12) +
    theme(legend.position      = c(0.98, 0.98),   # x, y in [1,1]; top-right
          legend.justification  = c(1, 1),         # anchor the legend's bottom-right corner there
          legend.background      = element_rect(fill = alpha("white", 0.7), colour = NA),
          legend.key             = element_blank())
  TEslopeAge
  saveRDS(TEslopeAge, here(paste0("gitignore/TEslopeAge", variant, ".RDS")))
  
  # We see a breakpoint at ~28% Kimura divergence (95% CI 26–30), 
  # a steep decline before it (slope1 = −1.0×10⁻⁴, p < 2×10⁻¹⁶) and a 
  # flat segment after (slope2 = +6×10⁻⁶, CI spans 0 indicating a genuine plateau), 
  # with the model fitting the binned shape very well (R² = 0.94) and the
  # Davies test confirming a breakpoint (p = 1.6×10⁻⁹). 
  #
  # Ccl: hv enrichment is concentrated in young TEs (Alu excluded) and decays to 
  # the genome‑wide baseline by ~28% divergence, after which age has no further effect.
  
  ####################################
  ## Same for TE with at least 10 CpGs:
  per_elem <- per_elem[!is.na(divpct) & n >= 10]
  
  ## ---- 3. aggregate into 2%-divergence age bins (Alu excluded); weight = CpGs in bin ----
  de <- per_elem[repFamily != "Alu"]
  de[, age_bin := cut(divpct, breaks = seq(0, 60, 2), include.lowest = TRUE)]
  binned <- de[, .(age     = weighted.mean(divpct, n),              # mean age in the bin
                   hv_rate = weighted.mean(prop_hv, n),             # CpG-weighted hv rate
                   n_cpg   = sum(n)), by = age_bin][order(age)]
  
  ## ---- 4. segmented regression: one breakpoint, slope each side ----
  lin <- lm(hv_rate ~ age, data = binned, weights = n_cpg)          # straight-line baseline
  print(davies.test(lin, ~ age))                                    # is there a breakpoint at all?
  #   Davies' test for a change in the slope
  # 
  # data:  formula = hv_rate ~ age ,   method = lm 
  # model = gaussian , link = identity  
  # segmented variable = age
  # 'best' at = 27.062, n.points = 10, p-value = 7.734e-09
  # alternative hypothesis: two.sided
  
  seg <- segmented(lin, seg.Z = ~ age, psi = 30)                    # fit a breakpoint (psi = start guess)
  print(summary(seg))
  # ***Regression Model with Segmented Relationship(s)***
  #   
  #   Call: 
  #   segmented.lm(obj = lin, seg.Z = ~age, psi = 30)
  # 
  # Estimated Break-Point(s):
  #   Est. St.Err
  # psi1.age 27.87  1.164
  # 
  # Coefficients of the linear terms:
  #   Estimate Std. Error t value Pr(>|t|)    
  # (Intercept)  1.145e-02  1.231e-04  92.982  < 2e-16 ***
  #   age         -8.106e-05  6.299e-06 -12.870 8.76e-13 ***
  #   U1.age       8.516e-05  8.597e-06   9.905       NA    
  # ---
  #   Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
  # 
  # Residual standard error: 0.1714 on 26 degrees of freedom
  # Multiple R-Squared: 0.9277,  Adjusted R-squared: 0.9193 
  # 
  # Boot restarting based on 6 samples. Last fit:
  #   Convergence attained in 3 iterations (rel. change 5.6305e-11)
  
  print(slope(seg))      # slope1 (young, steep) vs slope2 (old); plateau if slope2 CI spans 0
  # $age
  # Est.    St.Err.   t value   CI(95%).l   CI(95%).u
  # slope1 -8.1065e-05 6.2989e-06 -12.87000 -9.4012e-05 -6.8117e-05
  # slope2  4.0938e-06 5.8513e-06   0.69963 -7.9338e-06  1.6121e-05
  
  print(confint(seg))    # 95% CI of the breakpoint age
  # Est. CI(95%).low CI(95%).up
  # psi1.age 27.8438     25.4482    30.2393
  # 
  bp <- seg$psi[, "Est."]; sl <- slope(seg)$age[, "Est."]
  
  ## ---- 5. plot: binned hv rate + fitted broken line + breakpoint + baseline ----
  grid <- data.frame(age = seq(min(binned$age), max(binned$age), length.out = 200))
  grid$fit <- predict(seg, newdata = grid)
  
  TEslopeAge2 <- ggplot(binned, aes(age, hv_rate)) +
    geom_hline(yintercept = p0, linetype = 3, colour = "grey50") +           # genome-wide baseline
    geom_vline(xintercept = bp, linetype = 2, colour = "grey40") +           # fitted breakpoint
    geom_point(aes(size = n_cpg), alpha = .8) +
    geom_line(data = grid, aes(age, fit), colour = "#2166AC", linewidth = 1) +
    annotate("text", x = bp, y = max(binned$hv_rate), hjust = -0.1, vjust = 1, size = 3,
             label = sprintf("breakpoint \u2248 %.0f%%", bp)) +
    scale_size_continuous(name = "CpGs in bin") +
    labs(x = "TE age  (mean CpG-corrected Kimura %, higher = older)",
         y = "hv rate  (weighted mean prop. of CpGs that are hv)",
         title = "hvCpG rate declines with TE age, then plateaus at baseline",
         subtitle = sprintf("segmented fit: slope %.1e (young) \u2192 %.1e (old, n.s.)",
                            sl[1], sl[2])) +
    theme_minimal(base_size = 12)
  
  saveRDS(TEslopeAge2, here(paste0("gitignore/TEslopeAge_10CpGs", variant, ".RDS")))
  
  ## Same results
  
}

###############################################################################
## Distance to nearest ERV1 / ERVK: replicate Derakhshan et al. 2022 Fig. 2D ##
##   For each CpG set: proportion of CpGs located <= x bp from the nearest    ##
##   ERV1 (or ERVK) element (RepeatMasker), x = 1, 2, ..., 10 kb.             ##
##   CpGs inside an element have distance 0.                                  ##
##   Error bars = bootstrapped 95% CIs (CpGs resampled with replacement).     ##
###############################################################################
if (!file.exists(here("B_MultiTissues/dataOut/figures/script04/ERVdistance.pdf"))) {
  
  ## ---- 0. ERV elements (RepeatMasker hg38, as in the TE block) -------------------
  if (!exists("te_regions")) {
    ah <- AnnotationHub(); rmskhg38 <- ah[["AH111333"]]
    te_regions <- rmskhg38[mcols(rmskhg38)$repClass %in%
                             c("LINE", "SINE", "LTR", "DNA", "RC", "Retroposon")]
  }
  erv <- list(ERV1 = te_regions[mcols(te_regions)$repFamily == "ERV1"],
              ERVK = te_regions[mcols(te_regions)$repFamily == "ERVK"])
  
  ## ---- 1. CpG sets (all restricted to CpGs covered in our 3-layer data) ----------
  covered <- table3layers_coveredIn3dt$chr_pos
  set.seed(1234)
  
  ## Our 180 top-1% hvCpGs on the array + 180 mQTL-matched controls
  ## (made in B_MultiTissues/01_dataPrep/prepareControls_Julius_mytop1pc.R; hg38 chr_pos)
  pairs180 <- read.table(here("B_MultiTissues/01_dataPrep/cistrans_GoDMC_mytop1pchv_matched_control.txt"),
                         header = TRUE)
  cpg_sets <- list(
    "top 1% hvCpGs"                         = top99q_CpGs,
    "top 1% hvCpGs on array, matched"      = pairs180$hvCpG_name,
    "mQTL-matched controls"       = pairs180$controlCpG_name,
    "background (random from all covered CpGs)"         = sample(covered, 1e6)) # random 1M, for speed

  ## ---- 2. Distance from each CpG to the nearest element of a family --------------
  dist_to_nearest <- function(cpgs, elements) {
    gr <- makeGRfromMyCpGPos(cpgs, "set")
    d  <- rep(Inf, length(gr))                   # Inf if no element on that chromosome
    hit <- distanceToNearest(gr, elements, ignore.strand = TRUE)
    d[queryHits(hit)] <- mcols(hit)$distance     # 0 = CpG inside an element
    d
  }
  
  ## ---- 3. Proportion of CpGs <= x bp, with bootstrapped 95% CI -------------------
  xs <- seq(1000, 10000, by = 1000)
  B  <- 1000
  prop_le <- function(i) {                       # i = bin index from findInterval()
    cumsum(tabulate(i + 1L, nbins = length(xs) + 1L))[seq_along(xs)] / length(i)
  }
  boot_props <- function(d) {
    i    <- findInterval(d, xs, left.open = TRUE)   # d <= xs[j]  <=>  i <= j - 1
    obs  <- prop_le(i)
    boot <- replicate(B, prop_le(sample(i, replace = TRUE)))   # length(xs) x B
    data.table(distance = xs, prop = obs,
               lo = apply(boot, 1, quantile, 0.025),
               hi = apply(boot, 1, quantile, 0.975))
  }
  
  ervDT <- rbindlist(lapply(names(erv), function(fam)
    rbindlist(lapply(names(cpg_sets), function(s) {
      res <- boot_props(dist_to_nearest(cpg_sets[[s]], erv[[fam]]))
      res[, `:=`(family = fam, set = s, n = length(cpg_sets[[s]]))]
    }))))
  ervDT[, set := factor(set, levels = names(cpg_sets))]
  print(ervDT[distance %in% c(1000, 5000, 10000)])
  
  ## ---- 4. Plots (as in Derakhshan et al. Fig. 2D), two comparisons ---------------
  erv_cols <- c("top 1% hvCpGs"                             = "orange",
                "top 1% hvCpGs on array, matched"           = "#E6AB02",
                "mQTL-matched controls"                     = "grey75",
                "background (random from all covered CpGs)" = "grey40")
  
  ## Legend labels with the number of CpGs in each set
  lab_n <- setNames(sprintf("%s (n = %s)", names(cpg_sets),
                            format(lengths(cpg_sets), big.mark = ",", trim = TRUE)),
                    names(cpg_sets))
  
  ## One plot for a chosen subset of the CpG sets
  plot_erv <- function(sets) {
    d <- ervDT[set %in% sets]
    d[, set := factor(set, levels = sets)]                 # keep the given order
    ggplot(d, aes(x = factor(distance), y = prop, fill = set)) +
      geom_col(position = position_dodge(0.85), width = 0.8) +
      geom_errorbar(aes(ymin = lo, ymax = hi), position = position_dodge(0.85), width = 0.3) +
      facet_grid(family ~ ., scales = "free_y") +
      scale_fill_manual(values = erv_cols[sets], labels = lab_n[sets], name = NULL) +
      labs(x = "distance (bp)",
           y = "Proportion of CpGs located <= x bp\nfrom nearest ERV") +
      guides(fill = guide_legend(nrow = 2)) +
      theme_bw(base_size = 12) +
      theme(legend.position = "top")
  }
  
  ## A: our array hvCpGs vs their mQTL-matched controls (as in Derakhshan et al.)
  pERV_matched <- plot_erv(c("top 1% hvCpGs on array, matched", "mQTL-matched controls"))
  ## B: all top 1% hvCpGs vs background
  pERV_all     <- plot_erv(c("top 1% hvCpGs", "background (random from all covered CpGs)"))
  
  ggsave(here("B_MultiTissues/dataOut/figures/script04/ERVdistance_pERV_matched.pdf"),
         pERV_matched, width = 14, height = 6, bg = "white")
  ggsave(here("B_MultiTissues/dataOut/figures/script04/ERVdistance_pERV_all.pdf"),
         pERV_all, width = 14, height = 6, bg = "white")
  saveRDS(list(ervDT = ervDT, plot_matched = pERV_matched, plot_all = pERV_all),
          here(paste0("gitignore/ERVdistance_", variant, ".RDS")))
}

########################################################################
## KZFP BINDING-SITE enrichment of top 1% hypervariable CpGs          ##
##                                                                    ##
## Data : KRABopedia hg38 peaks (Imbeault 2017, GSE78099), 293T,      ##
##        one BED per KZFP experiment (_peaks.bed = binding intervals).##
## Model: same Fisher target-vs-background overlap as the TE script.  ##
##                                                                    ##
## Three tests:                                                       ##
##   (1) pooled "bound by any KZFP" + distance shells (decay)         ##
##   (2) DECISIVE: hv enriched at KZFP-bound vs unbound TEs           ##
##       (conditional on being in a TE -> removes the TE confound)    ##
########################################################################

# if (!file.exists(here(paste0("gitignore/KZFP_bindingSite_", variant, ".RDS")))) {
#   
#   peak_dir <- here("gitignore/hg38_peaks_un_filt_Krabopedia6oct26")
#   
#   ## ============================================================
#   ## 0. LOAD KZFP BINDING SITES  (keep ONLY KZFPs)
#   ## ============================================================
#   # Loading the binding sites. It reads one ChIP peak file per KZFP experiment
#   # (KRABopedia, HEK293T cells), identifies each factor by the gene name at the
#   # start of the filename, and discards a few non-KZFP tracks (a 293T control, PRDM9, ZSCAN18)
#   # and low-confidence experiments. Replicate files for the same factor are merged into
#   # a single peak set, and factors with fewer than 100 peaks are dropped, leaving 228 KZFPs.
#   # The union of all their peaks defines regions “bound by any KZFP,” which covers roughly 11% of the genome.
#   
#   files  <- list.files(peak_dir, pattern = "_peaks\\.bed$", full.names = TRUE)
#   
#   # factor = token before the FIRST underscore. Gene symbols contain no "_",
#   # so this keeps ZNF324B / ZNF75D / ZNF585A etc. intact while pooling
#   # ZNF100_rep1_pubM, ZNF100_rep2_pubM, ... -> ZNF100.
#   factor <- sub("_.*$", "", basename(files))
#   
#   # --- keep ONLY KZFP binding sites: drop the 3 non-KZFP entries ---
#   non_kzfp <- c("293TexoT",  # 293T control track (not a factor)
#                 "PRDM9",      # PR/SET meiotic ZNF, no KRAB domain
#                 "ZSCAN18")    # SCAN-only zinc finger, no KRAB domain
#   keep   <- !(factor %in% non_kzfp)
#   files  <- files[keep];  factor <- factor[keep]
#   
#   # drop low-confidence ChIPs (several are huge & noisy, e.g. ZNF677)
#   lc     <- grepl("lowconf", basename(files))
#   files  <- files[!lc];   factor <- factor[!lc]
#   
#   stopifnot(!any(grepl("^293T|^PRDM9$|^ZSCAN18$", factor)))   # sanity
#   message(length(unique(factor)), " KZFP factors from ", length(files), " files")
#   # 277 KZFP factors from 298 files
#   
#   # read, tag by factor, pool each factor's runs/replicates into ONE set
#   read_bed <- function(f) { g <- import(f, format = "BED"); seqlevelsStyle(g) <- "UCSC"; g }
#   peaks_by_factor <- tapply(files, factor, function(fs)
#     reduce(trim(do.call(c, lapply(fs, read_bed)))))
#   peaks_by_factor <- GRangesList(lapply(
#     split(files, factor),
#     function(fs) reduce(trim(do.call(c, lapply(fs, read_bed))))
#   ))  
#   
#   # drop failed ChIPs (too few peaks). Inspect sort(lengths(.)) to tune.
#   MIN_PEAKS <- 100
#   peaks_by_factor <- peaks_by_factor[lengths(peaks_by_factor) >= MIN_PEAKS]
#   message(length(peaks_by_factor), " KZFP factors kept after >= ", MIN_PEAKS, " peaks")
#   # 228 KZFP factors kept after >= 100 peaks
#   
#   # union across all KZFPs = "bound by any KZFP"
#   kzfp_bound <- reduce(unlist(peaks_by_factor))
#   message("union KZFP-bound regions: ", length(kzfp_bound))
#   # union KZFP-bound regions: 1289764
#   
#   sum(lengths(peaks_by_factor)) # total peaks BEFORE union: 1,697,658
#   summary(lengths(peaks_by_factor)) # per-factor peak counts: median 1208, mean 7445.9
#   sum(as.numeric(width(kzfp_bound))) / 3.1e9 * 100   # 10.96% of genome covered by kzfp_bound
#   
#   ## ============================================================
#   ## COMMON OBJECTS
#   ## ============================================================
#   totalSites_GR  <- makeGRfromMyCpGPos(table3layers_coveredIn3dt$chr_pos, "totalSites")
#   top99q_CpGs_GR <- makeGRfromMyCpGPos(top99q_CpGs, "top99q_CpGs") # before was "top"
#   bg_only_GR <- makeGRfromMyCpGPos(table3layers_coveredIn3dt$chr_pos[
#     !table3layers_coveredIn3dt$chr_pos %in% top99q_CpGs], "bg_only")
#   
#   res_cols <- c("label", "pvalue", "odds_ratio", "conf_low", "conf_high")
#   
#   # safe wrapper: reduce/trim the region, tolerate an empty set, return a 1-row dt
#   te_or_na <- function(region, target, background, label) {
#     region <- reduce(trim(region))
#     if (length(region) == 0L)
#       return(data.table(label = label, pvalue = NA_real_, odds_ratio = NA_real_,
#                         conf_low = NA_real_, conf_high = NA_real_))
#     r <- fisher_test_te(region, target, background,
#                         label = label, nameTarget = "top99q_CpGs")
#     as.data.table(r[res_cols])
#   }
#   
#   ## for plots
#   sig_cols <- c(`TRUE` = "#DC3220", `FALSE` = "grey60")
#   sig_labs <- c(`TRUE` = "FDR < 0.05", `FALSE` = "n.s.")
#   
#   ## load TE info
#   if (!exists("te_regions")) {
#     ah <- AnnotationHub(); rmskhg38 <- ah[["AH111333"]]
#     te_classes <- c("LINE","SINE","LTR","DNA","RC","Retroposon")
#     te_regions <- rmskhg38[mcols(rmskhg38)$repClass %in% te_classes]
#   }
#   if (!exists("te_all")) te_all <- reduce(trim(te_regions))
#   
#   in_te_site <- overlapsAny(kzfp_bound, te_all, ignore.strand = TRUE)
#   grp_peaks  <- list("KZFP in TE"     = kzfp_bound[ in_te_site],
#                      "KZFP not in TE" = kzfp_bound[!in_te_site])
#   message(sprintf("KZFP-bound regions: %d in TE, %d not in TE",
#                   sum(in_te_site), sum(!in_te_site)))
#   # KZFP-bound regions: 877160 in TE, 412604 not in TE
#   
#   # ring breakpoints: 0,2,...,20 kb  -> labels "0-2kb" ... "18-20kb"
#   brk <- seq(0L, 10000L, by = 2000L)
#   ring_labels <- paste0(head(brk,-1)/1000, "-", tail(brk,-1)/1000, "kb")
#   
#   # build the genomic region for one category of one peak set
#   build_region <- function(peaks, cat) {
#     if (cat == "KZFP peak") return(reduce(trim(peaks)))
#     if (cat == "TE body") {                       # element(s) containing the peak, minus the peak
#       tes <- reduce(trim(subsetByOverlaps(te_regions, peaks)))
#       return(GenomicRanges::setdiff(tes, reduce(trim(peaks))))
#     }
#     i     <- match(cat, ring_labels)              # a non-TE flank ring
#     inner <- brk[i]; outer <- brk[i + 1]
#     rng   <- GenomicRanges::setdiff(reduce(trim(peaks + outer)),
#                                     reduce(trim(peaks + inner)))
#     GenomicRanges::setdiff(rng, te_all)           # keep only non-TE flank
#   }
#   
#   ############################################################################## 
#   ## Stage 1: compute the enrichment separately for each KZFP (one log-OR per category per factor)
#   ## Stage 2: combine across the 228 KZFPs with a random-effects meta-analysis per category:
#   ### now each KZFP is one data point, and the pooled CI reflects between-KZFP variability.
#   ##############################################################################
#   # Enrichment around binding sites, with the KZFP as the unit.
#   # For each KZFP separately, covered CpGs near its peaks are classified by where they fall:
#   # inside the peak footprint, in the body of a TE that overlaps the peak, or in successive
#   # 1-kb non-TE rings moving away from the peak (up to 5 kb). Binding sites are further
#   # split by whether they lie inside a TE or not. For each KZFP and each category the
#   # script computes an odds ratio for how over- or under-represented the top-1% hypervariable
#   # CpGs are. These per-KZFP odds ratios are then combined with a random-effects
#   # meta-analysis, so each KZFP counts once, and the pooled confidence interval reflects
#   # variability between proteins rather than considering binding sites as independent observations.
#   
#   ## STAGE 1 — per-factor effect per category (reuses build_region / te_or_na)
#   
#   is_top <- table3layers_coveredIn3dt$chr_pos %in% top99q_CpGs          # top-1% flag per CpG
#   in_te  <- overlapsAny(totalSites_GR, te_all, ignore.strand = TRUE)    # in-TE flag per CpG
#   N_top  <- sum(is_top); N_bg <- sum(!is_top)                           # global 2x2 column totals
#   brk    <- seq(0L, 5000L, by = 1000L)
#   ring_labels <- paste0(head(brk,-1)/1000, "-", tail(brk,-1)/1000, "kb")
#   
#   if (file.exists(here("gitignore/script04_res_list.RDS"))){
#     res_list <- readRDS(file = here("gitignore/script04_res_list.RDS"))
#   } else {
#     
#     ## ---- precompute ONCE (factor-independent) ----
#     classify_factor <- function(fac, min_peaks = 30) {
#       pk     <- peaks_by_factor[[fac]]
#       inTEpk <- overlapsAny(pk, te_all, ignore.strand = TRUE)
#       arms   <- list("KZFP in TE" = pk[inTEpk], "KZFP not in TE" = pk[!inTEpk])
#       
#       rbindlist(lapply(names(arms), function(gname) {
#         pks <- arms[[gname]]; if (length(pks) < min_peaks) return(NULL)
#         
#         win <- reduce(trim(pks + 10000L))
#         loc <- which(overlapsAny(totalSites_GR, win, ignore.strand = TRUE))
#         if (!length(loc)) return(NULL)
#         g   <- totalSites_GR[loc]
#         
#         d    <- distanceToNearest(g, pks, ignore.strand = TRUE)
#         dist <- rep(NA_integer_, length(g)); dist[queryHits(d)] <- mcols(d)$distance
#         top  <- is_top[loc]; cpg_inTE <- in_te[loc]
#         
#         cat <- rep(NA_character_, length(g))
#         cat[which(dist == 0)] <- "KZFP peak"
#         if (gname == "KZFP in TE") {
#           te_loc <- subsetByOverlaps(te_regions, win)                       # restrict TEs to window first
#           teb    <- overlapsAny(g, reduce(trim(subsetByOverlaps(te_loc, pks))), ignore.strand = TRUE)
#           cat[is.na(cat) & teb] <- "TE body"
#         }
#         r <- is.na(cat) & !cpg_inTE & !is.na(dist)
#         cat[r] <- as.character(cut(dist[r], breaks = brk, labels = ring_labels,
#                                    right = TRUE, include.lowest = FALSE))
#         k <- !is.na(cat)
#         
#         ## >>> aggregate HERE: return ~6-7 rows, not thousands <<<
#         data.table(category = cat[k], top = top[k])[
#           , .(a = sum(top), c = sum(!top)), by = category][
#             , `:=`(factor = fac, teclass = gname)]
#       }))
#     }
#     
#     ## sequential, memory-safe, with progress + gc
#     facs     <- names(peaks_by_factor)
#     res_list <- vector("list", length(facs))
#     for (i in seq_along(facs)) {
#       res_list[[i]] <- tryCatch(classify_factor(facs[i]), error = function(e) NULL)
#       if (i %% 20 == 0) { message(i, "/", length(facs)); gc(FALSE) }
#     }
#     
#     ## check
#     classify_factor(facs[1])                       # raw — let it error
#     # or get the messages for the first few:
#     lapply(facs[1:3], function(f) tryCatch(classify_factor(f),
#                                            error = function(e) conditionMessage(e)))
#     
#     saveRDS(res_list, file = here("gitignore/script04_res_list.RDS"))
#   }
#   
#   counts <- rbindlist(res_list)
#   
#   counts[, `:=`(b = N_top - a, d = N_bg - c)]
#   counts[, `:=`(a = a + .5, b = b + .5, c = c + .5, d = d + .5)]
#   counts[, `:=`(logOR = log((a*d)/(b*c)), seLogOR = sqrt(1/a + 1/b + 1/c + 1/d))]
#   counts[, `:=`(odds_ratio = exp(logOR),
#                 conf_low = exp(logOR - 1.96*seLogOR),
#                 conf_high = exp(logOR + 1.96*seLogOR))]
#   all_fac <- counts[is.finite(logOR) & seLogOR > 0]
#   
#   ## STAGE 2 — random-effects meta-analysis per category (KZFP = unit)
#   library(metafor)
#   meta <- all_fac[, {
#     if (.N < 2) {
#       .(OR = NA_real_, OR_lo = NA_real_, OR_hi = NA_real_, p = NA_real_, I2 = NA_real_, k = .N)
#     } else {
#       m <- tryCatch(rma(yi = logOR, sei = seLogOR, data = .SD, method = "REML"),
#                     error = function(e) NULL)
#       if (is.null(m))
#         .(OR = NA_real_, OR_lo = NA_real_, OR_hi = NA_real_, p = NA_real_, I2 = NA_real_, k = .N)
#       else
#         .(OR = exp(m$b[1]), OR_lo = exp(m$ci.lb), OR_hi = exp(m$ci.ub),
#           p = m$pval, I2 = m$I2, k = .N)
#     }
#   }, by = .(teclass, category)]
#   meta[, category := factor(category, levels = c("KZFP peak","TE body", ring_labels))]
#   print(meta[])
#   
#   plotKZFP1 <- ggplot() +
#     geom_hline(yintercept = 1, linetype = 3) +
#     geom_jitter(data = all_fac, aes(category, odds_ratio, colour = teclass),
#                 width = 0.15, alpha = 0.15, size = 0.6) +                 # each KZFP
#     geom_pointrange(data = meta,
#                     aes(category, OR, ymin = OR_lo, ymax = OR_hi, colour = teclass),
#                     position = position_dodge(0.4), size = 0.7) +         # pooled
#     scale_y_log10() + scale_colour_viridis_d(begin = 1, end = 0, name = NULL) +
#     labs(x = NULL, y = "Odds ratio (per-KZFP; pooled ± 95% CI)",
#          title = "hvCpG enrichment around KZFP sites\n(KZFP as unit of replication)") +
#     theme_minimal(base_size = 12) +
#     theme(axis.text.x = element_text(angle = 30, hjust = 1))
#   saveRDS(plotKZFP1, here(paste0("gitignore/plotKZFP1_", variant, ".RDS")))
#   
#   ## ============================================================
#   ## TEST 2 — hvCpG enrichment at KZFP-bound vs unbound elements
#   ##   per window (TE, +1/2/3 kb), both categories shown,
#   ##   star = bound-vs-unbound difference (element-level GLM).
#   ##   Run for all TEs and for ERV1+ERVK only.
#   ## ============================================================
#   # To ask whether KZFP binding, rather than transposable-element sequence itself,
#   # is what carries hypervariable methylation, we compared TE elements that are bound
#   # by a KZFP with those that are not. Covered CpGs were assigned to elements, and for
#   # each element we counted its CpGs and its top-1% hypervariable CpGs. Treating the
#   # element as the unit of analysis, a quasibinomial generalized linear model estimated
#   # the fraction of hypervariable CpGs in bound and in unbound elements; the fitted
#   # fractions were expressed as enrichment odds ratios relative to the genome-wide top-1% rate,
#   # and the model’s overdispersion term propagates between-element variability into the
#   # confidence intervals. The analysis was repeated on the element alone and on the
#   # element extended by 1, 2 and 3 kb, and separately on all transposable elements and
#   # on the ERV1 and ERVK families. A star marks windows where bound and unbound elements
#   # differ significantly, showing where KZFP occupancy adds to (or removes from) the
#   # hypervariability expected from the element itself.
#   
#   ## genome-wide odds of a covered CpG being top-1% (fixed reference)
#   odds_global <- N_top / N_bg
#   
#   ## one window of one element set: enrichment per category + bound-vs-unbound p
#   getTEenrich3 <- function(region, min_cpg = 3) {
#     ov  <- findOverlaps(totalSites_GR, region, ignore.strand = TRUE)
#     elt <- data.table(elem = subjectHits(ov), top = is_top[queryHits(ov)])[
#       , .(n_cpg = .N, n_top = sum(top)), by = elem]
#     elt[, bound := overlapsAny(region[elem], kzfp_bound, ignore.strand = TRUE)]
#     elt <- elt[n_cpg >= min_cpg]
#     elt[, bound := factor(bound, levels = c(FALSE, TRUE))]
#     if (nrow(elt) < 2L || length(unique(elt$bound)) < 2L) return(NULL)
#     
#     fit <- glm(cbind(n_top, n_cpg - n_top) ~ bound,
#                family = quasibinomial, data = elt)
#     
#     ## fitted hv log-odds for each category, SE carries the overdispersion
#     nd <- data.frame(bound = factor(c(FALSE, TRUE), levels = c(FALSE, TRUE)))
#     pr <- predict(fit, nd, se.fit = TRUE)                  # link (log-odds) scale
#     
#     dt <- data.table(
#       bound = c("unbound", "bound"),
#       logOR = pr$fit - log(odds_global),                   # enrichment vs genome-wide
#       se    = pr$se.fit)
#     dt[, `:=`(OR = exp(logOR),
#               lo = exp(logOR - 1.96 * se),
#               hi = exp(logOR + 1.96 * se))]
#     
#     co     <- summary(fit)$coefficients
#     p_diff <- co["boundTRUE", "Pr(>|t|)"]                  # bound vs unbound (the star)
#     dt[, `:=`(p_diff = p_diff,
#               n_bound = sum(elt$bound == "TRUE"),
#               n_unbound = sum(elt$bound == "FALSE"))]
#     dt[]
#   }
#   
#   windows <- list("TE" = 0L, "TE+1kb" = 1000L, "TE+2kb" = 2000L, "TE+3kb" = 3000L)
#   
#   run_set <- function(base_region, setname) {
#     rbindlist(lapply(names(windows), function(nm) {
#       gr  <- if (windows[[nm]] == 0L) base_region else trim(base_region + windows[[nm]])
#       res <- getTEenrich3(gr)
#       if (is.null(res)) return(NULL)
#       res[, `:=`(window = nm, set = setname)]
#     }))
#   }
#   
#   ## ERV1 + ERVK only (LTR families) — build once from the rmsk object
#   if (!exists("erv_regions")) {
#     if (!exists("rmskhg38")) { ah <- AnnotationHub(); rmskhg38 <- ah[["AH111333"]] }
#     erv_regions <- rmskhg38[mcols(rmskhg38)$repFamily %in% c("ERV1", "ERVK")]
#   }
#   
#   res2 <- rbindlist(list(
#     run_set(te_regions,  "All TEs"),
#     run_set(erv_regions, "ERV1 + ERVK")
#   ))
#   res2[, window := factor(window, levels = names(windows))]
#   res2[, set    := factor(set,    levels = c("All TEs", "ERV1 + ERVK"))]
#   res2[, bound  := factor(bound,  levels = c("unbound", "bound"))]
#   print(res2[])
#   
#   ## significance stars (one per set × window)
#   stars <- res2[, .(p = p_diff[1], ytop = max(hi)), by = .(set, window)]
#   stars[, lab := fifelse(p < .001, "***",
#                          fifelse(p < .01,  "**",
#                                  fifelse(p < .05,  "*", "ns")))]
#   stars[, y := ytop * 1.10]
#   
#   ## plot: two points per window, star between them
#   pd <- position_dodge(0.5)
#   p_teElem2 <- ggplot(res2, aes(window, OR, colour = bound, group = bound)) +
#     geom_hline(yintercept = 1, linetype = 3) +
#     geom_pointrange(aes(ymin = lo, ymax = hi), position = pd, size = 0.6) +
#     geom_text(data = stars, aes(window, y, label = lab),
#               inherit.aes = FALSE, vjust = 0, size = 4.5) +
#     facet_wrap(~ set, nrow = 1) +
#     scale_y_log10() +
#     scale_colour_manual(values = c(unbound = "grey55", bound = "#DC3220"), name = NULL) +
#     labs(x = NULL,
#          y = "Enrichment in top-1% hvCpG\n(OR vs genome-wide; element-level, quasibinomial)",
#          title = "hvCpG enrichment at KZFP-bound vs unbound elements",
#          subtitle = "star = bound-vs-unbound difference (quasibinomial GLM; ns = not significant)") +
#     theme_minimal(base_size = 12) +
#     theme(axis.text.x = element_text(angle = 30, hjust = 1),
#           legend.position = "top")
#   
#   ggplot2::ggsave(
#     here("B_MultiTissues/dataOut/figures/script04/KZFP_TE_boundVsUnbound_byWindow.png"),
#     p_teElem2, width = 10, height = 5, dpi = 300, bg = "white")
#   saveRDS(res2, here(paste0("gitignore/KZFP_TEelement_boundVsUnbound_", variant, ".RDS")))
#   saveRDS(p_teElem2, here(paste0("gitignore/p_teElem2_", variant, ".RDS")))
#   
#   ##############################################################################
#   ## Bonus: test Matt's KZFP of interest
#   plot_one_kzfp <- function(fac, peaks_by_factor, min_peaks = 50) {
#     stopifnot(fac %in% names(peaks_by_factor))
#     pk_all <- peaks_by_factor[[fac]]
#     in_te  <- overlapsAny(pk_all, te_all, ignore.strand = TRUE)
#     grp    <- list("KZFP in TE" = pk_all[in_te], "KZFP not in TE" = pk_all[!in_te])
#     message(sprintf("%s: %d peaks (%d in TE, %d not in TE)",
#                     fac, length(pk_all), sum(in_te), sum(!in_te)))
#     
#     gcats <- list("KZFP in TE"     = c("KZFP peak", "TE body", ring_labels),
#                   "KZFP not in TE" = c("KZFP peak",            ring_labels))
#     
#     res <- rbindlist(lapply(names(grp), function(g) {
#       pk <- grp[[g]]
#       if (length(pk) < min_peaks) return(NULL)          # skip an arm with too few peaks
#       rbindlist(lapply(gcats[[g]], function(cat) {
#         dt <- te_or_na(build_region(pk, cat), top99q_CpGs_GR, bg_only_GR, label = g)
#         dt[, `:=`(category = cat, teclass = g)]; dt
#       }))
#     }))
#     if (!nrow(res)) { message(fac, ": too few peaks"); return(NULL) }
#     
#     res[, category := factor(category, levels = c("KZFP peak", "TE body", ring_labels))]
#     res[, p.adj := p.adjust(pvalue, "BH")][, sig := p.adj < 0.05][, log2OR := log2(odds_ratio)]
#     
#     ggplot(res, aes(category, odds_ratio, colour = teclass, group = teclass)) +
#       geom_hline(yintercept = 1, linetype = 3) +
#       geom_line(position = position_dodge(0.3)) +
#       geom_errorbar(aes(ymin = conf_low, ymax = conf_high),
#                     width = 0.2, position = position_dodge(0.3)) +
#       geom_point(aes(shape = sig), size = 3, col = "black", position = position_dodge(0.3)) +
#       scale_colour_viridis_d(name = NULL, begin = 1, end = 0) +
#       scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), labels = sig_labs, name = NULL) +
#       # scale_y_log10() +
#       labs(x = NULL, y = "Odds ratio (top1% hvCpG vs background)",
#            title = sprintf("%s: hvCpG around binding sites (binding, TE body, flanks)", fac)) +
#       theme_minimal(base_size = 12) +
#       theme(axis.text.x = element_text(angle = 30, hjust = 1))
#   }
#   
#   p_ZNF808 <- plot_one_kzfp("ZNF808", peaks_by_factor) # ZNF808: 3408 peaks (2486 in TE, 922 not in TE)
#   p_ZNF808
# }

###########################################
## plot manhattan, feature, TE (rm KZFP) ##
###########################################

if (!file.exists(here("B_MultiTissues/dataOut/figures/script04/MappingVariability.png"))){
  
  plotManhattan_noDerakh <- readRDS(here(paste0("gitignore/plotManhattan_noDerakh_", variant, ".RDS")))
  pheat <- readRDS(here(paste0("gitignore/pheat_", variant, ".RDS")))
  TEplotclass <- readRDS(here(paste0("gitignore/TEplot_plotclass_", variant, ".RDS")))
  TEplotfam <- readRDS(here(paste0("gitignore/TEplot_plotfam_", variant, ".RDS")))
  TEslopeAge <- readRDS(here(paste0("gitignore/TEslopeAge", variant, ".RDS")))
  
  ## force identical title / subtitle sizes on every panel
  title_theme <- theme(plot.title    = element_text(size = 13),
                       plot.subtitle = element_text(size = 11))
  
  p1 <- plotManhattan_noDerakh + ylab("Hypervariability score") +
    theme(plot.margin = margin(2, 2, 2, 4)) + title_theme
  p2 <- pheat    + theme(plot.margin = margin(2, 4, 2, 2)) + title_theme
  p3 <- TEplotclass  + title_theme
  p4 <- TEplotfam    + title_theme
  p5 <- TEslopeAge    + title_theme
  
  top    <- plot_grid(p1, p2, ncol = 2, rel_widths = c(1.2, 1),
                      labels = c("A", "B"), label_size = 16)
  bottom <- plot_grid(p3, p4, p5, ncol = 3, rel_widths = c(1, 1, 1),
                      labels = c("C", "D", "E"), label_size = 16)
  fig    <- plot_grid(top, bottom, ncol = 1, rel_heights = c(.6, 1))
  
  for (ext in c("pdf", "png"))
    ggplot2::ggsave(
      filename = here::here(sprintf(
        "B_MultiTissues/dataOut/figures/script04/MappingVariability.%s", ext)),
      plot = fig, width = 17, height = 10, dpi = 300, bg = "white")
  
  #####***************************#####
  ## Save as Figure 6 in "Final" folder
  #####***************************#####
  file.copy(from = here("B_MultiTissues/dataOut/figures/script04/MappingVariability.pdf"),
            to   = here("B_MultiTissues/dataOut/figures/final/Figure6_script04_MappingVariability.pdf"),
            overwrite = TRUE)   # replace the copy if it already exists
}

#######################
## Test GO of top 1% ##
#######################

totalSites <- table3layers_coveredIn3$chr_pos
if (!exists("top99q_CpGs")){
  top99q <- readRDS(here(paste0("gitignore/top99q_CpGs_", variant, ".RDS")))
  top99q_in3layersoverlap_CpGs <- readRDS(here(paste0("gitignore/top99q_in3layersoverlap_CpGs_", variant, ".RDS")))
}

# Method. ClusterProfiler
## 1. Keep CpGs in regions where at least 2 CpGs are in 50bp distance to each other
## 2. annotate with associated genes (in gene body or +/- 10kb from TSS)
## 3. run GO term enrichment with clusterProfiler::enrichGO

minimum_CpG_per_cluster = 2

getGOtop <- function(top){
  
  ## Create universe
  universe <- suppressWarnings(suppressMessages(
    annotateCpGs_txdb(
      clusterCpGs(totalSites, max_gap = 50, min_size = minimum_CpG_per_cluster),
      tss_window = 10000)
  ))
  
  print(paste0("Gene universe contains ", length(universe), " genes"))
  ## "Gene universe contains 32326 genes"
  
  fg_bypass  <- unique(cpg_cluster_count_per_gene(top)$entrez_id)
  fg_wrapper <- annotateCpGs_txdb(clusterCpGs(top, 50, 2), 10000)
  message("Jaccard:")
  print(length(intersect(fg_bypass, fg_wrapper)) / length(union(fg_bypass, fg_wrapper)))  # want ≈ 1
  ## The Jaccard is 1.0 --> the cpg_cluster_count_per_gene counts genes under exactly 
  # the same body∪promoter rule as the annotation wrapper. The CpG-count covariate is valid.
  
  # WGBS-correct control
  res_cpg <- CpG_GO_pipeline_lengthControlled(
    top, universe = universe, min_size = minimum_CpG_per_cluster,
    control_method = "cpg_count", all_sites = totalSites)
  
  # for the sensitivity table, also run the other two
  res_len  <- CpG_GO_pipeline_lengthControlled(top, universe = universe,
                                               control_method = "length")
  
  res_none <- CpG_GO_pipeline_lengthControlled(top, universe = universe,
                                               control_method = "none")
  
  ## cpg_count matching can under-power the protocadherin signal specifically,
  # because the PCDH clusters are so CpG-dense that few comparable genes exist to match them
  # so if adhesion terms weaken here, that's not proof they're artefactual.
  
  print("Direct test of prothocadherin")
  
  pcdh <- GRanges("chr5", IRanges(140710000, 141510000))     # hg38 PCDH clusters
  top_gr <- makeGRfromMyCpGPos(top, "top")
  bg_gr  <- makeGRfromMyCpGPos(totalSites,  "bg")
  obs <- sum(overlapsAny(top_gr, pcdh))
  exp <- length(top_gr) * mean(overlapsAny(bg_gr, pcdh))
  print(c(observed = obs, expected = exp, fold = obs / exp))
  in_top <- sum(overlapsAny(top_gr, pcdh))
  in_bg  <- sum(overlapsAny(bg_gr,  pcdh))
  mat <- matrix(c(in_top, length(top_gr) - in_top,
                  in_bg,  length(bg_gr)  - in_bg), nrow = 2, byrow = TRUE)
  
  message("Fisher test:")
  print(fisher.test(mat, alternative = "greater"))
  
  message("Leave-one-out: does removing the protocadherin cluster drop the terms?")
  # PCDH-cluster entrez IDs (hg38 chr5 ~140.7–141.5 Mb)
  pcdh_region <- GRanges("chr5", IRanges(140710000, 141510000))
  genes_gr <- suppressMessages(genes(TxDb.Hsapiens.UCSC.hg38.knownGene))
  pcdh_entrez <- genes_gr$gene_id[overlapsAny(genes_gr, pcdh_region, ignore.strand = TRUE)]
  
  res_cpg_noPCDH <- CpG_GO_pipeline_lengthControlled(
    top, universe = universe,
    control_method = "cpg_count", all_sites = totalSites,
    exclude_genes = pcdh_entrez)
  
  return(list(res_cpg = res_cpg, res_len = res_len, res_none = res_none,
              res_cpg_noPCDH = res_cpg_noPCDH))
}

## Run the GO pipeline once and cache it (it is slow)
go_rds <- here("gitignore/GO_top99q_CpGs.RDS")
if (!file.exists(go_rds)) {
  GO_top99q_CpGs <- getGOtop(top = top99q_CpGs)
  saveRDS(GO_top99q_CpGs, go_rds)
}
GO_top99q_CpGs <- readRDS(go_rds)

## ---- Table: GO enrichment with CpG-density correction (significant terms) -------
## One row per significant term (BH-adjusted P < 0.05), for each ontology
go_cpg <- rbindlist(lapply(c("BP", "CC", "MF"), function(ont) {
  res <- GO_top99q_CpGs$res_cpg[[ont]]
  if (is.null(res)) return(NULL)
  x <- as.data.table(res@result)[p.adjust < 0.05]
  if (nrow(x) == 0) return(NULL)
  x[, ontology := ont]
  x[, .(ontology, ID, Description, GeneRatio, BgRatio, Count, pvalue, p.adjust)]
}))
setorder(go_cpg, ontology, p.adjust)
go_cpg[, `:=`(pvalue = signif(pvalue, 3), p.adjust = signif(p.adjust, 3))]
go_cpg

## ---- GO table (CpG-density corrected) ----
fwrite(go_cpg, here("B_MultiTissues/dataOut/figures/script04/GO_top1pc_CpGdensityCorrected.csv"))

go_cpg$ontology[go_cpg$ontology %in% "CC"] <- "Cellular component"
go_cpg$ontology[go_cpg$ontology %in% "BP"] <- "Biological process"

## Format pretty
save_gt_table(
  go_cpg,
  file      = here("B_MultiTissues/dataOut/figures/script04/GO_top1pc_CpGdensityCorrected.pdf"),
  group_col = "ontology",                      # BP / CC / MF as row groups
  sci_cols  = c("pvalue", "p.adjust"),
  int_cols  = "Count",
  labels    = list(ID = "GO ID", Description = "GO term",
                   GeneRatio = "Gene ratio", BgRatio = "Background ratio",
                   Count = "N genes", pvalue = "P-value", p.adjust = "Adjusted P (BH)"))

#######ontology######################################
## Save in final folder as table S2 ##
save_gt_table(
  go_cpg,
  file      = here("B_MultiTissues/dataOut/figures/final/supp/TableS2_script04_GO_top1pc_CpGdensityCorrected.pdf"),
  group_col = "ontology",                      # BP / CC / MF as row groups
  sci_cols  = c("pvalue", "p.adjust"),
  int_cols  = "Count",
  labels    = list(ID = "GO ID", Description = "GO term",
                   GeneRatio = "Gene ratio", BgRatio = "Background ratio",
                   Count = "N genes", pvalue = "P-value", p.adjust = "Adjusted P (BH)"))

## If needed, GO plot (this one is too simple, table is sufficient)
# 
# if(!file.exists(here::here(paste0("B_MultiTissues/dataOut/figures/script04/GOplottop1pc.pdf")))){
#   GO_top99q_CpGs <- getGOtop(top = top99q_CpGs)
#   
#   go_dt <- rbindlist(lapply(names(GO_top99q_CpGs)[1:3], function(method) {
#     res <- GO_top99q_CpGs[[method]]
#     rbindlist(lapply(names(res), function(ontology) {
#       if (is.null(res[[ontology]]) || nrow(as.data.frame(res[[ontology]])) == 0)
#         return(NULL)
#       x <- as.data.table(as.data.frame(res[[ontology]]))
#       x[, `:=`(method = method, ontology = ontology)]
#       x
#     }), fill = TRUE)
#   }), fill = TRUE)
#   
#   ## GO plot top 10 terms by ontology
#   go_top <- go_dt[order(p.adjust),
#                   head(.SD, 10), by = .(method, ontology)]
#   
#   go_top[, Description := factor(Description,
#                                  levels = rev(unique(Description)))]
#   
#   go_top$method[go_top$method == "res_none"] <- "no correction"
#   go_top$method[go_top$method == "res_len"] <- "gene-length correction"
#   go_top$method[go_top$method == "res_cpg"] <- "CpG density correction"
#   
#   p <- ggplot(go_top, aes(x = method, y = Description,size = Count,
#                           colour = -log10(p.adjust))) +
#     geom_point() +
#     facet_wrap(~ontology, scales = "free_y", ncol = 2) +
#     scale_colour_viridis_c(option = "plasma") +
#     labs(x = NULL, y = NULL,
#          colour = "-log10 adjusted P",
#          size = "Gene count", title = "GO enrichment comparison") +
#     theme_bw() +
#     theme(axis.text.x = element_text(angle = 45, hjust = 1),
#           axis.text.y = element_text(size = 8))
#   
#   ggplot2::ggsave(
#     filename = here::here(paste0("B_MultiTissues/dataOut/figures/script04/GOplottop1pc.pdf")),
#     plot = p, width = 10, height = 8)
#   ggplot2::ggsave(
#     filename = here::here(paste0("B_MultiTissues/dataOut/figures/script04/GOplottop1pc.png")),
#     plot = p, width = 10, height = 8)
## --> Likely, the broad neurodevelopmental signature is largely a CpG-density artefact, not an ME signal.

# [1] "Direct test of prothocadherin"
# observed   expected       fold 
# 161.000000  99.380074   1.620043 
# Fisher test:
#   
#   Fisher's Exact Test for Count Data
# 
# data:  mat
# p-value = 1.029e-08
# alternative hypothesis: true odds ratio is greater than 1
# 95 percent confidence interval:
#   1.41476     Inf
# sample estimates:
#   odds ratio 
# 1.620519 

# --> top99q CpGs are 1.62× enriched at the PCDH clusters (161 observed vs 99 expected)
# a naive GO enrichment shows a broad neurodevelopmental signature (17 BP terms),
# but this is largely attributable to the higher CpG density of the foreground genes
# (3.7× the universe); after matching the background on per-gene CpG count,
# only homophilic cell-cell adhesion, cell junction organization, and
# negative chemotaxis remain, likely driven by enrichment at the clustered
# protocadherin locus on chr5 (Fisher's exact test OR = 1.62, p < 0.0001), a
# a known systemically-variable ME region.

# terms lost by removing PCDH = attributable to the cluster
bp_with    <- GO_top99q_CpGs$res_cpg$BP@result %>% dplyr::filter(p.adjust < 0.05) %>% dplyr::pull(Description)
bp_without <- GO_top99q_CpGs$res_cpg_noPCDH$BP@result %>% dplyr::filter(p.adjust < 0.05) %>% dplyr::pull(Description)
setdiff(bp_with, bp_without)
# [1] "homophilic cell-cell adhesion"     

cc_with    <- GO_top99q_CpGs$res_cpg$CC@result %>% dplyr::filter(p.adjust < 0.05) %>% dplyr::pull(Description)
cc_without <- GO_top99q_CpGs$res_cpg_noPCDH$CC@result %>% dplyr::filter(p.adjust < 0.05) %>% dplyr::pull(Description)
setdiff(cc_with, cc_without)
# 0

mf_with    <- GO_top99q_CpGs$res_cpg$MF@result %>% dplyr::filter(p.adjust < 0.05) %>% dplyr::pull(Description)
mf_without <- GO_top99q_CpGs$res_cpg_noPCDH$MF@result %>% dplyr::filter(p.adjust < 0.05) %>% dplyr::pull(Description)
setdiff(mf_with, mf_without)
# 0

GO_top99q_CpGs$res_cpg$BP@result %>% 
  dplyr::filter(p.adjust < 0.05)

GO_top99q_CpGs$res_len$BP@result %>% 
  dplyr::filter(p.adjust < 0.05)

GO_top99q_CpGs$res_cpg_noPCDH$BP@result %>% 
  dplyr::filter(p.adjust < 0.05)
# }

## =============================================================================
## KEGG ENRICHMENT — same CpG-density-matched design as the GO block
## =============================================================================

# ## also ran with minimum_CpG_per_cluster <- 2 (in gitignore)
# redoKegg = FALSE
# if (redoKegg == TRUE) {
#   
#   minimum_CpG_per_cluster <- 2
#   
#   # universe = all genes annotated from covered CpGs (entrez), as in GO
#   universe <- annotateCpGs_txdb(
#     clusterCpGs(totalSites, max_gap = 50, min_size = minimum_CpG_per_cluster),
#     tss_window = 10000)
#   
#   # foreground genes (same clustering + annotation as GO)
#   ensg <- annotateCpGs_txdb(clusterCpGs(top99q_CpGs, 50, minimum_CpG_per_cluster), 10000)
#   
#   # CpG-density-matched background (reuse the helper function), then enrichKEGG
#   cpg_count_dt <- cpg_cluster_count_per_gene(totalSites, 50, minimum_CpG_per_cluster, 10000)
#   uni_matched  <- match_universe_by_covariate(ensg, universe, cpg_count_dt, "n_cpg")
#   
#   kk <- enrichKEGG(gene          = as.character(ensg),
#                    universe      = as.character(uni_matched),
#                    organism      = "hsa",
#                    keyType       = "ncbi-geneid",   # entrez ids
#                    pAdjustMethod = "BH",
#                    pvalueCutoff  = 0.05)
#   # translate entrez -> symbol in the geneID column for readable plots
#   setReadable(kk, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
#   # 0 enriched terms found
# }

###########################################
## Compare our results with previous MEs ##
###########################################

if (!file.exists(here("B_MultiTissues/dataOut/figures/script04/CompareWithpreviousMEs.png"))){
  
  ## Display label for Maria's mQTL controls (stats still use "mQTLcontrols")
  lab_ctrl <- "DerakhshanhvCpGs\nmQTLcontrols"
  relab <- function(x) {  # rename the level in a factor/character
    x <- factor(x)
    levels(x)[levels(x) == "mQTLcontrols"] <- lab_ctrl
    x
  }
  
  ## Use the GR object with analyses in the 3 layers
  
  # Fix chromosome names in geomMeanGR (1 -> chr1)
  if (sum(grepl("chr", seqlevels(table3layers_coveredIn3))) == 0){
    seqlevels(table3layers_coveredIn3) <- paste0("chr", seqlevels(table3layers_coveredIn3))
  }
  
  sets <- list(
    mQTLcontrols = makeGRfromMyCpGPos(vec = mQTLcontrols_hg38, setname = "mQTLcontrols"),
    HarrisSIV = HarrisSIV_hg38_GR,
    VanBaakSIV = VanBaakSIV_hg38_GR,
    VanBaakESS = VanBaakESS_hg38_GR,
    KesslerSIV = KesslerSIV_GRanges_hg38,
    GunasekaraCorSIV = corSIV_GRanges_hg38,
    DerakhshanhvCpGs = DerakhshanhvCpGs_hg38_GR
  )
  
  ## Associate a colour to a group
  group_cols <- c(
    "background"         = "#999999",
    "mQTLcontrols"       = "#000000",
    "DerakhshanhvCpGs\nmQTLcontrols" = "#000000",
    "HarrisSIV"          = RColorBrewer::brewer.pal(8, "Set2")[1],
    "KesslerSIV"         = RColorBrewer::brewer.pal(8, "Set2")[2],
    "DerakhshanhvCpGs"   = RColorBrewer::brewer.pal(8, "Set2")[3],
    "GunasekaraCorSIV"   = RColorBrewer::brewer.pal(8, "Set2")[4],
    "VanBaakESS"         = RColorBrewer::brewer.pal(8, "Set2")[5],
    "top 1% hv"             = RColorBrewer::brewer.pal(8, "Set2")[6],## name dep on the plot
    "VanBaakSIV"         = RColorBrewer::brewer.pal(8, "Set2")[7]
  )
  
  # ── shared spacing refinements ───────────────────────────────────────────────
  # Added AFTER each theme_minimal()/theme_classic() so it is not overwritten.
  # Top margin reserves room for the cowplot panel labels; axis-title margins
  # push titles off the tick text.
  spacing <- theme(
    plot.margin  = margin(t = 24, r = 10, b = 12, l = 10),
    axis.title.y = element_text(margin = margin(r = 10)),
    axis.title.x = element_text(margin = margin(t = 10))
  )
  
  # ── ME overlap ────────────────────────────────────────────
  MEsetdt <- make_MEsetdt(sets, GR = table3layers_coveredIn3)
  
  MEsetdt <- na.omit(MEsetdt)
  nrow(MEsetdt) ## 52.253
  
  # Set controls as baseline
  MEsetdt[, ME := relevel(factor(ME), ref = "mQTLcontrols")]
  
  ## Statistical comparisons of alpha between MEs
  fit <- lm(logBF_per_ds ~ ME, data = MEsetdt)
  emm <- emmeans(fit, ~ ME)
  contrasts <- contrast(emm, method = "trt.vs.ctrl", ref = "mQTLcontrols", adjust = "sidak") %>%
    as.data.frame()
  
  contrasts <- contrasts %>%
    mutate(ME = contrast,
           ME_name = sub(" - mQTLcontrols$", "", contrast),   # match colour to the ME group being compared
           lower = estimate - 1.96 * SE,
           upper = estimate + 1.96 * SE)
  
  # after fit/emmeans/contrasts are computed on the original MEsetdt,
  # reorder ME by mean score FOR THE PLOT + relab Derakhshan controls
  MEsetdt_plot <- copy(MEsetdt)
  MEsetdt_plot[, ME := relab(ME)]
  MEsetdt_plot[, ME := forcats::fct_reorder(ME, logBF_per_ds, .fun = median, na.rm = TRUE)]
  
  # recompute N labels on the reordered data (levels now in mean order)
  n_labels <- MEsetdt_plot[, .(n = .N), by = ME]
  y_top    <- max(MEsetdt_plot$logBF_per_ds, na.rm = TRUE)
  
  pMElogBF_per_ds <- ggplot(MEsetdt_plot, aes(x = ME, y = logBF_per_ds)) +
    geom_jitter(aes(colour = ME), size = 3, alpha = .2) +
    geom_violin(aes(colour = ME)) +
    geom_boxplot(aes(colour = ME), width = .1) +
    geom_text(data = n_labels,
              aes(x = ME, y = y_top, label = format(n, big.mark = ",")),
              vjust = -0.4, size = 5.5, fontface = "bold", inherit.aes = FALSE) +
    scale_colour_manual(values = group_cols, name = "CpG set") +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
    theme_minimal(base_size = 14) +
    theme(legend.position = "none", axis.title.x = element_blank()) +
    ylab("Hypervariability score")
  
  contrasts_plot <- contrasts %>%
    mutate(ME_name = forcats::fct_reorder(ME_name, estimate, .desc = TRUE))
  
  pcontrast <- ggplot(contrasts_plot, aes(x = ME_name, y = estimate, colour = ME_name)) +
    geom_point(size = 3) +
    geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.2, linewidth = 1.2) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
    scale_colour_manual(values = group_cols, name = "CpG set") +
    coord_flip() +
    labs(y = "Difference in hypervariability score vs\nDerakhshanhvCpGs mQTLcontrols", x = "") +
    theme_minimal() +
    theme(legend.position = "none")
  
  ## pdecay - legend inside the plot, bottom-left corner
  pdecay <- plot_decay_curve(MEsetdt) +                       # original data, untouched
    scale_colour_manual(values = group_cols, name = "CpG set",
                        labels = function(x) ifelse(x == "mQTLcontrols", lab_ctrl, x))

  # ── Save key objects for S07 ──────────────────────────────────────────────────
  saveRDS(MEsetdt, here(paste0("gitignore/MEsetdt_", variant, ".rds")))
  
  ####################################################################################
  ## Test enrichement of the most likely germ layer-universal hvCpG in previous MEs ##
  ####################################################################################
  if (!exists("listGR")){
    listGR <- list(top99q = makeGRfromMyCpGPos(vec = top99q_CpGs, setname = "top99q"),
                   allButTop99q = makeGRfromMyCpGPos(
                     setdiff(table3layers_coveredIn3$chr_pos, top99q_CpGs), "allButTop99q"))
  }
  
  # ---- Run it (ME sets in putativeME_GR$set will be tested separately)
  res_quadrants <- test_enrichment_quadrants(listGR, putativeME_GR, me_col = "set")
  
  res_quadrants$quadrant[res_quadrants$quadrant %in% "top99q"] <- "top 1% hv"
  res_quadrants$quadrant[res_quadrants$quadrant %in% "allButTop99q"] <- "all but top 1% hv"
  
  # Order quadrants within each facet by log2OR
  res_plot2 <- res_quadrants %>%
    mutate(
      log2OR = log2(odds_ratio),
      signif  = p_adj_BH < 0.05
    ) %>%
    dplyr::group_by(CpG_set) %>%
    mutate(quadrant_ord = reorder(quadrant, log2OR)) %>%
    ungroup()
  
  plot_top99qCpGsEnrichME <- ggplot(res_plot2, aes(x = quadrant_ord, y = log2OR, fill = signif)) +
    geom_col(width = 0.8) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
    scale_fill_manual(values = c("black", "grey")) +
    labs(
      x = NULL,
      y = expression(log[2]~"(odds ratio)"),
      title = "CpG set enrichment in top 1% hypervariable CpGs by group (vs other group)",
      subtitle = "2x2 Fisher's exact test"
    ) +
    facet_wrap(~ CpG_set, scales = "free_x", nrow = 1) +
    theme_classic(base_size = 10) +
    theme(
      axis.text.x = element_text(angle = 30, hjust = 1),
      legend.position = "none" , ## if all significant
      strip.background = element_rect(fill = "white"),
      strip.text = element_text(face = "bold")
    )
  
  ggplot2::ggsave(
    filename = here::here(
      "B_MultiTissues/dataOut/figures/script04/plot_top99qCpGsEnrichME.pdf"),
    plot = plot_top99qCpGsEnrichME, width = 8, height = 6,  dpi = 300, bg = "white")
  ggplot2::ggsave(
    filename = here::here(
      "B_MultiTissues/dataOut/figures/script04/plot_top99qCpGsEnrichME.png"),
    plot = plot_top99qCpGsEnrichME, width = 8, height = 6,  dpi = 300, bg = "white")
  
  ################################################################################
  ## Load SIV plots calculated in fetalSIV folder script (in ing-p5)            ##
  ################################################################################
  
  ## Saved earlier:
  # saveRDS(top99q_CpGs, file = here(paste0("gitignore/top99q_CpGs_", variant, ".RDS"))
  
  ## Then run on ingp5: testFetalSIV_ingp5.R
  
  plots <- readRDS(here("gitignore/intercorrelationSIVfetal_sepSIV.rds"))
  
  # per-group N for panel D
  nD <- as.data.table(plots$interlayer_corr)[, .(n = .N), by = group]
  yD_top <- max(plots$interlayer_corr$interlayer_r, na.rm = TRUE)
  
  ## rename
  renameTop <- function(x){
    levels(x)[levels(x)=="top99q"] <- "top 1% hv"
    levels(x)[levels(x)=="mQTLcontrols"] <- lab_ctrl
    x <- droplevels(x)
  }
  
  plots$interlayer_corr$group <- renameTop(plots$interlayer_corr$group)
  nD$group <- renameTop(nD$group)
  plots$CpG_summary$group <- renameTop(plots$CpG_summary$group)
  plots$binned_summary_boot$group <- renameTop(plots$binned_summary_boot$group)
  
  pinterlayer_corr <- ggplot(plots$interlayer_corr,
                             aes(x = group, y = interlayer_r, group = group, fill = group)) +
    geom_violin(width = 1.4) +
    geom_boxplot(width = 0.3, fill = "white") +
    geom_text(data = nD,
              aes(x = group, y = yD_top, label = format(n, big.mark = ",")),
              vjust = -0.4, size = 5.5, fontface = "bold", inherit.aes = FALSE) +
    scale_fill_manual(values = group_cols) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.1))) +
    theme_minimal(base_size = 14) +
    labs(y = "Mean inter-germ layer correlation\n(Pearson's r)")
  
  pinterindividual_var <- ggplot(plots$CpG_summary, aes(x = interindividual_var, fill = group)) +
    geom_density(alpha = .8)+
    scale_fill_manual(values = group_cols) +
    theme_minimal(base_size = 14) +
    labs(x = "Interindividual variation")
  
  pbinned <- ggplot(plots$binned_summary_boot,
                    aes(x = bin, y = median_r, color = group, fill = group)) +
    geom_point(position = position_dodge(width = 0.5), size = 3) +
    geom_errorbar(
      aes(ymin = low, ymax = high),
      width = 0.2,
      position = position_dodge(width = 0.5)
    ) +
    scale_color_manual(values = group_cols) +
    scale_fill_manual(values = group_cols) +
    theme_minimal(base_size = 14) +
    labs(
      x = "Interindividual variation",
      y = "Inter-germ layer correlation \n(median ± bootstrap CI)"
    )
  
  BASE <- 18
  fig_theme <- theme_minimal(base_size = BASE) +
    theme(
      plot.title   = element_text(size = BASE, hjust = 0, margin = margin(b = 6)),
      axis.title   = element_text(size = BASE),
      axis.text    = element_text(size = BASE - 2),
      legend.title = element_text(size = BASE),
      legend.text  = element_text(size = BASE - 2),
      plot.margin  = margin(t = 20, r = 10, b = 10, l = 10)   # replaces `spacing`
    )
  
  row1 <- plot_grid(
    pMElogBF_per_ds + fig_theme + 
      theme(axis.title.x = element_blank(), 
            legend.position = "none",
            axis.text.x = element_text(angle = 20, hjust = 1)),
    pcontrast + fig_theme + theme(legend.position = "none"),
    ncol = 2, labels = c("A", "B"),
    label_size = 16, label_x = 0, hjust = 0, label_y = 0.98, vjust = 1)
  
  row2 <- plot_grid(pdecay + fig_theme +
                      theme(legend.position = "inside",
                            legend.position.inside = c(.7, .6),
                            legend.justification = c(0, 0),
                            legend.background = element_rect(fill = "white", colour = "black", linewidth = 0.3)),
                    
                    pinterlayer_corr + fig_theme +
                      theme(axis.text.x = element_text(angle = 30, hjust = 1),
                            axis.title.x = element_blank(), legend.position = "none"),
                    ncol = 2, labels = c("C", "D"),
                    label_size = 16, label_x = 0, hjust = 0, label_y = 0.98, vjust = 1)
  
  row3 <- plot_grid(
    pinterindividual_var + fig_theme + labs(fill = "CpG set") ,
    pbinned + fig_theme +
      theme(axis.text.x = element_text(angle = 30, hjust = 1)) +
      labs(colour = "CpG set", fill = "CpG set") ,
    ncol = 2, align = "v", labels = c("E", "F"),
    label_size = 16, label_x = 0, hjust = 0, label_y = 0.98, vjust = 1)
  
  final_plot <- plot_grid(row1, row2, row3, ncol = 1) +
    theme(plot.margin = margin(t = 10, r = 10, b = 10, l = 10))
  
  ## Titles:
  # A. Distribution of the hypervariability score for each CpG set
  # B. Comparison of previous CpG set groups to mQTLcontrols
  # C. Decay curve of hypervariability score per percentile
  # D. Mean inter-germ-layer correlation for each CpG set
  # E. Densities of interindividual variation per CpG (fetal data), by set
  # F. Inter-germ-layer correlation per interindividual variation, binned
  
  ggplot2::ggsave(
    filename = here::here(
      "B_MultiTissues/dataOut/figures/script04/CompareWithpreviousMEs.pdf"),
    plot = final_plot, width = 20, height = 16,  dpi = 300, bg = "white")
  
  #####***************************#####
  ## Save as Figure 5 in "Final" folder
  #####***************************#####
  file.copy(from = here("B_MultiTissues/dataOut/figures/script04/CompareWithpreviousMEs.pdf"),
            to   = here("B_MultiTissues/dataOut/figures/final/Figure5_script04_CompareWithpreviousMEs.pdf"),
            overwrite = TRUE)   # replace the copy if it already exists
  
  ggplot2::ggsave(
    filename = here::here(
      "B_MultiTissues/dataOut/figures/script04/CompareWithpreviousMEs.png"),
    plot = final_plot, width = 20, height = 16,  dpi = 300, bg = "white")
}

############################################################
## How many of each putative ME is actually in the top99q? ##
############################################################

if (!exists("listGR")){
  listGR <- list(top99q = makeGRfromMyCpGPos(vec = top99q_CpGs, setname = "top99q"),
                 allButTop99q = makeGRfromMyCpGPos(
                   setdiff(table3layers_coveredIn3$chr_pos, top99q_CpGs), "allButTop99q"))
}

# Universe of covered CpGs, each already labelled top99q vs not
# (both are single-CpG GRanges built from your covered-in-3 sites)
top_gr  <- listGR$top99q          # top 1% CpGs
rest_gr <- listGR$allButTop99q    # the other 99%

# For each ME set, find which COVERED CpGs fall inside that set's regions,
# then classify those CpGs as top99q or not.
me_sets <- split(putativeME_GR, putativeME_GR$set)

summary_df <- rbindlist(lapply(names(me_sets), function(s) {
  regions <- reduce(me_sets[[s]], ignore.strand = TRUE)   # collapse overlapping regions
  
  # covered CpGs inside this set's regions
  top_in  <- sum(overlapsAny(top_gr,  regions, ignore.strand = TRUE))
  rest_in <- sum(overlapsAny(rest_gr, regions, ignore.strand = TRUE))
  n_cov   <- top_in + rest_in                              # total covered CpGs in the set
  
  data.table(
    set           = s,
    n_cpg_covered = n_cov,                                 # covered CpGs the set overlaps
    n_top99q      = top_in,
    pc_top99q     = if (n_cov) 100 * top_in  / n_cov else NA,
    n_rest        = rest_in,
    pc_rest       = if (n_cov) 100 * rest_in / n_cov else NA
  )
}))

summary_df$set <- as.character(summary_df$set)
summary_df$set[summary_df$set %in% "Gunasekara corSIV"] <- "Gunasekara CoRSIV"

## add fold-enrichment vs the genome-wide top99q rate (baseline ≈ 1%)
baseline <- length(top_gr) / (length(top_gr) + length(rest_gr))   # ~0.01
summary_df[, fold := (pc_top99q / 100) / baseline]

## Save table
fwrite(summary_df, here("B_MultiTissues/dataOut/figures/script04/topCpGsEnrichME_table.csv"))

## Format pretty & save
save_gt_table(
  summary_df %>%
    mutate(across(starts_with("pc_"), ~ scales::percent(.x / 100, accuracy = 0.1)),
           fold = scales::number(fold, accuracy = 0.1, suffix = "×")),
  file     = here("B_MultiTissues/dataOut/figures/script04/topCpGsEnrichME_table.pdf"),
  int_cols = c("n_cpg_covered", "n_top99q", "n_rest"),
  labels   = list(set = "Previously published CpG set", n_cpg_covered = "Covered CpGs in set",
                  n_top99q = "N in top 1% hvCpGs", pc_top99q = "%",
                  n_rest = "N in rest (non-top 1% hvCpGs)", pc_rest = "%",
                   fold = "Fold enrichment"))

######################################
## Save in final folder as table S1 ##
save_gt_table(
  summary_df %>%
    mutate(across(starts_with("pc_"), ~ scales::percent(.x / 100, accuracy = 0.1)),
           fold = scales::number(fold, accuracy = 0.1, suffix = "×")),
  file     = here("B_MultiTissues/dataOut/figures/final/supp/TableS1_script04_topCpGsEnrichME_table.pdf"),
  int_cols = c("n_cpg_covered", "n_top99q", "n_rest"),
  labels   = list(set = "Previously published CpG set", n_cpg_covered = "Covered CpGs in set",
                  n_top99q = "N in top 1% hvCpGs", pc_top99q = "%",
                  n_rest = "N in rest (non-top 1% hvCpGs)", pc_rest = "%",
                  fold = "Fold enrichment"))

#############################################################################
## Are Kessler Season of Conception CpGs enriched in hyper variable sites? ##
#############################################################################

# SoCCpGs_hg38 in prepPreviousSIV.R
if (!file.exists(here("B_MultiTissues/dataOut/figures/script04/SoC_enrichment.pdf"))) {
  
  ## chr-prefixed seqlevels on the covered-CpG object (as elsewhere)
  if (sum(grepl("chr", seqlevels(table3layers_coveredIn3))) == 0)
    seqlevels(table3layers_coveredIn3) <- paste0("chr", seqlevels(table3layers_coveredIn3))
  
  ## GRanges of the sets, on the same covered-in-3 universe
  SoC_GR         <- makeGRfromMyCpGPos(SoCCpGs_hg38,      "Silver SoC")
  ctrl_GR        <- makeGRfromMyCpGPos(mQTLcontrols_hg38, "mQTLcontrols")
  top99q_CpGs_GR <- makeGRfromMyCpGPos(top99q_CpGs,       "top99q")
  bg_only_GR     <- makeGRfromMyCpGPos(
    setdiff(table3layers_coveredIn3dt$chr_pos, top99q_CpGs), "bg_only")
  
  ## ===================== TEST =====================
  ## Are the top 1% hvCpGs over-represented at SoC CpGs vs background?
  ## (same 2x2 overlap logic as the TE / KZFP enrichment tests)
  SoC_fisher <- fisher_test_te(SoC_GR, top99q_CpGs_GR, bg_only_GR,
                               label = "SoC", nameTarget = "top99q")
  print(SoC_fisher$contingency)
  #            in_SoC not_in_SoC
  # top99q          2     202465
  # background    119   20044093
  message(sprintf("SoC enrichment among top1%% hvCpG: OR = %.2f (%.2f-%.2f), p = %.2e",
                  SoC_fisher$odds_ratio, SoC_fisher$conf_low,
                  SoC_fisher$conf_high, SoC_fisher$pvalue))
  # SoC enrichment among top1% hvCpG: OR = 1.66 (0.20-6.14), p = 3.41e-01
  
  ## ===================== Score distribution (for the plot) =====================
  SoCsetdt <- make_MEsetdt(list(mQTLcontrols = ctrl_GR, `Silver SoC` = SoC_GR),
                           GR = table3layers_coveredIn3)
  SoCsetdt <- rbind(SoCsetdt,
                    data.table(logBF_per_ds = table3layers_coveredIn3$logBF_per_ds_allLayers,
                               ME = "background"))
  SoCsetdt <- na.omit(SoCsetdt)
  SoCsetdt[, ME := factor(ME, levels = c("background", "mQTLcontrols", "Silver SoC"))]
  
  ## secondary test on the scores: SoC vs mQTLcontrols
  w <- wilcox.test(logBF_per_ds ~ ME,
                   data = SoCsetdt[ME %in% c("mQTLcontrols", "Silver SoC")])
  
  nlab <- SoCsetdt[, .(n = .N), by = ME][, y := max(SoCsetdt$logBF_per_ds, na.rm = TRUE)]
  cols <- c(background = "#999999", mQTLcontrols = "#000000",
            `Silver SoC` = RColorBrewer::brewer.pal(8, "Set2")[2])
  
  pSoC <- ggplot(SoCsetdt, aes(ME, logBF_per_ds)) +
    geom_violin(aes(colour = ME)) +
    geom_boxplot(aes(colour = ME), width = .1, outlier.size = .3) +
    geom_text(data = nlab, aes(ME, y, label = format(n, big.mark = ",")),
              vjust = -0.4, size = 4, fontface = "bold") +
    scale_colour_manual(values = cols) +
    scale_y_continuous(expand = expansion(mult = c(.05, .12))) +
    theme_minimal(base_size = 14) +
    theme(legend.position = "none", axis.title.x = element_blank()) +
    labs(y = "Hypervariability score",
         title = "Season-of-Conception CpGs (Silver 2022) vs controls",
         subtitle = sprintf(
           "top1%% hvCpG enrichment at SoC: OR = %.2f (%.2f-%.2f), p = %.1e   \n   SoC vs mQTLcontrols: Wilcoxon p = %.1e",
           SoC_fisher$odds_ratio, SoC_fisher$conf_low, SoC_fisher$conf_high,
           SoC_fisher$pvalue, w$p.value))
  
  ggsave(here("B_MultiTissues/dataOut/figures/script04/SoC_enrichment.pdf"),
         pSoC, width = 8, height = 6, dpi = 300, bg = "white")
  ggsave(here("B_MultiTissues/dataOut/figures/script04/SoC_enrichment.png"),
         pSoC, width = 8, height = 6, dpi = 300, bg = "white")
  
  saveRDS(list(SoC_fisher = SoC_fisher, wilcox = w, SoCsetdt = SoCsetdt, plot = pSoC),
          here(paste0("gitignore/SoC_enrichment_", variant, ".RDS")))
}

#####################################################################
## Prepare hv index table for the 687 Kessler et al. candidate MEs ##
#####################################################################

if (!file.exists(here("B_MultiTissues/dataOut/figures/script04/KesslerSIVpercentilehv.csv"))){
  
  KesslerSIV <- readxl::read_excel(here("B_MultiTissues/dataIn/Kessler2018_supTables.xlsx"), sheet = 2, skip = 1)
  
  KesslerSIV_GRanges <- GRanges(
    seqnames = KesslerSIV$Chromosome,
    ranges = IRanges(start = KesslerSIV$`ME start`, 
                     end = KesslerSIV$`ME end`))
  
  ## liftover hg19 -> hg38, keep uniquely mapping regions
  mapped <- liftOver(KesslerSIV_GRanges, chain)
  keep   <- lengths(mapped) == 1
  KesslerSIV_GRanges_hg38 <- unlist(mapped[keep])
  
  ## carry the original hg19 range across as a metadata column
  KesslerSIV_GRanges_hg38$range_hg19 <- as.character(KesslerSIV_GRanges[keep])
  
  rm(mapped, keep, KesslerSIV, KesslerSIV_GRanges)
  
  ## add the hv score percentile
  KesslerSIV_GRanges_hg38$n_CpG           <- 0L
  KesslerSIV_GRanges_hg38$mean_percentile_hv_score <- NA_real_
  
  ov <- findOverlaps(KesslerSIV_GRanges_hg38, table3layers_coveredIn3,
                     ignore.strand = TRUE)   # query = SIV region, subject = CpG
  
  a <- data.table(idx = queryHits(ov),
                  pct = table3layers_coveredIn3$percentile_logBF_per_ds_allLayers[subjectHits(ov)]
  )[, .(n = .N, m = mean(pct)), by = idx]
  
  KesslerSIV_GRanges_hg38$n_CpG[a$idx]           <- a$n
  KesslerSIV_GRanges_hg38$mean_percentile_hv_score[a$idx] <- round(a$m,1)
  
  sum(!is.na(KesslerSIV_GRanges_hg38$mean_percentile_hv_score)) # 351 regions with a value
  
  write.csv(KesslerSIV_GRanges_hg38,
            here("B_MultiTissues/dataOut/figures/script04/KesslerSIVpercentilehv.csv"), 
            row.names = F)
}

######################################################################
## Check enrichement of telomeres and centromeres for high geomMean ##
######################################################################

# Centromeres (from cytoBand - acen bands)
# wget -qO- https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBand.txt.gz \
# | zcat | awk '$5=="acen"' > centromeres_hg38.bed

# getEnrichCentroTelo()
# ── Centromere ──
# top-1% hvCpGs in region:      3541 / 202493 (1.75%) 
# Background in region:  187333 / 20249285 (0.93%) 
# Fold enrichment:       1.88 
# Fisher p (one-sided):  3.042885e-257 
# Odds ratio:            1.91 
# 
# ── Subtelomere (1Mb) ──
# top-1% hvCpGs in region:      3841 / 202493 (1.9%) 
# Background in region:  417914 / 20249285 (2.06%) 
# Fold enrichment:       0.92 
# Fisher p (one-sided):  1 
# Odds ratio:            0.92 

########################################
## Exploratory test of specific genes ##
########################################

## https://www.nature.com/articles/s42255-026-01617-6
# Hnf1α: chr12  120978543 - 121002512
# Thra: chr 17 40062193 - 40093867 
# Pdk4: chr 7 95583499 - 95596516

# ## genes already in hg38
# genes <- GRanges(
#   seqnames = c("chr12", "chr17", "chr7"),
#   ranges   = IRanges(start = c(120978543, 40062193, 95583499),
#                      end   = c(121002512, 40093867, 95596516)),
#   gene     = c("Hnf1a", "Thra", "Pdk4"))
# 
# ## overlap with the CpG table and average the percentile per gene
# ov <- findOverlaps(genes, table3layers_coveredIn3, ignore.strand = TRUE)
# dt <- data.table(
#   gene = genes$gene[queryHits(ov)],
#   pct  = table3layers_coveredIn3$percentile_logBF_per_ds_allLayers[subjectHits(ov)])
# 
# res <- dt[, .(n_CpG = .N,
#               mean_percentile   = mean(pct),
# median_percentile = median(pct)), by = gene]

##############################################################################################################
## Detect if there are regions of x contiguous (<50bp) CpGs or more in each genes with a percentile above y ##
##############################################################################################################

# ## parameters
# y      <- 90    # percentile threshold (keep CpGs strictly above this)
# x      <- 3     # minimum CpGs in a cluster
# maxgap <- 50    # consecutive high CpGs must be < maxgap bp apart
# 
# ## 1. CpGs inside each gene, tagged with gene + position + percentile
# ov  <- findOverlaps(genes, table3layers_coveredIn3, ignore.strand = TRUE)
# cpg <- data.table(
#   gene = genes$gene[queryHits(ov)],
#   chr  = as.character(seqnames(table3layers_coveredIn3))[subjectHits(ov)],
#   pos  = start(table3layers_coveredIn3)[subjectHits(ov)],
#   pct  = table3layers_coveredIn3$percentile_logBF_per_ds_allLayers[subjectHits(ov)])
# 
# ## 2. keep high CpGs, cluster by <maxgap spacing within each gene
# hi <- cpg[pct > y]
# setorder(hi, gene, pos)
# hi[, gap   := pos - data.table::shift(pos), by = gene]
# hi[, clust := cumsum(is.na(gap) | gap >= maxgap), by = gene]
# 
# ## 3. summarise each cluster, keep those with >= x CpGs
# clusters <- hi[, .(n_CpG    = .N,
#                    start    = min(pos),
#                    end      = max(pos),
#                    span_bp  = max(pos) - min(pos),
#                    mean_pct = mean(pct)), by = .(gene, chr, clust)]
# clusters_pass <- clusters[n_CpG >= x]
# clusters_pass[]        # the actual high-density regions, with coordinates
# 
# ## 4. per-gene yes/no answer
# res <- clusters_pass[, .(has_cluster      = TRUE,
#                          n_clusters       = .N,
#                          max_cluster_size = max(n_CpG)), by = gene]
# res <- res[data.table(gene = genes$gene), on = "gene"]
# res[is.na(has_cluster), `:=`(has_cluster = FALSE, n_clusters = 0L, max_cluster_size = 0L)]
# res[]
