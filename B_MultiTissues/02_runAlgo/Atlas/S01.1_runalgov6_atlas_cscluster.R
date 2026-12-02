#!/usr/bin/env Rscript

## Load hyperVarMeth (installed in my CS HPC home R.4.2 directory)
library(hyperVarMeth)
#####################

args <- commandArgs(trailingOnly = TRUE)

analysis <- args[1] 
task_id <- as.integer(args[2]) ## which task on the array
chunk_size <- as.integer(args[3]) ## what is the size of the chunk per array task
batch_size <- as.integer(args[4]) ## how many CpGs are loaded at once
p0 <- as.numeric(args[5])
p1 <- as.numeric(args[6])
minind <- as.numeric(args[7]) ## set to 3 for non pairs
data_suffix <- ifelse(length(args) >= 8, args[8], "")          # "_noSNP" | "_noSNPnoSDASM" | "_noFilter"
res_subdir  <- ifelse(length(args) >= 9, args[9], "SNPrm")     # "SNPrm"  | "SNP_SDASMrm"    | "noFilter"

# data: output_<analysis><suffix>   (e.g. output_13_meso  OR  output_13_meso_noSDASM)
data_dir <- file.path("/SAN/ghlab/epigen/Alice/hvCpG_project/data/WGBS_human/AtlasLoyfer",
                      paste0("output_", analysis, data_suffix))

# results: .../Atlas/<res_subdir>/<analysis>
res_dir <- file.path("/SAN/ghlab/epigen/Alice/hvCpG_project/code/2024_hvCpG/B_MultiTissues/resultsDir_gitIgnored/Atlas",
                     res_subdir, analysis) ## NB non gitted, too heavy!

## Run on CpGs which are covered
cpg_names <- rhdf5::h5read(file.path(data_dir, "all_matrix_noscale.h5"), "cpg_names")

## Batch
start_idx <- (task_id - 1) * chunk_size + 1
end_idx <- min(task_id * chunk_size, length(cpg_names))

if (start_idx > length(cpg_names)) {
  stop("Start index beyond end of CpG list.")
}

subset_cpgs <- cpg_names[start_idx:end_idx]

# Output directory
result_dir <- sprintf(file.path(res_dir, "Atlas_batch%03d"), task_id)

dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)

message(paste0("If new, results will be saved in dir: ", result_dir))

## Run
myNthreads <- as.numeric(Sys.getenv("NSLOTS", unset = "1"))  # Use all cores

message(paste0("Run algo with p0=", p0, " and p1=", p1, ":"))

system.time(hyperVarMeth::runAndSave_fast(
    analysis = analysis,
    cpg_names_vec = subset_cpgs,
    dataDir = data_dir,
    resultDir = result_dir,
    NCORES = myNthreads,
    p0 = p0,
    p1 = p1,
    batch_size = batch_size,
    minind = minind)
    )
