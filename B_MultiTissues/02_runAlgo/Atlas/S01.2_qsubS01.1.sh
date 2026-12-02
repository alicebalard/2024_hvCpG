#!/bin/bash
#$ -N runalgo_atlas
#$ -S /bin/bash
#$ -pe smp 5 
#$ -l tmem=5G
#$ -l h_vmem=5G
#$ -l h_rt=50:00:00
#$ -wd /SAN/ghlab/epigen/Alice/hvCpG_project/code/2024_hvCpG/logs
#$ -R y
#$ -t 1-120 ## to accomodate also tests with more CpGs covered

## How to submit to run all cases:
## qsub -v VARIANT=noSNP        S01.2_qsubS01.1.sh
## qsub -v VARIANT=noSNPnoSDASM S01.2_qsubS01.1.sh
## qsub -v VARIANT=noFilter     S01.2_qsubS01.1.sh

# ---- Config ----
CHUNK_SIZE=250000 ## what is the size of the chunk per array task
BATCH_SIZE=5000 ## how many CpGs are loaded at once
RSCRIPT="/SAN/ghlab/epigen/Alice/hvCpG_project/code/2024_hvCpG/B_MultiTissues/02_runAlgo/Atlas/S01.1_runalgov6_atlas_cscluster.R"

echo "**** Job $JOB_NAME.$SGE_TASK_ID started at $(date) ****"

# ---- run variant: set via  qsub -v VARIANT=...  (default noSNPnoSDASM) ----
VARIANT="${VARIANT:-noSNPnoSDASM}"     # one of: noSNP | noSNPnoSDASM | noFilter

case "$VARIANT" in
  noSNP)                               # SNPs removed  (prep folders output_*_noSNP)
    DATA_SUFFIX="_noSNP";        RES_SUBDIR="SNPrm"
    ANALYSES=("atlas_general" "12_endo" "13_meso" "14_ecto") ;;
  noSNPnoSDASM)                        # SNPs + SD-ASM removed
    DATA_SUFFIX="_noSNPnoSDASM"; RES_SUBDIR="SNP_SDASMrm"
    ANALYSES=("atlas_general" "02_rmMultSamples" "12_endo" "12_2_endo6gp" "13_meso" "13_2_meso6gp" "14_ecto") ;;
  noFilter)                            # nothing removed
    DATA_SUFFIX="_noFilter";     RES_SUBDIR="noFilter"
    ANALYSES=("atlas_general" "12_endo" "13_meso" "14_ecto") ;;
  *) echo "ERROR: VARIANT must be noSNP|noSNPnoSDASM|noFilter (got '$VARIANT')" >&2; exit 1 ;;
esac

P0=0.80
P1=0.65
MININD=3

for ANALYSIS in "${ANALYSES[@]}"; do
    echo "[INFO] Running variant=$VARIANT analysis=$ANALYSIS"
    Rscript "$RSCRIPT" "$ANALYSIS" "$SGE_TASK_ID" "$CHUNK_SIZE" "$BATCH_SIZE" "$P0" "$P1" "$MININD" "$DATA_SUFFIX" "$RES_SUBDIR"
done

echo "**** Job $JOB_NAME.$SGE_TASK_ID finished at $(date) ****"
