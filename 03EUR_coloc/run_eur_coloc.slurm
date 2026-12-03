#!/bin/bash
#SBATCH --job-name=eur_coloc
#SBATCH --partition=cu
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --mem=30G
#SBATCH --array=1-22
#SBATCH --output=/data2/projects/bioinfo/shzhang/As/03EUR_coloc/logs/eur_coloc_%a.out

/home/yjiang/miniconda3/envs/R/bin/Rscript /data2/projects/bioinfo/shzhang/As/03EUR_coloc/run.coloc.godmc.GBMI.R $SLURM_ARRAY_TASK_ID 4
/home/yjiang/miniconda3/envs/R/bin/Rscript /data2/projects/bioinfo/shzhang/As/03EUR_coloc/run.coloc.epic.GBMI.R $SLURM_ARRAY_TASK_ID 4
