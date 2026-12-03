#!/bin/bash
#SBATCH --job-name=eur_42
#SBATCH --partition=cu
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --mem=40G
#SBATCH --output=/data2/projects/bioinfo/shzhang/As/04EUR_mr/05_40cpg_mr/logs/run_v3.out
#SBATCH --error=/data2/projects/bioinfo/shzhang/As/04EUR_mr/05_40cpg_mr/logs/run_v3.err

/home/yjiang/miniconda3/envs/R/bin/Rscript --vanilla /data2/projects/bioinfo/shzhang/As/04EUR_mr/05_40cpg_mr/run_40cpg_mr_v3.R
