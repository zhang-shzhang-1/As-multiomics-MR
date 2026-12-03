#!/bin/bash
#SBATCH -J gtex_mr5
#SBATCH -p cu
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --mem=16G
#SBATCH -t 12:00:00
#SBATCH -o /data2/projects/bioinfo/shzhang/As/06eQTL_MR/GTEx/GTEx_MR_%j.out
#SBATCH -e /data2/projects/bioinfo/shzhang/As/06eQTL_MR/GTEx/GTEx_MR_%j.err

cd /data2/projects/bioinfo/shzhang/As/06eQTL_MR/GTEx
/home/yjiang/miniconda3/envs/R/bin/Rscript --vanilla run_GTEx_MR.R
