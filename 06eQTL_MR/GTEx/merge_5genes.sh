#!/bin/bash
#SBATCH -J merge_5g
#SBATCH -p cu
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --mem=4G
#SBATCH -t 01:00:00
#SBATCH -o /data2/projects/bioinfo/shzhang/As/06eQTL_MR/GTEx/merge_5g_%j.out
#SBATCH -e /data2/projects/bioinfo/shzhang/As/06eQTL_MR/GTEx/merge_5g_%j.err

cd /data2/projects/bioinfo/shzhang/As/06eQTL_MR/GTEx
/home/yjiang/miniconda3/envs/R/bin/Rscript --vanilla merge_5genes_rsid.R
