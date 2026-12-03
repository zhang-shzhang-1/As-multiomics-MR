#!/bin/bash
#SBATCH -J locuszoom_fast
#SBATCH -p cu
#SBATCH -N 1
#SBATCH -n 12
#SBATCH --mem=16G
#SBATCH -t 02:00:00
#SBATCH -o /data2/projects/bioinfo/shzhang/As/07LocusZoom/locuszoom_%j.out
#SBATCH -e /data2/projects/bioinfo/shzhang/As/07LocusZoom/locuszoom_%j.err

cd /data2/projects/bioinfo/shzhang/As/07LocusZoom
RBIN="/home/yjiang/miniconda3/envs/R/bin/Rscript"

$RBIN --vanilla step1_extract_rawP.R && \
$RBIN --vanilla step2_calc_LD.R && \
$RBIN --vanilla run_all_perfect.R
