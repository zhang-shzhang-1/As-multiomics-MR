#!/bin/bash
#SBATCH --job-name=coloc.bbj
#SBATCH --mail-user=15372439346@163.com
#SBATCH --mail-type=FAIL
#SBATCH --partition=cu
#SBATCH --ntasks=15 # number of CPUs for each task
#SBATCH --time=120:00:00
#SBATCH --mem=150G
#SBATCH --array=1-22%6
#SBATCH --output=log/slurm.coloc.%A_%a.out
#SBATCH --error=log/slurm.coloc.%A_%a.out

echo "SLURM_JOBID: " $SLURM_JOBID
echo "SLURM_JOB_NAME: " $SLURM_JOB_NAME
echo "SLURM_ARRAY_TASK_ID: " $SLURM_ARRAY_TASK_ID

date

/home/yjiang/miniconda3/envs/R/bin/Rscript /data2/projects/bioinfo/shzhang/As/01EAS_coloc/run.coloc.R $SLURM_ARRAY_TASK_ID 15 $cohort

date

