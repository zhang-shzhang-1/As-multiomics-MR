#!/bin/bash
#SBATCH --job-name=anno
#SBATCH --partition=cu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=30G
#SBATCH --output=/data2/projects/bioinfo/shzhang/As/04EUR_mr/05_40cpg_mr/logs/anno.out

/home/yjiang/miniconda3/envs/R/bin/Rscript --vanilla - << 'R_EOF'
suppressPackageStartupMessages({
  library(data.table)
  if (!require("IlluminaHumanMethylation450kanno.ilmn12.hg19", quietly = TRUE) ||
      !require("IlluminaHumanMethylationEPICanno.ilm10b4.hg19", quietly = TRUE)) {
    stop("缺少注释包，请先运行: BiocManager::install(...)")
  }
  library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
  library(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
})

BASE_DIR <- "/data2/projects/bioinfo/shzhang/As/04EUR_mr/05_40cpg_mr"
res <- fread(file.path(BASE_DIR, "03_mr_res/ULTIMATE_37_cross_population_table.tsv"), data.table=FALSE)
target_cpgs <- res$CpG

cat("正在提取 450K 注释信息...\n")
anno_450 <- getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19)

cat("正在提取 EPIC 注释信息...\n")
anno_epic <- getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)

cols <- c("Name", "chr", "pos", "UCSC_RefGene_Name", "UCSC_RefGene_Group", "Relation_to_Island")
anno_450_sub <- as.data.frame(anno_450[anno_450$Name %in% target_cpgs, cols])
anno_epic_sub <- as.data.frame(anno_epic[anno_epic$Name %in% target_cpgs, cols])

anno_all <- rbind(anno_450_sub, anno_epic_sub)
anno_all <- anno_all[!duplicated(anno_all$Name), ]

cat("找到注释的 CpG 数量:", nrow(anno_all), " / ", length(target_cpgs), "\n")

final_table <- merge(res, anno_all, by.x="CpG", by.y="Name", all.x=TRUE)
final_table$chr <- as.numeric(gsub("chr", "", final_table$chr))

out_file <- file.path(BASE_DIR, "03_mr_res/ULTIMATE_37_annotated.tsv")
fwrite(final_table, out_file, sep="\t", quote=FALSE, na="NA")

cat("\n注释合并完成！最终表格已保存至:\n", out_file, "\n")
R_EOF
