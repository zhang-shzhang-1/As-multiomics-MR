#!/bin/bash
#SBATCH --job-name=target_ov
#SBATCH --partition=cu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=30G
#SBATCH --output=/data2/projects/bioinfo/shzhang/As/03EUR_coloc/logs/target_ov.out

/home/yjiang/miniconda3/envs/R/bin/Rscript --vanilla - << 'R_EOF'
suppressPackageStartupMessages({ library(data.table); library(dplyr) })

targets_450 <- fread("/data2/projects/bioinfo/shzhang/As/03EUR_coloc/eur_450K_cpgs.txt", header=FALSE)$V1
targets_epic <- fread("/data2/projects/bioinfo/shzhang/As/03EUR_coloc/eur_EPIC_cpgs.txt", header=FALSE)$V1

gwas_file <- "/data2/projects/bioinfo/shzhang/COLOCMR/eur_validation/strategy1b/tmp_data/Asthma_Bothsex_eur_inv_var_meta_GBMI_052021_nbbkgt1.txt.gz"

cat("=== 严格检查 339/396 个目标 CpG 的 mQTL 与 GWAS 交集 ===\n")

# 450K 检查
cat("\n【450K 平台 (339个目标)】\n")
mqtl_450_total <- 0
intersect_450_total <- 0
hit_cpg_450 <- 0

for(chr in 1:22) {
    f <- paste0("/data2/projects/bioinfo/yjiang/database/mqtl.ng2021.min.GoDMC/hg38.fixref.assoc_meta_snp.fix-effect.chr", chr)
    if(!file.exists(f)) next
    
    # 仅保留目标名单
    mqtl <- fread(f, select=c("Marker.hg38","CpG","cistrans"), data.table=FALSE)
    mqtl <- mqtl[mqtl$CpG %in% targets_450 & mqtl$cistrans == "cis", ]
    if(nrow(mqtl) == 0) next
    
    mqtl_snps <- unique(mqtl$Marker.hg38)
    mqtl_450_total <- mqtl_450_total + length(mqtl_snps)
    
    # 读取该染色体的 GWAS
    cmd <- paste0("zcat ", gwas_file, " | awk -v c=", chr, " 'NR==1 || $1==c'")
    gwas_dt <- fread(cmd=cmd, select=c("#CHR","POS","REF","ALT"), data.table=FALSE)
    gwas_snps <- unique(paste(gwas_dt$"#CHR", gwas_dt$POS, gwas_dt$REF, gwas_dt$ALT, sep=":"))
    
    # 算交集
    overlap <- intersect(mqtl_snps, gwas_snps)
    intersect_450_total <- intersect_450_total + length(overlap)
    
    # 算有多少个目标 CpG 真正有交集
    if(length(overlap) > 0) {
        hit_cpgs_chr <- unique(mqtl$CpG[mqtl$Marker.hg38 %in% overlap])
        hit_cpg_450 <- hit_cpg_450 + length(hit_cpgs_chr)
    }
}
cat("目标 CpG 提取出的 mQTL SNP 总数:", mqtl_450_total, "\n")
cat("与 GWAS 交集后的 SNP 总数:", intersect_450_total, "\n")
cat("真正有交集 SNP 的目标 CpG 数量:", hit_cpg_450, " (预期 235)\n")


# EPIC 检查
cat("\n【EPIC 平台 (396个目标)】\n")
mqtl_epic_total <- 0
intersect_epic_total <- 0
hit_cpg_epic <- 0

for(chr in 1:22) {
    f <- paste0("/data2/projects/bioinfo/yjiang/database/mqtl.gb2023.EUR_EPIC/hg38.fixref.meQTL_full.chr", chr)
    if(!file.exists(f)) next
    
    mqtl <- fread(f, select=c("SNP.hg38","CpG","cistrans"), data.table=FALSE)
    mqtl <- mqtl[mqtl$CpG %in% targets_epic & mqtl$cistrans == "cis", ]
    if(nrow(mqtl) == 0) next
    
    mqtl_snps <- unique(mqtl$SNP.hg38)
    mqtl_epic_total <- mqtl_epic_total + length(mqtl_snps)
    
    cmd <- paste0("zcat ", gwas_file, " | awk -v c=", chr, " 'NR==1 || $1==c'")
    gwas_dt <- fread(cmd=cmd, select=c("#CHR","POS","REF","ALT"), data.table=FALSE)
    gwas_snps <- unique(paste(gwas_dt$"#CHR", gwas_dt$POS, gwas_dt$REF, gwas_dt$ALT, sep=":"))
    
    overlap <- intersect(mqtl_snps, gwas_snps)
    intersect_epic_total <- intersect_epic_total + length(overlap)
    
    if(length(overlap) > 0) {
        hit_cpgs_chr <- unique(mqtl$CpG[mqtl$SNP.hg38 %in% overlap])
        hit_cpg_epic <- hit_cpg_epic + length(hit_cpgs_chr)
    }
}
cat("目标 CpG 提取出的 mQTL SNP 总数:", mqtl_epic_total, "\n")
cat("与 GWAS 交集后的 SNP 总数:", intersect_epic_total, "\n")
cat("真正有交集 SNP 的目标 CpG 数量:", hit_cpg_epic, " (预期 196)\n")

R_EOF
