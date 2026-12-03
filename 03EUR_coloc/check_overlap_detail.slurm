#!/bin/bash
#SBATCH --job-name=overlap_det
#SBATCH --partition=cu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=40G
#SBATCH --output=/data2/projects/bioinfo/shzhang/As/03EUR_coloc/logs/overlap_det.out

/home/yjiang/miniconda3/envs/R/bin/Rscript --vanilla - << 'R_EOF'
suppressPackageStartupMessages(library(data.table))
options(warn = 1)

cat("=== 深度探查 cis-mQTL 与 GWAS 的交集 ===\n")

targets_450 <- fread("/data2/projects/bioinfo/shzhang/As/03EUR_coloc/eur_450K_cpgs.txt", header=FALSE)$V1
targets_epic <- fread("/data2/projects/bioinfo/shzhang/As/03EUR_coloc/eur_EPIC_cpgs.txt", header=FALSE)$V1

gwas_file <- "/data2/projects/bioinfo/shzhang/COLOCMR/eur_validation/strategy1b/tmp_data/Asthma_Bothsex_eur_inv_var_meta_GBMI_052021_nbbkgt1.txt.gz"

# 函数：计算指定平台在特定染色体上的重叠
check_platform <- function(platform_name, mqtl_dir, mqtl_prefix, cpgs, cpg_col, snp_col, maf_col, chr) {
    f <- paste0(mqtl_dir, "/", mqtl_prefix, chr)
    if(!file.exists(f)) return(NULL)
    
    # 1. 读取 mQTL，并且只保留目标 CpG
    mqtl <- fread(f, data.table=FALSE)
    mqtl <- mqtl[mqtl[[cpg_col]] %in% cpgs & mqtl$cistrans == "cis", ]
    if(nrow(mqtl) == 0) return(NULL)
    
    mqtl_snps <- unique(mqtl[[snp_col]])
    
    # 2. 读取 GWAS 并提取该染色体所有 SNP
    cmd <- paste0("zcat ", gwas_file, " | awk -v c=", chr, " 'NR==1 || $1==c'")
    gwas_dt <- fread(cmd=cmd, select=c("#CHR","POS","REF","ALT"), data.table=FALSE)
    gwas_dt$SNP <- paste(gwas_dt$"#CHR", gwas_dt$POS, gwas_dt$REF, gwas_dt$ALT, sep=":")
    gwas_snps <- unique(gwas_dt$SNP)
    
    # 3. 算交集
    overlap <- intersect(mqtl_snps, gwas_snps)
    
    cat(sprintf("\n【%s - chr%s】\n", platform_name, chr))
    cat(sprintf("  - cis-mQTL SNP 数: %d\n", length(mqtl_snps)))
    cat(sprintf("  - GWAS 染色体 SNP 数: %d\n", length(gwas_snps)))
    cat(sprintf("  - 两者交集 SNP 数: %d\n", length(overlap)))
}

# 循环 1-22 号染色体
total_450_mqtl <- 0
total_450_gwas <- 0
total_450_overlap <- 0

total_epic_mqtl <- 0
total_epic_gwas <- 0
total_epic_overlap <- 0

for(chr in 1:22) {
    # 检查 450K
    res_450 <- check_platform("450K", "/data2/projects/bioinfo/yjiang/database/mqtl.ng2021.min.GoDMC", 
                              "hg38.fixref.assoc_meta_snp.fix-effect.chr", 
                              targets_450, 4, 1, 12, chr) # 450K: CpG在第4列, SNP在第1列
    
    # 检查 EPIC
    res_epic <- check_platform("EPIC", "/data2/projects/bioinfo/yjiang/database/mqtl.gb2023.EUR_EPIC", 
                               "hg38.fixref.meQTL_full.chr", 
                               targets_epic, 5, 1, 13, chr) # EPIC: CpG在第5列, SNP在第1列
}

cat("\n=== 全部检查完毕 ===\n")
R_EOF
