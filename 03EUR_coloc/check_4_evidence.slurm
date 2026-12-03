#!/bin/bash
#SBATCH --job-name=check_4_ev
#SBATCH --partition=cu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=30G
#SBATCH --output=/data2/projects/bioinfo/shzhang/As/03EUR_coloc/logs/check_4_ev.out

/home/yjiang/miniconda3/envs/R/bin/Rscript --vanilla - << 'R_EOF'
suppressPackageStartupMessages({ library(data.table); library(dplyr) })

targets_450 <- c("cg22792660", "cg27423177")
targets_epic <- c("cg04674734", "cg10971669")

cat("========== 450K 平台数据探查 ==========\n")
for(cg in targets_450) {
    cat("\n--- CpG:", cg, "---\n")
    cmd_find <- paste0("grep -l -w '", cg, "' /data2/projects/bioinfo/yjiang/database/mqtl.ng2021.min.GoDMC/hg38.fixref.assoc_meta_snp.fix-effect.chr* 2>/dev/null")
    f <- system(cmd_find, intern=TRUE)[1]
    if(is.na(f)) { cat("mQTL 中完全无此 CpG！\n"); next }
    chr <- sub(".*chr", "", f)
    cat("存在于染色体:", chr, "\n")
    
    mqtl <- fread(f, select=c("Marker.hg38","CpG","CpG_start","beta","se","pval","cistrans","freq_a1"))
    setnames(mqtl, old=c("Marker.hg38","CpG_start","beta","se","pval","freq_a1"), new=c("SNP","Cpos","Beta","SE","Pval","MAF_orig"))
    mqtl <- mqtl[CpG == cg & cistrans=="cis"]
    cat("1. mQTL 里该 CpG 的 SNP 数量:", nrow(mqtl), "\n")
    if(nrow(mqtl) > 0) {
        cat("   mQTL 的 SNP 示例 (前3个):", paste(head(mqtl$SNP, 3), collapse=", "), "\n")
        Cpos <- mqtl$Cpos[1]
        cat("   mQTL 记录的 CpG 物理位置 (Cpos):", Cpos, "\n")
        
        temp_gwas <- paste0("/tmp/gwas_godmc_chr", chr, ".txt")
        gwas_file <- "/data2/projects/bioinfo/shzhang/COLOCMR/eur_validation/strategy1b/tmp_data/Asthma_Bothsex_eur_inv_var_meta_GBMI_052021_nbbkgt1.txt.gz"
        cmd <- paste0("zcat ", gwas_file, " | awk -v c=", chr, " 'NR==1 || $1==c' > ", temp_gwas)
        system(cmd)
        gwas_dt <- fread(temp_gwas, select=c("#CHR","POS","REF","ALT"))
        setnames(gwas_dt, old=c("#CHR","POS","REF","ALT"), new=c("CHR","pos","REF","ALT"))
        
        cat("2. 该染色体 GWAS 总 SNP 数量:", nrow(gwas_dt), "\n")
        gwas0 <- gwas_dt[pos >= Cpos-1e6 & pos <= Cpos+1e6]
        cat("3. 在 Cpos ± 1Mb 窗口内，GWAS 的 SNP 数量:", nrow(gwas0), "\n")
        
        if(nrow(gwas0) > 0) {
            cat("   窗口 GWAS 的 SNP 示例:", paste(head(paste(gwas0$CHR, gwas0$pos, sep=":"), 3), collapse=", "), "\n")
        }
        file.remove(temp_gwas)
    }
}
R_EOF
