#!/bin/bash
#SBATCH --job-name=check_4
#SBATCH --partition=cu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=30G
#SBATCH --output=/data2/projects/bioinfo/shzhang/As/03EUR_coloc/logs/check_4.out

/home/yjiang/miniconda3/envs/R/bin/Rscript --vanilla - << 'R_EOF'
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(coloc))

targets_450 <- c("cg22792660", "cg27423177")
targets_epic <- c("cg04674734", "cg10971669")

# 测试 450K
for(cg in targets_450) {
    cat("\n================ 450K CpG:", cg, "================\n")
    # 找它在哪个染色体
    cmd_find <- paste0("grep -l -w '", cg, "' /data2/projects/bioinfo/yjiang/database/mqtl.ng2021.min.GoDMC/hg38.fixref.assoc_meta_snp.fix-effect.chr* 2>/dev/null")
    f <- system(cmd_find, intern=TRUE)[1]
    if(is.na(f)) { cat("找不到暴露文件\n"); next }
    chr <- sub(".*chr", "", f)
    
    mqtl <- fread(f, select=c("Marker.hg38","CpG","CpG_start","beta","se","pval","cistrans","freq_a1"))
    setnames(mqtl, old=c("Marker.hg38","CpG_start","beta","se","pval","freq_a1"), new=c("SNP","Cpos","Beta","SE","Pval","MAF_orig"))
    mqtl <- mqtl[CpG == cg & cistrans=="cis"]
    mqtl[is.na(Beta), Beta:=0][is.na(SE), SE:=1]
    mqtl[, MAF := ifelse(MAF_orig>0.5, 1-MAF_orig, MAF_orig)]
    
    temp_gwas <- paste0("/tmp/gwas_godmc_chr", chr, ".txt")
    gwas_file <- "/data2/projects/bioinfo/shzhang/COLOCMR/eur_validation/strategy1b/tmp_data/Asthma_Bothsex_eur_inv_var_meta_GBMI_052021_nbbkgt1.txt.gz"
    cmd <- paste0("zcat ", gwas_file, " | awk -v c=", chr, " 'NR==1 || $1==c' > ", temp_gwas)
    system(cmd)
    gwas_dt <- fread(temp_gwas, select=c("#CHR","POS","REF","ALT","all_meta_AF","inv_var_meta_beta","inv_var_meta_sebeta","inv_var_meta_p","N_case","N_ctrl"))
    setnames(gwas_dt, old=c("#CHR","POS","REF","ALT","all_meta_AF","inv_var_meta_beta","inv_var_meta_sebeta","inv_var_meta_p","N_case","N_ctrl"), new=c("CHR","pos","REF","ALT","freq","b","se","p","ncase","nctrl"))
    gwas_dt[, SNP := paste(CHR, pos, REF, ALT, sep=":")]
    gwas_dt[, n := ncase + nctrl]
    gwas_dt[, MAF := ifelse(freq>0.5, 1-freq, freq)]
    
    Cpos <- mqtl$Cpos[1]
    gwas0 <- gwas_dt[pos >= Cpos-1e6 & pos <= Cpos+1e6]
    cat("窗口 GWAS SNP 数:", nrow(gwas0), "\n")
    cat("暴露 SNP 数:", nrow(mqtl), "\n")
    
    missing_snps <- setdiff(gwas0$SNP, mqtl$SNP)
    if(length(missing_snps) > 0) {
        imputed_mqtl <- gwas0[SNP %in% missing_snps, .(SNP, MAF)]
        imputed_mqtl[, c("Cpos","Beta","SE","Pval") := .(Cpos, 0, 1, 1)]
        mqtl <- rbind(mqtl, imputed_mqtl, fill=TRUE)
    }
    
    gwasfmt <- data.frame(pvalues=gwas0$p, N=gwas0$n, MAF=gwas0$MAF, beta=gwas0$b, varbeta=gwas0$se^2, type="cc", snp=gwas0$SNP)
    gwasfmt <- gwasfmt[!is.na(gwasfmt$MAF) & gwasfmt$MAF>0.01, ]
    
    mqtlfmt <- data.frame(pvalues=mqtl$Pval, N=27750, MAF=mqtl$MAF, beta=mqtl$Beta, varbeta=mqtl$SE^2, type="quant", snp=mqtl$SNP)
    mqtlfmt <- mqtlfmt[!is.na(mqtlfmt$MAF) & mqtlfmt$MAF>0.01, ]
    
    cat("过滤后 GWAS 行数:", nrow(gwasfmt), "\n")
    cat("过滤后 mQTL 行数:", nrow(mqtlfmt), "\n")
    cat("交集 SNP 数:", length(intersect(mqtlfmt$snp, gwasfmt$snp)), "\n")
    
    s <- tryCatch(coloc.abf(mqtlfmt, gwasfmt)$summary, error=function(e) {cat("Coloc 报错:", conditionMessage(e), "\n"); NULL})
    if(!is.null(s)) print(s) else cat("=> Coloc 计算返回 NULL（无法求逆/内存报错）\n")
    file.remove(temp_gwas)
}
R_EOF
