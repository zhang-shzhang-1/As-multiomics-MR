#!/bin/bash
#SBATCH --job-name=QTL_master_24col
#SBATCH --partition=cu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=60G
#SBATCH --output=/data2/projects/bioinfo/shzhang/As/06eQTL_MR/logs/QTL_master.out

BASE="/data2/projects/bioinfo/shzhang/As/06eQTL_MR"
TMP_DIR="$BASE/tmp_dir"
GBMI="/data2/projects/bioinfo/shzhang/COLOCMR/eur_validation/strategy1b/tmp_data/Asthma_Bothsex_eur_inv_var_meta_GBMI_052021_nbbkgt1.txt.gz"
PLINK="/data2/projects/bioinfo/rche/software/plink1.9/plink"
REF="/data2/projects/bioinfo/yjiang/database/1000G_phase3_b38_lifted/plinkfile/EUR/convert2pos/1000gp3_EUR_GRCh38_chr"
AF_DIR="/data2/projects/bioinfo/yjiang/database/1000G_phase3_b38_lifted"

# 1. 准备 GWAS
echo "准备 GWAS..."
zcat $GBMI | awk 'NR==1 || $5!="NA"' > $TMP_DIR/gwas_all.tsv

# 2. 准备 eQTLGen (P<5e-8)
echo "提取 eQTLGen..."
EQTLGEN="/data2/projects/bioinfo/yjiang/database/eqtl.eQTLGen/2019-12-11-cis-eQTLsFDR-ProbeLevel-CohortInfoRemoved-BonferroniAdded.hg38.txt.gz"
zcat $EQTLGEN | awk -F'\t' 'BEGIN{OFS="\t"; print "P","SNP","SNPChr","SNPPos","AssessedAllele","OtherAllele","Zscore","Gene","GeneSymbol","GeneChr","GenePos","NrCohorts","NrSamples"} NR>1 && $9 ~ /^(IL6R|FCER1G|GSDMB|AHI1|STX1B|SIK3)$/ && $1+0 < 5e-8 {print $1,$2,$3,$4,$5,$6,$7,$8,$9,$10,$11,$12,$13}' > $TMP_DIR/eqtlgen_raw.txt

# 3. 准备 GTEx (P<1e-5)
echo "提取 GTEx (49组织)..."
GTEX_DIR="/data2/projects/bioinfo/yjiang/database/eqtl.gtex_v8/singleTissue.cis_QTL/GTEx_Analysis_v8_eQTL"
rm -f $TMP_DIR/gtex_raw.txt
for f in $GTEX_DIR/*.signif_variant_gene_pairs.txt.gz; do
    tissue=$(basename $f | cut -d'.' -f1)
    zcat $f | awk -F'\t' -v t=$tissue 'BEGIN{OFS="\t"} NR==1 {print $0, "Tissue"; next}
    $2 ~ /ENSG00000160712|ENSG00000158869|ENSG00000073605|ENSG00000135541|ENSG00000141524|ENSG00000175232/ && $7<1e-5 {print $0, t}' >> $TMP_DIR/gtex_raw.txt
done

# 4. R 脚本：取交集 -> LD Clump -> 24列 MR 分析
echo "开始 取交集 -> LD -> MR..."
/home/yjiang/miniconda3/envs/R/bin/Rscript --vanilla - << 'R_EOF'
suppressMessages({ library(data.table); library(TwoSampleMR) })
BASE <- "/data2/projects/bioinfo/shzhang/As/06eQTL_MR"
TMP_DIR <- file.path(BASE, "tmp_dir")
AF_DIR <- "/data2/projects/bioinfo/yjiang/database/1000G_phase3_b38_lifted"
PLINK <- "/data2/projects/bioinfo/rche/software/plink1.9/plink"
REF <- "/data2/projects/bioinfo/yjiang/database/1000G_phase3_b38_lifted/plinkfile/EUR/convert2pos/1000gp3_EUR_GRCh38_chr"

gwas <- fread(file.path(TMP_DIR, "gwas_all.tsv"), select=c("rsid","REF","ALT","all_meta_AF","inv_var_meta_beta","inv_var_meta_sebeta","inv_var_meta_p"))
setnames(gwas, c("SNP","other_allele.outcome","effect_allele.outcome","eaf.outcome","beta.outcome","se.outcome","pval.outcome"))
gwas$outcome <- "Asthma"; gwas$id.outcome <- "GBMI"

final_cols <- c("CpG", "SNP_details", "Method_Main", "Beta_Main", "SE_Main", "P_Main", "FDR", 
                "Beta_Egger", "SE_Egger", "P_Egger", "Beta_WM", "SE_WM", "P_WM", 
                "Q", "Q_df", "P_het", "Egger_Intercept", "se_intercept", "p_intercept", 
                "Platform", "Mean_F", "Gene", "nIV")

run_qtl <- function(eq_data, gene_name, tissue_name, is_gtex=FALSE) {
    if(nrow(eq_data) == 0) return(NULL)
    
    # --- 交集 ---
    if(is_gtex) {
        eq_data[, rsid := rs_id_dbSNP151_GRCh38p7]
        eq_data <- eq_data[rsid %in% gwas$SNP]
        if(nrow(eq_data) == 0) return(NULL)
        eq_data[, SNP_pos := paste0("chr", sub("_", ":", sub("_.*", "", variant_id)), ":", sub("_[^_]+_[^_]+_b38", "", sub("^([^_]+_[^_]+).*", "\\1", variant_id)))]
        # 简易稳妥版: 用 variant_id 转化
        eq_data[, SNP_pos := gsub("_b38", "", variant_id)]
        eq_data[, SNP_pos := gsub("_", ":", SNP_pos)]
        eq_data[, SNP_pos := sub("^([^:]+:[^:]+):([^:]+):([^:]+)$", "\\1:\\3:\\4", SNP_pos)]
        clump_in <- eq_data[, .(SNP=SNP_pos, P=pval_nominal)]
    } else {
        eq_data <- eq_data[SNP %in% gwas$SNP]
        if(nrow(eq_data) == 0) return(NULL)
        clump_in <- eq_data[, .(SNP=paste0(SNPChr, ":", SNPPos, ":", AssessedAllele, ":", OtherAllele), P=P)]
    }
    
    # --- LD Clump ---
    tmp_in <- file.path(TMP_DIR, paste0(gene_name, "_", tissue_name, "_in.txt"))
    tmp_out <- file.path(TMP_DIR, paste0(gene_name, "_", tissue_name, "_out"))
    fwrite(clump_in, tmp_in, sep="\t", col.names=TRUE)
    
    chr <- sub(":.*", "", clump_in$SNP[1])
    if(grepl("chr", chr)) chr <- sub("chr", "", chr)
    cmd <- paste(PLINK, "--bfile", paste0(REF, chr), "--clump", tmp_in, 
                 "--clump-p1 5e-8 --clump-p2 5e-8 --clump-r2 0.001 --clump-kb 10000",
                 "--out", tmp_out, "--allow-no-sex --silent")
    system(cmd)
    
    cf <- paste0(tmp_out, ".clumped")
    if(!file.exists(cf)) return(NULL)
    clumped <- fread(cf); if(nrow(clumped) == 0) return(NULL)
    
    # --- 重组暴露 ---
    if(is_gtex) {
        eq_final <- eq_data[SNP_pos %in% clumped$SNP]
        expo <- format_data(as.data.frame(eq_final), type="exposure", snp_col="rsid", beta_col="slope", se_col="slope_se", eaf_col="maf", effect_allele_col="alt", other_allele_col="ref")
    } else {
        eq_data[, SNP_fmt := paste0(SNPChr, ":", SNPPos, ":", AssessedAllele, ":", OtherAllele)]
        eq_final <- eq_data[SNP_fmt %in% clumped$SNP]
        
        # 算 Zscore -> Beta/SE
        chr_id <- unique(eq_final$SNPChr)[1]
        af <- fread(file.path(AF_DIR, paste0("af.chr", chr_id)))
        af[, EUR_AF := as.numeric(EUR_AF)]
        af[, MAF := ifelse(EUR_AF > 0.5, 1 - EUR_AF, EUR_AF)]
        eq_final <- merge(eq_final, af[, .(ID, MAF)], by.x="SNP", by.y="ID", all.x=TRUE)
        eq_final <- eq_final[!is.na(MAF) & MAF > 0.05]
        if(nrow(eq_final) == 0) return(NULL)
        
        eq_final[, beta_std := Zscore / sqrt(2 * MAF * (1 - MAF) * (NrSamples - 2 + Zscore^2))]
        eq_final[, se_std := 1 / sqrt(2 * MAF * (1 - MAF) * (NrSamples - 2 + Zscore^2))]
        expo <- format_data(as.data.frame(eq_final), type="exposure", snp_col="SNP", beta_col="beta_std", se_col="se_std", eaf_col="MAF", effect_allele_col="AssessedAllele", other_allele_col="OtherAllele")
    }
    
    # --- MR 分析 ---
    dat <- tryCatch(harmonise_data(expo, gwas, action=2), error=function(e) NULL)
    if(is.null(dat) || nrow(dat) == 0) return(NULL)
    dat <- dat[dat$mr_keep, ]
    dat$F_byIV <- (dat$beta.exposure / dat$se.exposure)^2
    dat <- dat[dat$F_byIV >= 10, ]
    if(nrow(dat) == 0) return(NULL)
    
    n_iv <- nrow(dat)
    snp_details <- paste(dat$SNP, collapse=", ")
    
    row <- data.frame(
        Gene = gene_name, nIV = n_iv, Platform = tissue_name,
        SNP_details = snp_details, Mean_F = mean(dat$F_byIV),
        CpG = gene_name, # 兼容表头
        stringsAsFactors=FALSE
    )
    
    # 初始化所有列为 NA
    for (col in final_cols) if (!col %in% names(row)) row[[col]] <- NA
    
    if(n_iv == 1) {
        res <- mr_singlesnp(dat)
        row$Method_Main <- "Wald ratio"; row$Beta_Main <- res$b[1]; row$SE_Main <- res$se[1]; row$P_Main <- res$p[1]
    } else {
        res <- mr(dat, method_list=c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))
        ivw <- res[res$method == "Inverse variance weighted", ]
        row$Method_Main <- "IVW"; row$Beta_Main <- ivw$b[1]; row$SE_Main <- ivw$se[1]; row$P_Main <- ivw$p[1]
        
        eg <- res[res$method == "MR Egger", ]
        if(nrow(eg) > 0) { row$Beta_Egger <- eg$b[1]; row$SE_Egger <- eg$se[1]; row$P_Egger <- eg$pval[1] }
        wm <- res[res$method == "Weighted median", ]
        if(nrow(wm) > 0) { row$Beta_WM <- wm$b[1]; row$SE_WM <- wm$se[1]; row$P_WM <- wm$pval[1] }
        
        if(n_iv >= 2) {
            q <- mr_heterogeneity(dat)
            q_ivw <- q[q$method == "Inverse variance weighted", ]
            if(nrow(q_ivw) > 0) { row$Q <- q_ivw$Q[1]; row$Q_df <- q_ivw$Q_df[1]; row$P_het <- q_ivw$Q_pval[1] }
        }
        if(n_iv > 2) {
            pl <- mr_pleiotropy_test(dat)
            if(nrow(pl) > 0) { row$Egger_Intercept <- pl$egger_intercept[1]; row$se_intercept <- pl$se[1]; row$p_intercept <- pl$pval[1] }
        }
    }
    return(row)
}

# --- eQTLGen ---
cat("跑 eQTLGen...\n")
eq_raw <- fread(file.path(TMP_DIR, "eqtlgen_raw.txt"))
res_eg <- list()
for(g in c("IL6R","FCER1G","GSDMB","AHI1","STX1B","SIK3")) {
    r <- run_qtl(eq_raw[GeneSymbol == g], g, "eQTLGen", FALSE)
    if(!is.null(r)) res_eg[[length(res_eg)+1]] <- r
}
if(length(res_eg) > 0) {
    final_eg <- rbindlist(res_eg, fill=TRUE)
    final_eg$FDR <- p.adjust(final_eg$P_Main, method="BH")
    fwrite(final_eg[, ..final_cols], file.path(BASE, "03_res/eQTLGen_MR_results.tsv"), sep="\t", quote=FALSE, na="NA")
    cat("✅ eQTLGen 完成\n")
}

# --- GTEx ---
cat("跑 GTEx...\n")
eq_gtex <- fread(file.path(TMP_DIR, "gtex_raw.txt"))
gene_map <- c("ENSG00000160712"="IL6R", "ENSG00000158869"="FCER1G", "ENSG00000073605"="GSDMB", "ENSG00000135541"="AHI1", "ENSG00000141524"="STX1B", "ENSG00000175232"="SIK3")
res_gtex <- list()
for (ensg in names(gene_map)) {
    gtex_gene <- eq_gtex[gene_id == ensg]
    if(nrow(gtex_gene) == 0) next
    for (t in unique(gtex_gene$Tissue)) {
        r <- run_qtl(gtex_gene[Tissue == t], gene_map[ensg], t, TRUE)
        if(!is.null(r)) res_gtex[[length(res_gtex)+1]] <- r
    }
}
if(length(res_gtex) > 0) {
    final_gtex <- rbindlist(res_gtex, fill=TRUE)
    final_gtex$FDR <- p.adjust(final_gtex$P_Main, method="BH")
    fwrite(final_gtex[, ..final_cols], file.path(BASE, "03_res/GTEx_MR_results.tsv"), sep="\t", quote=FALSE, na="NA")
    cat("✅ GTEx 完成\n")
}
R_EOF
