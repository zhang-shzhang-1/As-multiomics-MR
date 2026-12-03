#!/bin/bash
#SBATCH --job-name=MR_TRACK
#SBATCH --partition=cu
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --mem=40G
#SBATCH --output=/data2/projects/bioinfo/shzhang/As/02EAS_mr/02_run_mr/logs/track_final.out

/home/yjiang/miniconda3/envs/R/bin/Rscript --vanilla - << 'R_EOF'
suppressPackageStartupMessages({ library(TwoSampleMR); library(data.table); library(dplyr); library(parallel) })
options(warn = 1)

cat("=== 开始全量 MR (终极完全体，绝不丢列) ===\n")

list_450 <- fread("/data2/projects/bioinfo/shzhang/As/02EAS_mr/EAS_468_cpgs.txt", header=FALSE)$V1
list_epi <- fread("/data2/projects/bioinfo/shzhang/As/02EAS_mr/EAS_516_cpgs.txt", header=FALSE)$V1
platform_map <- c()
for(cg in list_450) platform_map[cg] <- "450K"
for(cg in list_epi) platform_map[cg] <- "EPIC"

coloc_450k <- fread("/data2/projects/bioinfo/shzhang/As/01EAS_coloc/EAS_coloc_results/all_450k_bbj.tsv", select=c("CpG","PP.H4.abf"))
coloc_epic <- fread("/data2/projects/bioinfo/shzhang/As/01EAS_coloc/EAS_coloc_results/all_epic_bbj.tsv", select=c("CpG","PP.H4.abf"))
coloc_all <- rbindlist(list(coloc_450k, coloc_epic), use.names=TRUE)
coloc_all <- coloc_all[!duplicated(CpG)]
pph4_map <- setNames(coloc_all$PP.H4.abf, coloc_all$CpG)

LD_DIR <- "/data2/projects/bioinfo/shzhang/As/02EAS_mr/01_ld_clump/mqtl.5e-8.dftj-bbj_new"
files <- list.files(LD_DIR, pattern="^cis\\.chr.*\\.As$", full.names=TRUE)
exp_all <- rbindlist(lapply(files, function(f) fread(f, data.table=FALSE)), fill=TRUE)

raw_out <- fread(cmd="zcat /data2/projects/bioinfo/yjiang/database/gwas.bbj.220_traits.ng2021/3.lift_fixref/gwas.hg38.As.gz", 
                 select=c("SNP","A1","A2","freq","b","se","p","n"), data.table=FALSE)
setnames(raw_out, c("SNP","EA_out","OA_out","EAF_out","BETA_out","SE_out","P_out","N_out"))

process_cpg_full <- function(cg) {
    e <- exp_all[exp_all$exposure == cg, ]
    o <- raw_out[raw_out$SNP %in% e$SNP, ]
    if(nrow(e) == 0 || nrow(o) == 0) return(NULL)
    n_raw <- nrow(e)
    
    e$orig_snp <- e$SNP; o$orig_snp <- o$SNP
    snp_map <- data.table(orig_snp = e$orig_snp, clean_snp = paste0("snp_", seq_len(nrow(e))))
    e <- merge(e, snp_map, by="orig_snp"); o <- merge(o, snp_map, by="orig_snp")
    
    exp_dat <- data.frame(SNP=e$clean_snp, exposure=cg, id.exposure=cg, effect_allele.exposure=e$effect_allele.exposure, other_allele.exposure=e$other_allele.exposure, eaf.exposure=e$eaf.exposure, beta.exposure=e$beta.exposure, se.exposure=e$se.exposure, pval.exposure=e$pval.exposure, samplesize.exposure=e$samplesize.exposure, stringsAsFactors=F)
    out_dat <- data.frame(SNP=o$clean_snp, outcome="As", id.outcome="As", effect_allele.outcome=o$EA_out, other_allele.outcome=o$OA_out, eaf.outcome=o$EAF_out, beta.outcome=o$BETA_out, se.outcome=o$SE_out, pval.outcome=o$P_out, samplesize.outcome=o$N_out, stringsAsFactors=F)
    
    dat_h <- tryCatch(harmonise_data(exp_dat, out_dat, action = 1), error=function(e) NULL)
    if(is.null(dat_h) || nrow(dat_h) == 0) return(NULL)
    
    dat_h$PVE <- dat_h$beta.exposure^2 * 2 * dat_h$eaf.exposure * (1 - dat_h$eaf.exposure)
    dat_h$F_byIV <- (dat_h$samplesize.exposure - 2) * dat_h$PVE / (1 - dat_h$PVE)
    dat_kept <- dat_h[dat_h$F_byIV >= 10, ]
    if(nrow(dat_kept) == 0) return(NULL)
    
    n_iv <- nrow(dat_kept)
    snp_details <- paste(dat_kept$SNP, collapse=", ")
    
    if(n_iv == 1) {
        r1 <- mr_singlesnp(dat_kept)
        beta <- r1$b[1]; se <- r1$se[1]; p <- r1$p[1]; method <- "Wald ratio"
        q_val <- NA; q_df <- NA; q_p <- NA; eg_int <- NA; eg_se <- NA; eg_p <- NA
        b_egger <- NA; se_egger <- NA; p_egger <- NA; b_wm <- NA; se_wm <- NA; p_wm <- NA
    } else {
        r_all <- mr(dat_kept, method_list=c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))
        ivw <- r_all[r_all$method == "Inverse variance weighted", ]
        beta <- ivw$b[1]; se <- ivw$se[1]; p <- ivw$p[1]; method <- "IVW"
        
        egger <- r_all[r_all$method == "MR Egger", ]
        if(nrow(egger) > 0) { b_egger <- egger$b[1]; se_egger <- egger$se[1]; p_egger <- egger$pval[1] } else { b_egger <- NA; se_egger <- NA; p_egger <- NA }
        
        wm <- r_all[r_all$method == "Weighted median", ]
        if(nrow(wm) > 0) { b_wm <- wm$b[1]; se_wm <- wm$se[1]; p_wm <- wm$pval[1] } else { b_wm <- NA; se_wm <- NA; p_wm <- NA }
        
        rq <- mr_heterogeneity(dat_kept)
        q_row <- rq[rq$method == "Inverse variance weighted", ]
        if(nrow(q_row) > 0) { q_val <- q_row$Q[1]; q_df <- q_row$Q_df[1]; q_p <- q_row$Q_pval[1] } else { q_val <- NA; q_df <- NA; q_p <- NA }
        
        if(n_iv > 2) {
            rp <- mr_pleiotropy_test(dat_kept)
            if(nrow(rp) > 0) { eg_int <- rp$egger_intercept[1]; eg_se <- rp$se[1]; eg_p <- rp$pval[1] } else { eg_int <- NA; eg_se <- NA; eg_p <- NA }
        } else {
            eg_int <- NA; eg_se <- NA; eg_p <- NA
        }
    }
    
    # 【核心修复】这里我们直接写出包含 Q 的数据框，不再通过切片截取！
    return(data.frame(
        CpG = cg, n_snp_raw = n_raw, n_snp_kept = n_iv, SNP_details = snp_details,
        Method_Main = method, Beta_Main = beta, SE_Main = se, P_Main = p, FDR = NA,
        Beta_Egger = b_egger, SE_Egger = se_egger, P_Egger = p_egger,
        Beta_WM = b_wm, SE_WM = se_wm, P_WM = p_wm,
        Q = q_val, Q_df = q_df, P_het = q_p,
        Egger_Intercept = eg_int, se_intercept = eg_se, p_intercept = eg_p,
        Platform = platform_map[cg], Mean_F = mean(dat_kept$F_byIV), PPH4 = pph4_map[cg],
        stringsAsFactors=FALSE
    ))
}

cpg_list <- unique(exp_all$exposure)
cat("开始计算", length(cpg_list), "个 CpG...\n")
out_list <- mclapply(cpg_list, process_cpg_full, mc.cores = 4)
res_df <- rbindlist(Filter(Negate(is.null), out_list), fill=TRUE)

if(nrow(res_df) > 0) {
    res_df$FDR <- p.adjust(res_df$P_Main, method="BH")
    
    # 【强制按 24 列重排】直接覆盖列顺序，不使用切片
    final_cols <- c("CpG","n_snp_raw","n_snp_kept","SNP_details","Method_Main",
                    "Beta_Main","SE_Main","P_Main","FDR",
                    "Beta_Egger","SE_Egger","P_Egger",
                    "Beta_WM","SE_WM","P_WM",
                    "Q","Q_df","P_het","Egger_Intercept","se_intercept","p_intercept",
                    "Platform","Mean_F","PPH4")
    setcolorder(res_df, final_cols)
    
    fwrite(res_df, "/data2/projects/bioinfo/shzhang/As/02EAS_mr/02_run_mr/res/MR_FINAL_ALL.tsv", sep="\t", quote=FALSE, na="NA")
    fwrite(res_df[res_df$Platform == "450K", ], "/data2/projects/bioinfo/shzhang/As/02EAS_mr/02_run_mr/res/MR_FINAL_450K.tsv", sep="\t", quote=FALSE, na="NA")
    fwrite(res_df[res_df$Platform == "EPIC", ], "/data2/projects/bioinfo/shzhang/As/02EAS_mr/02_run_mr/res/MR_FINAL_EPIC.tsv", sep="\t", quote=FALSE, na="NA")
    
    cat("\n成功输出！总 CpG 数:", nrow(res_df), "\n")
}
R_EOF
