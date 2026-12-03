#!/bin/bash
#SBATCH --job-name=final_24col
#SBATCH --partition=cu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=20G
#SBATCH --output=/data2/projects/bioinfo/shzhang/As/04EUR_mr/05_40cpg_mr/logs/run_24col.out

/home/yjiang/miniconda3/envs/R/bin/Rscript --vanilla - << 'R_EOF'
suppressPackageStartupMessages({ library(TwoSampleMR); library(data.table); library(dplyr) })
options(warn = 1)

BASE_DIR <- "/data2/projects/bioinfo/shzhang/As/04EUR_mr/05_40cpg_mr"

## 直接读取之前已经跑好的暴露和结局中间文件！不扫原始库
e_all <- fread(file.path(BASE_DIR, "01_data/mqtl_raw.tsv"), data.table=FALSE)
gbmi_sub <- fread(file.path(BASE_DIR, "01_data/gbmi_outcome_subset.tsv"), data.table=FALSE)
clump_final <- fread(file.path(BASE_DIR, "02_clump/clump_index_snps.tsv"), data.table=FALSE)

## 组装标准暴露和结局
clump_final <- merge(clump_final, e_all, by.x=c("CpG", "SNP"), by.y=c("CpG", "ID"))
exp_mr <- data.frame(
  SNP = clump_final$SNP, exposure = clump_final$CpG, id.exposure = clump_final$CpG,
  effect_allele.exposure = clump_final$alt, other_allele.exposure = clump_final$ref,
  eaf.exposure = ifelse(clump_final$tag == "450K", clump_final$freq_a1, clump_final$MAF),
  beta.exposure = clump_final$beta, se.exposure = clump_final$se, pval.exposure = clump_final$pval,
  samplesize.exposure = ifelse(clump_final$tag == "450K", 27750, 2358),
  Platform = clump_final$tag
)

out_mr <- data.frame(
  SNP = gbmi_sub$ID, effect_allele.outcome = gbmi_sub$ALT, other_allele.outcome = gbmi_sub$REF,
  eaf.outcome = gbmi_sub$EAF, beta.outcome = gbmi_sub$BETA, se.outcome = gbmi_sub$SE,
  pval.outcome = gbmi_sub$P, samplesize.outcome = as.numeric(gbmi_sub$Ncase) + as.numeric(gbmi_sub$Nctrl),
  outcome = "As", id.outcome = "As"
)

## 读取 PPH4 字典
p_450 <- fread(file.path(BASE_DIR, "eur_450k_targets.txt"), header=FALSE)
p_epi <- fread(file.path(BASE_DIR, "eur_epic_targets.txt"), header=FALSE)
pph4_dict <- rbind(data.table(CpG=p_450$V1, PP.H4.abf=1), data.table(CpG=p_epi$V1, PP.H4.abf=1))
pph4_map <- setNames(pph4_dict$PP.H4.abf, pph4_dict$CpG)

## 完整 24 列处理函数
process_cpg_full <- function(cg) {
  sub_exp <- exp_mr[exp_mr$exposure == cg, ]
  dat_h <- harmonise_data(sub_exp, out_mr, action=1)
  if(nrow(dat_h) == 0) return(NULL)
  n_raw <- nrow(dat_h)
  
  dat_h$PVE <- dat_h$beta.exposure^2 * 2 * dat_h$eaf.exposure * (1 - dat_h$eaf.exposure)
  dat_h$F_byIV <- (dat_h$samplesize.exposure - 2) * dat_h$PVE / (1 - dat_h$PVE)
  dat_h <- dat_h[!is.na(dat_h$F_byIV) & dat_h$F_byIV >= 10, ] 
  
  if(nrow(dat_h) == 0) return(NULL)
  n_kept <- nrow(dat_h)
  
  row <- data.frame(
    CpG = cg, n_snp_raw = n_raw, n_snp_kept = n_kept,
    SNP_details = paste(dat_h$SNP, collapse=", "),
    Method_Main = NA, Beta_Main = NA, SE_Main = NA, P_Main = NA, FDR = NA,
    Beta_Egger = NA, SE_Egger = NA, P_Egger = NA,
    Beta_WM = NA, SE_WM = NA, P_WM = NA,
    Q = NA, Q_df = NA, P_het = NA,
    Egger_Intercept = NA, se_intercept = NA, p_intercept = NA,
    Platform = sub_exp$Platform[1], Mean_F = mean(dat_h$F_byIV),
    PPH4 = pph4_map[[cg]],
    stringsAsFactors = FALSE
  )
  
  if(n_kept == 1) {
    res <- mr_singlesnp(dat_h)
    row$Method_Main <- "Wald ratio"
    row$Beta_Main <- res$b[1]; row$SE_Main <- res$se[1]; row$P_Main <- res$p[1]
  } else {
    res <- mr(dat_h, method_list=c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))
    
    ivw <- res[res$method == "Inverse variance weighted", ]
    row$Method_Main <- "IVW"
    row$Beta_Main <- ivw$b[1]; row$SE_Main <- ivw$se[1]; row$P_Main <- ivw$p[1]
    
    eg <- res[res$method == "MR Egger", ]
    if(nrow(eg) > 0) {
      row$Beta_Egger <- eg$b[1]; row$SE_Egger <- eg$se[1]; row$P_Egger <- eg$p[1]
    }
    
    wm <- res[res$method == "Weighted median", ]
    if(nrow(wm) > 0) {
      row$Beta_WM <- wm$b[1]; row$SE_WM <- wm$se[1]; row$P_WM <- wm$p[1]
    }
    
    if(n_kept >= 2) {
      q <- mr_heterogeneity(dat_h)
      q_ivw <- q[q$method == "Inverse variance weighted", ]
      if(nrow(q_ivw) > 0) {
        row$Q <- q_ivw$Q[1]; row$Q_df <- q_ivw$Q_df[1]; row$P_het <- q_ivw$Q_pval[1]
      }
    }
    if(n_kept > 2) {
      pl <- mr_pleiotropy_test(dat_h)
      if(nrow(pl) > 0) {
        row$Egger_Intercept <- pl$egger_intercept[1]
        row$se_intercept <- pl$se[1]
        row$p_intercept <- pl$pval[1]
      }
    }
  }
  return(row)
}

unique_cpg <- unique(exp_mr$exposure)
cat("开始重算 24 列完整 MR...\n")
res_list <- lapply(unique_cpg, process_cpg_full)
final_df <- rbindlist(res_list, fill=TRUE)

if(nrow(final_df) > 0){
  final_df$FDR <- p.adjust(final_df$P_Main, method="BH")
  out_file <- file.path(BASE_DIR, "03_mr_res/40cpg_MR_final_24col.tsv")
  fwrite(final_df, out_file, sep="\t", quote=FALSE, na="NA")
  cat("完成！成功生成标准 24 列表格：\n", out_file, "\n")
  cat("行数：", nrow(final_df), "\n")
}
R_EOF
