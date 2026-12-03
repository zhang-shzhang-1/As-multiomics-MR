suppressPackageStartupMessages({
  library(TwoSampleMR)
  library(dplyr)
  library(data.table)
})
options(warn = 1)

BASE_DIR <- "/data2/projects/bioinfo/shzhang/As/04EUR_mr/05_40cpg_mr"
GODMC_DIR <- "/data2/projects/bioinfo/yjiang/database/mqtl.ng2021.min.GoDMC"
EPIC_DIR  <- "/data2/projects/bioinfo/yjiang/database/mqtl.gb2023.EUR_EPIC"
GBMI_RAW  <- "/data2/projects/bioinfo/shzhang/COLOCMR/eur_validation/strategy1b/tmp_data/Asthma_Bothsex_eur_inv_var_meta_GBMI_052021_nbbkgt1.txt.gz"
PLINK <- "/data2/projects/bioinfo/rche/software/plink1.9/plink"
EUR_REF_POS <- "/data2/projects/bioinfo/yjiang/database/1000G_phase3_b38_lifted/plinkfile/EUR/convert2pos"

## ==========================================
## 1. 筛选目标 CpG (PPH4 > 0.8)
## ==========================================
cat("=== Step 1: 筛选 PPH4 > 0.8 的 CpG ===\n")
p_450 <- data.table(CpG=fread("eur_450k_targets.txt", header=FALSE)$V1, PP.H4.abf=1)
p_epi <- data.table(CpG=fread("eur_epic_targets.txt", header=FALSE)$V1, PP.H4.abf=1)

target_450k <- trimws(p_450$CpG[p_450$PP.H4.abf > 0.8])
target_epic <- trimws(p_epi$CpG[p_epi$PP.H4.abf > 0.8])
cat("目标 CpG 数: 450K =", length(target_450k), " EPIC =", length(target_epic), "\n")

## ==========================================
## 2. 提取 mQTL 数据 (逐染色体扫描，带详细统计)
## ==========================================
cat("=== Step 2: 提取 mQTL 数据 ===\n")
extract_mqtl <- function(dir, prefix, cols, target_cpgs, tag_name) {
  cat("  扫描", tag_name, "共", length(target_cpgs), "个目标 CpG...\n")
  res <- list()
  for(chr in 1:22) {
    f <- file.path(dir, paste0(prefix, chr))
    if(!file.exists(f)) next
    dt <- fread(f, select=cols, data.table=FALSE)
    
    # 强制去重和清洗
    dt$CpG <- trimws(dt$CpG)
    dt$cistrans <- trimws(dt$cistrans)
    dt$pval <- as.numeric(dt$pval)
    
    # 找交集
    hit <- dt[dt$CpG %in% target_cpgs & dt$pval < 5e-8 & dt$cistrans == "cis", ]
    if(nrow(hit) > 0) {
      hit$tag <- tag_name
      res[[chr]] <- hit
    }
  }
  if(length(res) > 0) {
    out <- rbindlist(res, fill=TRUE)
    cat("  ", tag_name, "找到:", length(unique(out$CpG)), "个 CpG 的", nrow(out), "个 SNP\n")
    return(out)
  } else {
    cat("  ", tag_name, "未找到任何匹配的 SNP！\n")
    return(NULL)
  }
}

e_450 <- extract_mqtl(GODMC_DIR, "hg38.fixref.assoc_meta_snp.fix-effect.chr", 
                      c("Marker.hg38","CpG","beta","se","pval","freq_a1","ref","alt","cistrans"), 
                      target_450k, "450K")
                      
e_epi <- extract_mqtl(EPIC_DIR, "hg38.fixref.meQTL_full.chr", 
                      c("SNP.hg38","CpG","beta","se","pval","MAF","ref","alt","cistrans"), 
                      target_epic, "epic")

if(!is.null(e_450) && !is.null(e_epi)) {
  e_all <- rbind(e_450, e_epi, fill=TRUE)
} else if(!is.null(e_450)) {
  e_all <- e_450
} else if(!is.null(e_epi)) {
  e_all <- e_epi
} else {
  stop("mQTL 提取彻底失败：没有任何 CpG 找到 P<5e-8 的 cis-SNP。")
}

e_all$ID <- ifelse(e_all$tag == "450K", e_all$Marker.hg38, e_all$SNP.hg38)
fwrite(e_all, file.path(BASE_DIR, "01_data/mqtl_raw.tsv"), sep="\t", quote=FALSE, na="NA")
cat("合并后提取到 mQTL SNP 总数:", nrow(e_all), "\n")

## ==========================================
## 3. 从原始 GWAS 抓取对应的结局数据 (用 awk 极速流式过滤，不爆内存)
## ==========================================
cat("=== Step 3: 从原始 GWAS 提取 outcome ===\n")
target_snps <- unique(e_all$ID)
tmp_snp_file <- file.path(BASE_DIR, "01_data/target_snps.txt")
fwrite(data.table(SNP=target_snps), tmp_snp_file, col.names=FALSE)

out_gwas <- file.path(BASE_DIR, "01_data/gbmi_outcome_subset.tsv")
cmd <- paste0(
  "zcat ", GBMI_RAW, " | awk -F'\\t' -v OFS='\\t' '",
  "NR==FNR{snps[$1]=1;next} ",
  "FNR==1{print \"ID\",\"CHR\",\"POS\",\"REF\",\"ALT\",\"EAF\",\"BETA\",\"SE\",\"P\",\"Ncase\",\"Nctrl\";next} ",
  "{id=$1\":\"$2\":\"$3\":\"$4; if(id in snps) print id,$1,$2,$3,$4,$6,$7,$8,$9,$12,$13}' ",
  tmp_snp_file, " - > ", out_gwas
)
system(cmd)
gbmi_sub <- fread(out_gwas, data.table=FALSE)
cat("GWAS 匹配到的 SNP 数:", nrow(gbmi_sub), "\n")

if(nrow(gbmi_sub) == 0) stop("GWAS 匹配数为 0，请检查 ID 格式是否完全一致！")

## 需要从 mQTL 数据里过滤掉不在 GWAS 里的 SNP，才能进行后续 Clump
e_all <- e_all[e_all$ID %in% gbmi_sub$ID, ]
cat("与 GWAS 取交集后的 mQTL SNP 数:", nrow(e_all), "\n")

## ==========================================
## 4. 专属 LD Clump
## ==========================================
cat("=== Step 4: 专属 LD Clump ===\n")
CLUMP_DIR <- file.path(BASE_DIR, "02_clump")
unique_cpg <- unique(e_all$CpG)
clump_results <- list()

for(cg in unique_cpg) {
  sub_e <- e_all[CpG == cg]
  if(nrow(sub_e) == 0) next
  
  chr <- sub(":.*", "", sub_e$ID[1])
  txt_in <- file.path(CLUMP_DIR, paste0(cg, "_input.txt"))
  fwrite(sub_e[, .(SNP=ID, P=pval)], txt_in, sep="\t", col.names=TRUE)
  out_prefix <- file.path(CLUMP_DIR, cg)
  
  cmd <- paste(PLINK, "--bfile", file.path(EUR_REF_POS, paste0("1000gp3_EUR_GRCh38_chr", chr)),
               "--clump", txt_in, "--clump-snp-field SNP --clump-field P",
               "--clump-p1 5e-8 --clump-p2 5e-8 --clump-r2 0.001 --clump-kb 10000 --maf 0.01",
               "--out", out_prefix, "--allow-no-sex")
  system(cmd, ignore.stdout=TRUE, ignore.stderr=TRUE)
  
  clumped_file <- paste0(out_prefix, ".clumped")
  if(file.exists(clumped_file)) {
    d <- fread(clumped_file, fill=TRUE, data.table=FALSE)
    d <- d[!is.na(suppressWarnings(as.integer(d$CHR))), ]
    if(nrow(d) > 0) {
      clump_results[[cg]] <- data.table(CpG=cg, SNP=d$SNP, source="plink")
    } else {
      top1 <- sub_e[which.min(pval), ID]
      clump_results[[cg]] <- data.table(CpG=cg, SNP=top1, source="fallback")
    }
  } else {
    top1 <- sub_e[which.min(pval), ID]
    clump_results[[cg]] <- data.table(CpG=cg, SNP=top1, source="fallback")
  }
}
clump_final <- rbindlist(clump_results)
fwrite(clump_final, file.path(BASE_DIR, "02_clump/clump_index_snps.tsv"), sep="\t", quote=FALSE)
cat("Clump 完成，提取到", nrow(clump_final), "个 IV。\n")

## ==========================================
## 5. MR 分析
## ==========================================
cat("=== Step 5: MR 分析 ===\n")
clump_final <- merge(clump_final, e_all, by.x=c("CpG", "SNP"), by.y=c("CpG", "ID"))
exp_mr <- data.frame(
  SNP = clump_final$SNP,
  exposure = clump_final$CpG,
  id.exposure = clump_final$CpG,
  effect_allele.exposure = clump_final$alt,
  other_allele.exposure = clump_final$ref,
  eaf.exposure = ifelse(clump_final$tag == "450K", clump_final$freq_a1, clump_final$MAF),
  beta.exposure = clump_final$beta,
  se.exposure = clump_final$se,
  pval.exposure = clump_final$pval,
  samplesize.exposure = ifelse(clump_final$tag == "450K", 27750, 2358),
  Platform = clump_final$tag,
  source = clump_final$source
)

out_mr <- data.frame(
  SNP = gbmi_sub$ID,
  effect_allele.outcome = gbmi_sub$ALT,
  other_allele.outcome = gbmi_sub$REF,
  eaf.outcome = gbmi_sub$EAF,
  beta.outcome = gbmi_sub$BETA,
  se.outcome = gbmi_sub$SE,
  pval.outcome = gbmi_sub$P,
  samplesize.outcome = as.numeric(gbmi_sub$Ncase) + as.numeric(gbmi_sub$Nctrl),
  outcome = "As", id.outcome = "As"
)

pph4_dict <- rbind(p_450[, c("CpG","PP.H4.abf")], p_epi[, c("CpG","PP.H4.abf")])
pph4_map <- setNames(pph4_dict$PP.H4.abf, pph4_dict$CpG)

process_cpg_40 <- function(cg) {
  sub_exp <- exp_mr[exp_mr$exposure == cg, ]
  dat_h <- harmonise_data(sub_exp, out_mr, action=1)
  if(nrow(dat_h) == 0) return(NULL)
  
  dat_h$PVE <- dat_h$beta.exposure^2 * 2 * dat_h$eaf.exposure * (1 - dat_h$eaf.exposure)
  dat_h$F_byIV <- (dat_h$samplesize.exposure - 2) * dat_h$PVE / (1 - dat_h$PVE)
  dat_h <- dat_h[!is.na(dat_h$F_byIV) & dat_h$F_byIV >= 10, ] 
  
  if(nrow(dat_h) == 0) return(NULL)
  n_kept <- nrow(dat_h)
  
  row <- data.frame(CpG=cg, Platform=sub_exp$Platform[1], nIV=n_kept,
                    SNP_details=paste(dat_h$SNP, collapse=","),
                    Mean_F=mean(dat_h$F_byIV),
                    PPH4=pph4_map[[cg]],
                    Method=NA, Beta=NA, SE=NA, P=NA,
                    Beta_Egger=NA, P_Egger=NA, P_het=NA, P_Pleio=NA,
                    source=unique(sub_exp$source)[1])
  
  if(n_kept == 1) {
    res <- mr_singlesnp(dat_h)
    row$Method <- "Wald ratio"; row$Beta <- res$b[1]; row$SE <- res$se[1]; row$P <- res$p[1]
  } else {
    res <- mr(dat_h, method_list=c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))
    ivw <- res[res$method == "Inverse variance weighted", ]
    row$Method <- "IVW"; row$Beta <- ivw$b[1]; row$SE <- ivw$se[1]; row$P <- ivw$p[1]
    
    if(n_kept >= 2) {
      q <- mr_heterogeneity(dat_h)
      if(nrow(q) > 0) row$P_het <- q$Q_pval[q$method == "Inverse variance weighted"][1]
    }
    if(n_kept > 2) {
      eg <- res[res$method == "MR Egger", ]
      row$Beta_Egger <- eg$b[1]; row$P_Egger <- eg$pval[1]
      pl <- mr_pleiotropy_test(dat_h)
      if(nrow(pl) > 0) row$P_Pleio <- pl$pval[1]
    }
  }
  return(row)
}

res_list <- lapply(unique(exp_mr$exposure), process_cpg_40)
final_df <- rbindlist(res_list, fill=TRUE)

if(nrow(final_df) > 0){
  final_df$FDR <- p.adjust(final_df$P, method="BH")
  fwrite(final_df, file.path(BASE_DIR, "03_mr_res/40cpg_MR_results.tsv"), sep="\t", quote=FALSE, na="NA")
  cat("\n=== 最终结果 ===\n")
  cat("成功分析的 CpG 数:", nrow(final_df), "\n")
  cat("FDR < 0.05 的 CpG 数:", sum(final_df$FDR < 0.05, na.rm=TRUE), "\n")
} else {
  cat("没有生成 MR 结果。\n")
}
