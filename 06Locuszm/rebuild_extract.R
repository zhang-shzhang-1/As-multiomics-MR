suppressPackageStartupMessages({
  library(data.table)
})

BBJ="/data2/projects/bioinfo/yjiang/database/gwas.bbj.220_traits.ng2021/3.lift_fixref/gwas.hg38.As.gz"
GBMI="/data2/projects/bioinfo/shzhang/COLOCMR/eur_validation/strategy1b/tmp_data/Asthma_Bothsex_eur_inv_var_meta_GBMI_052021_nbbkgt1.txt.gz"
GODMC="/data2/projects/bioinfo/yjiang/database/mqtl.ng2021.min.GoDMC/hg38.fixref.assoc_meta_snp.fix-effect"
EPIC="/data2/projects/bioinfo/yjiang/database/mqtl.gb2023.EUR_EPIC/hg38.fixref.meQTL_full"
CMQTL_450K="/data2/projects/bioinfo/yjiang/mqtl.cohorts/coloc/coloc.bbj/mqtl.dftj_match450K"
CMQTL_EPIC="/data2/projects/bioinfo/yjiang/mqtl.cohorts/coloc/coloc.bbj/mqtl.dftj_epic_spec"

calc_logp <- function(p, beta, se) {
  p <- suppressWarnings(as.numeric(p))
  beta <- suppressWarnings(as.numeric(beta))
  se <- suppressWarnings(as.numeric(se))
  p_bad <- is.na(p) | p == 0
  z <- abs(beta / se)
  p_calc <- 2 * pnorm(-z)
  p[!p_bad] <- p[!p_bad]
  p[p_bad] <- p_calc[p_bad]
  -log10(pmax(p, .Machine$double.xmin))
}

meta <- data.table(
  gene = c("GSDMB","STX1B","SIK3"),
  cpg = c("cg27435903","cg05418781","cg23111342"),
  chr = c(17L,16L,11L),
  pos = c(39909010L, 30993531L, 116986763L),
  plat = c("450K","450K","EPIC")
)
meta[, lo := pos - 500000]
meta[, hi := pos + 500000]

res <- list()
for (i in 1:nrow(meta)) {
  m <- meta[i]
  lo <- m$lo; hi <- m$hi; chrnum <- m$chr

  # EUR GWAS
  cmd_g_eur <- sprintf("zcat %s | awk -F'\\t' 'NR==1 || ($1==%d && $2>=%d && $2<=%d)'", GBMI, chrnum, lo, hi)
  g_eur <- fread(cmd=cmd_g_eur)
  setnames(g_eur, c("#CHR","POS","REF","ALT","rsid","AF","beta","se","p","het_p","direction","N_case","N_ctrl","ndata","nbbk","flip","diffAF"))
  g_eur[, `:=`(SNP_key = paste0(`#CHR`, ":", POS), SNP_id = rsid)]
  g_eur[, neglog10P := calc_logp(p, beta, se)]
  g_eur <- g_eur[, .(SNP_key, SNP_id, beta_outcome = beta, se_outcome = se, neglog10P_outcome = neglog10P)]

  # EUR mQTL
  if (m$plat == "450K") {
    cmd_e_eur <- sprintf("cat %s.chr%d | awk -F'\\t' 'NR==1 || ($4==\"%s\" && $6>=%d && $6<=%d)'", GODMC, chrnum, m$cpg, lo, hi)
    e_eur <- fread(cmd=cmd_e_eur)
    setnames(e_eur, c("Marker.hg38","ref","alt","CpG","CpG_chr","CpG_start","CpG_end","beta","se","pval","cistrans","freq_a1","freq_se","num_studies","direction","hetpval"))
    e_eur[, SNP_key := sub("^([0-9]+:[0-9]+):.*", "\\1", Marker.hg38)]
    e_eur[, neglog10P := calc_logp(pval, beta, se)]
    e_eur <- e_eur[, .(SNP_key, SNP_id_exp = Marker.hg38, beta_exp = beta, se_exp = se, neglog10P_exp = neglog10P)]
  } else {
    cmd_e_eur <- sprintf("cat %s.chr%d | awk -F'\\t' 'NR==1 || ($5==\"%s\" && $7>=%d && $7<=%d)'", EPIC, chrnum, m$cpg, lo, hi)
    e_eur <- fread(cmd=cmd_e_eur)
    setnames(e_eur, c("SNP.hg38","SNP.hg19","ref","alt","CpG","CpG_chr","CpG_start","CpG_end","beta","se","pval","cistrans","MAF","n_samples","n_studies","direction"))
    e_eur[, SNP_key := sub("^([0-9]+:[0-9]+):.*", "\\1", SNP.hg38)]
    e_eur[, neglog10P := calc_logp(pval, beta, se)]
    e_eur <- e_eur[, .(SNP_key, SNP_id_exp = SNP.hg38, beta_exp = beta, se_exp = se, neglog10P_exp = neglog10P)]
  }
  e_eur <- unique(e_eur, by="SNP_key")

  # EUR merge
  j_eur <- merge(g_eur, e_eur, by="SNP_key", all.x=TRUE)
  j_eur[is.na(beta_exp), `:=`(beta_exp=0, se_exp=1, neglog10P_exp=0, exposure_status="imputed_null")]
  j_eur[!is.na(beta_exp) & is.na(exposure_status), exposure_status := "observed"]
  j_eur[, `:=`(pop="EUR", platform=m$plat, nearest_gene=m$gene, CpG=m$cpg, chr=paste0("chr", chrnum))]

  # 如果 SNP_id 是 NA，用 exposure 的 SNP_id 补
  j_eur[is.na(SNP_id), SNP_id := SNP_id_exp]

  # EAS GWAS
  cmd_g_eas <- sprintf("zcat %s | awk -F'\\t' 'NR==1 || ($1==%d && $2>=%d && $2<=%d)'", BBJ, chrnum, lo, hi)
  g_eas <- fread(cmd=cmd_g_eas)
  setnames(g_eas, c("#CHR","START","END","SNP","A1","A2","freq","b","se","p","n","orig_SNP"))
  g_eas[, SNP_key := sub("^([0-9]+:[0-9]+):.*", "\\1", SNP)]
  g_eas[, neglog10P := calc_logp(p, b, se)]
  g_eas <- g_eas[, .(SNP_key, SNP_id, beta_outcome = b, se_outcome = se, neglog10P_outcome = neglog10P)]

  # EAS mQTL
  if (m$plat == "450K") {
    cmd_e_eas <- sprintf("cat %s/cis.chr%d | awk -F'\\t' 'NR==1 || ($1==\"%s\" && $2>=%d && $2<=%d)'", CMQTL_450K, chrnum, m$cpg, lo, hi)
  } else {
    cmd_e_eas <- sprintf("cat %s/cis.chr%d | awk -F'\\t' 'NR==1 || ($1==\"%s\" && $2>=%d && $2<=%d)'", CMQTL_EPIC, chrnum, m$cpg, lo, hi)
  }
  e_eas <- fread(cmd=cmd_e_eas)
  setnames(e_eas, c("CpG","Cpos","SNP","Pval","Beta","SE"))
  e_eas[, SNP_key := sub("^([0-9]+:[0-9]+):.*", "\\1", SNP)]
  e_eas[, neglog10P := calc_logp(Pval, Beta, SE)]
  e_eas <- e_eas[, .(SNP_key, SNP_id_exp = SNP, beta_exp = Beta, se_exp = SE, neglog10P_exp = neglog10P)]
  e_eas <- unique(e_eas, by="SNP_key")

  # EAS merge (inner join)
  j_eas <- merge(g_eas, e_eas, by="SNP_key")
  j_eas[, `:=`(pop="EAS", platform="CMQTL", nearest_gene=m$gene, CpG=m$cpg, chr=paste0("chr", chrnum), exposure_status="observed")]

  cols <- c("pop","platform","nearest_gene","CpG","chr","SNP_key","SNP_id",
            "beta_exp","se_exp","neglog10P_exp","beta_outcome","se_outcome","neglog10P_outcome","exposure_status")
  res[[i]] <- rbind(j_eur[, ..cols], j_eas[, ..cols], fill=TRUE)
}

final <- rbindlist(res, fill=TRUE)
setnames(final, c("beta_exp","se_exp","neglog10P_exp"), c("beta_exposure","se_exposure","neglog10P_exposure"))

fwrite(final, "01data/master_all_rawP.tsv", sep="\t")
cat("DONE\n")
