suppressPackageStartupMessages({
  library(data.table)
})

GBMI       <- "/data2/projects/bioinfo/shzhang/COLOCMR/eur_validation/strategy1b/tmp_data/Asthma_Bothsex_eur_inv_var_meta_GBMI_052021_nbbkgt1.txt.gz"
BBJ        <- "/data2/projects/bioinfo/yjiang/database/gwas.bbj.220_traits.ng2021/3.lift_fixref/gwas.hg38.As.gz"
GODMC      <- "/data2/projects/bioinfo/yjiang/database/mqtl.ng2021.min.GoDMC/hg38.fixref.assoc_meta_snp.fix-effect"
EPIC       <- "/data2/projects/bioinfo/yjiang/database/mqtl.gb2023.EUR_EPIC/hg38.fixref.meQTL_full"
CMQTL_FULL <- "/data2/projects/bioinfo/yjiang/mqtl.cohorts/meta/split.metal"

calc_exact_log10p <- function(p_raw, beta_raw, se_raw) {
  p_str <- trimws(as.character(p_raw))
  beta  <- suppressWarnings(as.numeric(beta_raw))
  se    <- suppressWarnings(as.numeric(se_raw))
  res   <- rep(NA_real_, length(p_str))

  valid <- !is.na(p_str) & p_str != "" & p_str != "NA"
  if (any(valid)) {
    s <- tolower(gsub("^[<≤=\\s]+", "", p_str[valid]))
    has_exp <- grepl("e", s, fixed = TRUE)
    out_v <- rep(NA_real_, length(s))
    if (any(has_exp)) {
      parts <- strsplit(s[has_exp], "e", fixed = TRUE)
      mant <- suppressWarnings(as.numeric(vapply(parts, `[`, "", 1)))
      expo <- suppressWarnings(as.numeric(vapply(parts, `[`, "", 2)))
      ok <- !is.na(mant) & mant > 0 & !is.na(expo)
      tmp <- rep(NA_real_, sum(has_exp))
      tmp[ok] <- -(log10(mant[ok]) + expo[ok])
      out_v[has_exp] <- tmp
    }
    if (any(!has_exp)) {
      num_v <- suppressWarnings(as.numeric(s[!has_exp]))
      ok <- !is.na(num_v) & num_v > 0
      tmp <- rep(NA_real_, sum(!has_exp))
      tmp[ok] <- -log10(num_v[ok])
      out_v[!has_exp] <- tmp
    }
    res[valid] <- out_v
  }
  need_z <- (is.na(res) | !is.finite(res)) & !is.na(beta) & !is.na(se) & se > 0
  if (any(need_z)) {
    z <- abs(beta[need_z] / se[need_z])
    res[need_z] <- -(log(2) + pnorm(-z, log.p = TRUE)) / log(10)
  }
  res
}

meta <- data.table(
  gene = c("GSDMB", "STX1B", "SIK3"),
  cpg  = c("cg27435903", "cg05418781", "cg23111342"),
  chr  = c(17L, 16L, 11L),
  pos  = c(39909010L, 30993531L, 116986763L),
  plat = c("GoDMC", "GoDMC", "EPIC")
)
meta[, `:=`(lo = pos - 500000L, hi = pos + 500000L)]

dir.create("01data", showWarnings = FALSE, recursive = TRUE)
res_list <- list()

for (i in seq_len(nrow(meta))) {
  m <- meta[i]
  x_range_str <- sprintf("%d ~ %d", m$lo, m$hi)
  cat(sprintf(">>> Extracting %s (chr%d:%d-%d, %s, %s)...\n", m$gene, m$chr, m$lo, m$hi, m$cpg, m$plat))

  # 1. EUR GWAS (GBMI)
  g_eur <- fread(
    cmd = sprintf("zcat %s | awk -F'\\t' 'NR==1 || ($1==%d && $2>=%d && $2<=%d)'", GBMI, m$chr, m$lo, m$hi),
    colClasses = "character"
  )
  setnames(g_eur, 1:9, c("CHR", "POS", "REF", "ALT", "rsid", "AF", "beta_out_str", "se_out_str", "p_out_str"))
  g_eur[, `:=`(
    pos_gwas          = as.integer(POS),
    SNP_key           = paste0(CHR, ":", POS),
    SNP_id_gwas       = ifelse(is.na(rsid) | rsid == "" | rsid == ".", paste0(CHR, ":", POS, ":", REF, ":", ALT), rsid),
    beta_outcome      = as.numeric(beta_out_str),
    se_outcome        = as.numeric(se_out_str),
    neglog10P_outcome = calc_exact_log10p(p_out_str, beta_out_str, se_out_str)
  )]
  g_eur <- g_eur[order(-neglog10P_outcome)]
  g_eur <- unique(g_eur, by = "SNP_key")
  g_eur <- g_eur[, .(SNP_key, pos_gwas, SNP_id_gwas, beta_outcome, se_outcome, neglog10P_outcome)]

  # 2. EUR mQTL
  if (m$plat == "GoDMC") {
    e_eur <- fread(
      cmd = sprintf("awk -F'\\t' 'NR==1 {print; next} $4==\"%s\" {split($1,a,\":\"); if(a[2]>=%d && a[2]<=%d) print}' %s.chr%d", m$cpg, m$lo, m$hi, GODMC, m$chr),
      colClasses = "character"
    )
    setnames(e_eur, 1:10, c("Marker.hg38", "ref", "alt", "CpG", "CpG_chr", "CpG_start", "CpG_end", "beta_exp_str", "se_exp_str", "p_exp_str"))
    e_eur[, `:=`(
      SNP_key            = sub("^([0-9]+:[0-9]+):.*", "\\1", Marker.hg38),
      pos_exp            = as.integer(sub("^[0-9]+:([0-9]+):.*", "\\1", Marker.hg38)),
      SNP_id_exp         = Marker.hg38,
      beta_exposure      = as.numeric(beta_exp_str),
      se_exposure        = as.numeric(se_exp_str),
      neglog10P_exposure = calc_exact_log10p(p_exp_str, beta_exp_str, se_exp_str)
    )]
  } else {
    e_eur <- fread(
      cmd = sprintf("awk -F'\\t' 'NR==1 {print; next} $5==\"%s\" {split($1,a,\":\"); if(a[2]>=%d && a[2]<=%d) print}' %s.chr%d", m$cpg, m$lo, m$hi, EPIC, m$chr),
      colClasses = "character"
    )
    setnames(e_eur, 1:11, c("SNP.hg38", "SNP.hg19", "ref", "alt", "CpG", "CpG_chr", "CpG_start", "CpG_end", "beta_exp_str", "se_exp_str", "p_exp_str"))
    e_eur[, `:=`(
      SNP_key            = sub("^([0-9]+:[0-9]+):.*", "\\1", SNP.hg38),
      pos_exp            = as.integer(sub("^[0-9]+:([0-9]+):.*", "\\1", SNP.hg38)),
      SNP_id_exp         = SNP.hg38,
      beta_exposure      = as.numeric(beta_exp_str),
      se_exposure        = as.numeric(se_exp_str),
      neglog10P_exposure = calc_exact_log10p(p_exp_str, beta_exp_str, se_exp_str)
    )]
  }
  e_eur <- e_eur[order(-neglog10P_exposure)]
  e_eur <- unique(e_eur, by = "SNP_key")
  e_eur <- e_eur[, .(SNP_key, pos_exp, SNP_id_exp, beta_exposure, se_exposure, neglog10P_exposure)]

  # EUR Full Outer Join：保留全部 GBMI 结局 SNP + 全部 GoDMC/EPIC 暴露 SNP；
  # 凡是 EUR 结局有、暴露没有的 SNP，严格按原逻辑填补 imputed_null (0, 1, 0)！
  j_eur <- merge(g_eur, e_eur, by = "SNP_key", all = TRUE)
  j_eur[, pos := ifelse(!is.na(pos_gwas), pos_gwas, pos_exp)]
  j_eur[, SNP_id := ifelse(!is.na(SNP_id_gwas) & SNP_id_gwas != "", SNP_id_gwas, SNP_id_exp)]

  j_eur[, exposure_status := ifelse(!is.na(beta_exposure), "observed", "imputed_null")]
  j_eur[!is.na(neglog10P_outcome) & exposure_status == "imputed_null", `:=`(
    beta_exposure      = 0,
    se_exposure        = 1,
    neglog10P_exposure = 0
  )]
  j_eur[, `:=`(
    pop          = "EUR",
    platform     = m$plat,
    nearest_gene = m$gene,
    CpG          = m$cpg,
    chr          = paste0("chr", m$chr),
    X_axis_range = x_range_str
  )]

  # 3. EAS GWAS (BBJ 完整窗口全集)
  g_eas <- fread(
    cmd = sprintf("zcat %s | awk -F'\\t' 'NR==1 || ($1==%d && $3>=%d && $3<=%d)'", BBJ, m$chr, m$lo, m$hi),
    colClasses = "character"
  )
  setnames(g_eas, 1:10, c("CHR", "START", "END", "SNP", "A1", "A2", "freq", "b_str", "se_str", "p_str"))
  g_eas[, `:=`(
    pos_gwas          = as.integer(END),
    SNP_key           = sub("^([0-9]+:[0-9]+):.*", "\\1", SNP),
    SNP_id_gwas       = SNP,
    beta_outcome      = as.numeric(b_str),
    se_outcome        = as.numeric(se_str),
    neglog10P_outcome = calc_exact_log10p(p_str, b_str, se_str)
  )]
  g_eas <- g_eas[order(-neglog10P_outcome)]
  g_eas <- unique(g_eas, by = "SNP_key")
  g_eas <- g_eas[, .(SNP_key, pos_gwas, SNP_id_gwas, beta_outcome, se_outcome, neglog10P_outcome)]

  # 4. EAS mQTL (全量 split.metal/cis.chr* 完整窗口全集)
  tmp_eas <- sprintf("tmp/eas_%s.tsv", m$gene)
  system(sprintf("bash fast_extract_eas.sh %s %d %d %s %d %s", m$cpg, m$lo, m$hi, CMQTL_FULL, m$chr, tmp_eas))
  e_eas <- fread(tmp_eas, colClasses = "character")
  e_eas[, `:=`(
    pos_exp            = as.integer(Vpos),
    SNP_key            = sub("^([0-9]+:[0-9]+):.*", "\\1", VID),
    SNP_id_exp         = VID,
    beta_exposure      = as.numeric(Beta),
    se_exposure        = as.numeric(SE),
    neglog10P_exposure = calc_exact_log10p(Pval, Beta, SE)
  )]
  e_eas <- e_eas[order(-neglog10P_exposure)]
  e_eas <- unique(e_eas, by = "SNP_key")
  e_eas <- e_eas[, .(SNP_key, pos_exp, SNP_id_exp, beta_exposure, se_exposure, neglog10P_exposure)]

  # EAS Full Outer Join (all = TRUE)：BBJ 全集 + CMQTL 全集（不去交集）
  j_eas <- merge(g_eas, e_eas, by = "SNP_key", all = TRUE)
  j_eas[, pos := ifelse(!is.na(pos_gwas), pos_gwas, pos_exp)]
  j_eas[, SNP_id := ifelse(!is.na(SNP_id_gwas) & SNP_id_gwas != "", SNP_id_gwas, SNP_id_exp)]

  rs_map <- j_eur[grepl("^rs", SNP_id), .(SNP_key, rsid_eur = SNP_id)]
  j_eas <- merge(j_eas, rs_map, by = "SNP_key", all.x = TRUE)
  j_eas[!is.na(rsid_eur), SNP_id := rsid_eur]
  j_eas[, rsid_eur := NULL]

  j_eas[, `:=`(
    pop             = "EAS",
    platform        = "CMQTL",
    nearest_gene    = m$gene,
    CpG             = m$cpg,
    chr             = paste0("chr", m$chr),
    exposure_status = ifelse(!is.na(neglog10P_exposure), "observed", "gwas_only"),
    X_axis_range    = x_range_str
  )]

  keep_cols <- c("pop", "platform", "nearest_gene", "CpG", "chr", "SNP_key", "SNP_id", "pos",
                 "beta_exposure", "se_exposure", "neglog10P_exposure",
                 "beta_outcome", "se_outcome", "neglog10P_outcome",
                 "exposure_status", "X_axis_range")

  res_list[[i]] <- rbind(j_eur[, ..keep_cols], j_eas[, ..keep_cols])
}

final_raw <- rbindlist(res_list)
fwrite(final_raw, "01data/master_all_rawP.tsv", sep = "\t", na = "NA")

cat("\n================ STEP 1 SUMMARY ================\n")
print(final_raw[, .(
  Total_Rows       = .N,
  Observed_mQTL    = sum(exposure_status == "observed"),
  Imputed_Null     = sum(exposure_status == "imputed_null"),
  Observed_GWAS    = sum(!is.na(neglog10P_outcome))
), by = .(nearest_gene, pop, platform)])
