suppressPackageStartupMessages({
  library(data.table)
  library(TwoSampleMR)
})

base_dir   <- "/data2/projects/bioinfo/shzhang/As/06eQTL_MR/GTEx"
gtex_dir   <- "/data2/projects/bioinfo/yjiang/database/eqtl.gtex_v8/singleTissue.cis_QTL/GTEx_Analysis_v8_eQTL"
gwas_file  <- "/data2/projects/bioinfo/shzhang/COLOCMR/eur_validation/strategy1b/tmp_data/Asthma_Bothsex_eur_inv_var_meta_GBMI_052021_nbbkgt1.txt.gz"
plink_bin  <- "/data2/projects/bioinfo/rche/software/plink1.9/plink"
ref_prefix <- "/data2/projects/bioinfo/yjiang/database/1000G_phase3_b38_lifted/plinkfile/EUR/convert2pos/1000gp3_EUR_GRCh38_chr"
tmpdir     <- file.path(base_dir, "tmp_5genes")
cache_dir  <- file.path(tmpdir, "gbmi_by_chr")

dir.create(file.path(tmpdir, "clump"), showWarnings = FALSE, recursive = TRUE)
dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)

targets <- data.table(
  gene    = c("IL6R", "FCER1G", "GSDMB", "STX1B", "AHI1"),
  ens     = c("ENSG00000160712", "ENSG00000158869", "ENSG00000073605", "ENSG00000099365", "ENSG00000135541"),
  chr_num = c("1", "1", "17", "16", "6")
)

col_order <- c(
  "Gene", "Platform", "Tissue", "nIV", "SNP_details", "Mean_F",
  "Method_Main", "Beta_Main", "SE_Main", "P_Main",
  "Beta_Egger", "SE_Egger", "P_Egger",
  "Beta_WM", "SE_WM", "P_WM",
  "Q", "Q_df", "P_het",
  "Egger_Intercept", "se_intercept", "p_intercept"
)

Sys.setlocale("LC_COLLATE", "C")
tissues <- list.files(gtex_dir, pattern = "\\.v8\\.signif_variant_gene_pairs\\.txt\\.gz$", full.names = FALSE)
tissues <- sort(sub("\\.v8\\.signif_variant_gene_pairs\\.txt\\.gz$", "", tissues))
cat(sprintf("检测到 GTEx v8 组织总数: %d\n", length(tissues)))
stopifnot(length(tissues) == 49)

gbmi_list <- list()
for (c_num in unique(targets$chr_num)) {
  chr_tsv <- file.path(cache_dir, paste0("chr", c_num, ".tsv"))
  if (!file.exists(chr_tsv) || file.size(chr_tsv) == 0) {
    cmd <- sprintf("zcat %s | awk -F'\\t' 'NR==1 || ($1==\"%s\" && $5!=\"NA\" && $5!=\"\")' > %s", shQuote(gwas_file), c_num, shQuote(chr_tsv))
    stopifnot(system(cmd) == 0)
  }
  gwas_dt <- fread(chr_tsv)
  setnames(gwas_dt, c("#CHR", "POS", "REF", "ALT", "rsid", "eaf", "beta", "se", "p", "het_p", "direction", "N_case", "N_ctrl", "ndata", "nbbk", "flip", "diffAF"))
  gwas_dt <- gwas_dt[!is.na(rsid) & rsid != "NA" & rsid != ""]
  gwas_dt[, snp_key := toupper(paste(`#CHR`, POS, REF, ALT, sep = ":"))]
  gwas_dt <- unique(gwas_dt, by = "snp_key")
  gbmi_list[[c_num]] <- gwas_dt[, .(snp_key, rsid, eaf, beta, se, p, REF, ALT)]
}

for (g_i in seq_len(nrow(targets))) {
  gene    <- targets$gene[g_i]
  ens     <- targets$ens[g_i]
  chr_num <- targets$chr_num[g_i]
  outdir  <- file.path(base_dir, paste0("res_", gene))
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

  gwas_sub  <- gbmi_list[[chr_num]]
  rs_map    <- setNames(gwas_sub$rsid, gwas_sub$snp_key)
  bfile_chr <- paste0(ref_prefix, chr_num)
  cat(sprintf("\n=== 开始处理 %s (%s, chr%s) ===\n", gene, ens, chr_num))
  gene_res_list <- list()

  for (tissue in tissues) {
    part_file <- file.path(outdir, sprintf("%s__%s.tsv", gene, tissue))
    if (file.exists(part_file) && file.size(part_file) > 100) {
      prev_dt <- tryCatch(fread(part_file), error = function(e) NULL)
      if (!is.null(prev_dt) && all(col_order %in% names(prev_dt))) {
        gene_res_list[[length(gene_res_list) + 1]] <- prev_dt[, ..col_order]
        next
      }
    }

    gtex_gz  <- file.path(gtex_dir, paste0(tissue, ".v8.signif_variant_gene_pairs.txt.gz"))
    tmp_gtex <- file.path(tmpdir, sprintf("gtex_%s_%s.tsv", gene, tissue))
    system(sprintf("zcat %s | awk -F'\\t' 'NR==1 || ($2 ~ /^%s(\\.|$)/ && $7+0 < 1e-5)' > %s", shQuote(gtex_gz), ens, shQuote(tmp_gtex)))

    dat <- tryCatch(fread(tmp_gtex), error = function(e) NULL)
    unlink(tmp_gtex)
    if (is.null(dat) || nrow(dat) == 0) next

    parts <- tstrsplit(dat$variant_id, "_", fixed = TRUE)
    dat[, `:=`(chr_parsed = sub("^chr", "", parts[[1]]), pos = parts[[2]], ref = toupper(parts[[3]]), alt = toupper(parts[[4]]))]
    dat <- dat[chr_parsed == chr_num]
    if (nrow(dat) == 0) next
    dat[, snp_key := toupper(paste(chr_parsed, pos, ref, alt, sep = ":"))]
    dat <- unique(dat, by = "snp_key")

    m <- merge(dat[, .(snp_key, slope, slope_se, ref, alt, maf, pval_nominal)], gwas_sub, by = "snp_key")
    if (nrow(m) == 0) next
    stopifnot(!anyDuplicated(m$snp_key))

    clump_in  <- file.path(tmpdir, "clump", sprintf("%s__%s_in.txt", gene, tissue))
    clump_out <- file.path(tmpdir, "clump", sprintf("%s__%s_out", gene, tissue))
    unlink(paste0(clump_out, c(".clumped", ".log", ".nosex")))

    fwrite(m[, .(SNP = snp_key, P = pval_nominal)], clump_in, sep = "\t")
    system(paste(shQuote(plink_bin), "--bfile", shQuote(bfile_chr), "--clump", shQuote(clump_in),
      "--clump-p1 1e-5 --clump-p2 1e-5 --clump-r2 0.001 --clump-kb 10000 --clump-snp-field SNP --clump-field P --out", shQuote(clump_out)),
      ignore.stdout = TRUE, ignore.stderr = TRUE)

    if (!file.exists(paste0(clump_out, ".clumped"))) next
    clump_res <- tryCatch(fread(paste0(clump_out, ".clumped")), error = function(e) NULL)
    if (is.null(clump_res) || nrow(clump_res) == 0) next

    m <- m[snp_key %in% unique(trimws(as.character(clump_res$SNP)))]
    if (nrow(m) == 0) next

    m_df <- as.data.frame(m)
    expo <- tryCatch(format_data(m_df, type = "exposure", snp_col = "snp_key", beta_col = "slope",
      se_col = "slope_se", effect_allele_col = "alt", other_allele_col = "ref", eaf_col = "maf", pval_col = "pval_nominal"), error = function(e) NULL)
    outd <- tryCatch(format_data(m_df, type = "outcome", snp_col = "snp_key", beta_col = "beta",
      se_col = "se", effect_allele_col = "ALT", other_allele_col = "REF", eaf_col = "eaf", pval_col = "p"), error = function(e) NULL)
    if (is.null(expo) || is.null(outd)) next

    dat_mr <- tryCatch(harmonise_data(expo, outd, action = 2), error = function(e) NULL)
    if (is.null(dat_mr) || nrow(dat_mr) == 0) next
    dat_mr <- dat_mr[dat_mr$mr_keep == TRUE, ]
    if (nrow(dat_mr) == 0) next

    F_each <- (dat_mr$beta.exposure / dat_mr$se.exposure)^2
    keep_f <- which(!is.na(F_each) & F_each > 10)
    dat_mr <- dat_mr[keep_f, ]; F_each <- F_each[keep_f]; nIV <- nrow(dat_mr)
    if (nIV == 0) next

    method_list <- if (nIV == 1) c("mr_wald_ratio") else if (nIV == 2) c("mr_ivw") else c("mr_ivw", "mr_egger_regression", "mr_weighted_median")
    r <- tryCatch(mr(dat_mr, method_list = method_list), error = function(e) NULL)
    if (is.null(r) || nrow(r) == 0) next

    get_val <- function(meth, col) { v <- r[[col]][r$method == meth]; if (length(v) > 0) as.numeric(v[1]) else NA_real_ }

    if (nIV == 1) {
      method_main <- "Wald ratio"
      b_main <- get_val("Wald ratio", "b"); se_main <- get_val("Wald ratio", "se"); p_main <- get_val("Wald ratio", "pval")
    } else {
      method_main <- "Inverse variance weighted"
      b_main <- get_val("Inverse variance weighted", "b"); se_main <- get_val("Inverse variance weighted", "se"); p_main <- get_val("Inverse variance weighted", "pval")
    }
    if (is.na(b_main) || is.na(p_main)) next

    b_egger <- se_egger <- p_egger <- b_wm <- se_wm <- p_wm <- NA_real_
    Q_val <- Q_df_val <- P_het_val <- e_int <- se_int <- p_int <- NA_real_

    if (nIV >= 2) {
      het <- tryCatch(mr_heterogeneity(dat_mr, methods = "mr_ivw"), error = function(e) NULL)
      if (!is.null(het) && nrow(het) > 0 && !is.na(het$Q[1])) {
        Q_val <- as.numeric(het$Q[1]); Q_df_val <- as.numeric(het$Q_df[1]); P_het_val <- as.numeric(het$Q_pval[1])
      } else {
        b_iv <- dat_mr$beta.outcome / dat_mr$beta.exposure
        w_iv <- 1 / ((dat_mr$se.outcome / dat_mr$beta.exposure)^2)
        b_fe <- sum(w_iv * b_iv) / sum(w_iv)
        Q_val <- sum(w_iv * (b_iv - b_fe)^2); Q_df_val <- as.numeric(nIV - 1); P_het_val <- pchisq(Q_val, df = Q_df_val, lower.tail = FALSE)
      }
    }
    if (nIV >= 3) {
      b_egger <- get_val("MR Egger", "b"); se_egger <- get_val("MR Egger", "se"); p_egger <- get_val("MR Egger", "pval")
      b_wm <- get_val("Weighted median", "b"); se_wm <- get_val("Weighted median", "se"); p_wm <- get_val("Weighted median", "pval")
      plei <- tryCatch(mr_pleiotropy_test(dat_mr), error = function(e) NULL)
      if (!is.null(plei) && nrow(plei) > 0) {
        e_int <- as.numeric(plei$egger_intercept[1]); se_int <- as.numeric(plei$se[1]); p_int <- as.numeric(plei$pval[1])
      }
    }

    rs_vec <- rs_map[dat_mr$SNP]
    snp_str <- paste(ifelse(is.na(rs_vec), dat_mr$SNP, rs_vec), collapse = ",")

    res_row <- data.table(
      Gene = gene, Platform = "GTEx_v8", Tissue = tissue, nIV = as.integer(nIV),
      SNP_details = snp_str, Mean_F = mean(F_each),
      Method_Main = method_main, Beta_Main = b_main, SE_Main = se_main, P_Main = p_main,
      Beta_Egger = b_egger, SE_Egger = se_egger, P_Egger = p_egger,
      Beta_WM = b_wm, SE_WM = se_wm, P_WM = p_wm,
      Q = Q_val, Q_df = Q_df_val, P_het = P_het_val,
      Egger_Intercept = e_int, se_intercept = se_int, p_intercept = p_int
    )
    setcolorder(res_row, col_order)
    fwrite(res_row, part_file, sep = "\t", na = "NA")
    cat(sprintf("  [OK] %-42s | nIV=%d | P=%.3e\n", tissue, nIV, p_main))
    gene_res_list[[length(gene_res_list) + 1]] <- res_row
  }

  merged_file <- file.path(outdir, sprintf("%s_49tissues_MR.tsv", gene))
  if (length(gene_res_list) > 0) {
    merged_dt <- rbindlist(gene_res_list, use.names = TRUE, fill = TRUE)
    setcolorder(merged_dt, col_order)
    fwrite(merged_dt, merged_file, sep = "\t", na = "NA")
    cat(sprintf("==> %s 合并完成！有效组织行数 = %d，文件: %s\n", gene, nrow(merged_dt), merged_file))
  }
}
cat("ALL DONE, 5 genes completed\n")
