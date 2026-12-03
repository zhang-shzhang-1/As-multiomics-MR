suppressPackageStartupMessages({
  library(data.table)
})

LD_EUR_DIR <- "/data2/projects/bioinfo/yjiang/database/1000G_phase3_b38_lifted/plinkfile/EUR/convert2pos/1000gp3_EUR_GRCh38_chr"
LD_EAS_DIR <- "/data2/projects/bioinfo/yjiang/database/1000G_phase3_b38_lifted/plinkfile/EAS/1000gp3_EAS_GRCh38_chr"
PLINK_BIN  <- "/data2/projects/bioinfo/rche/software/plink1.9/plink"

dt <- fread("01data/master_all_rawP.tsv")
dt[, r2 := NA_real_]

dir.create("tmp_ld", showWarnings = FALSE, recursive = TRUE)

lead_summary <- list()
k <- 1L

for (g in unique(dt$nearest_gene)) {
  for (p_grp in c("EUR", "EAS")) {
    idx <- which(dt$nearest_gene == g & dt$pop == p_grp)
    if (length(idx) == 0) next
    sub_dt <- dt[idx]

    # 1. 提取该群体 GWAS 最显著 Lead SNP
    max_gwas <- max(sub_dt$neglog10P_outcome, na.rm = TRUE)
    cand <- sub_dt[abs(neglog10P_outcome - max_gwas) < 1e-9]
    cand <- cand[order(-neglog10P_exposure, !grepl("^rs", SNP_id))]
    lead_row <- cand[1]

    lead_pos <- lead_row$pos
    lead_id  <- lead_row$SNP_id
    chr_num  <- as.integer(sub("^chr", "", lead_row$chr))
    bounds   <- as.integer(trimws(strsplit(lead_row$X_axis_range, "~")[[1]]))
    lo <- bounds[1]; hi <- bounds[2]

    # 2. 在对应人群 1000G .bim 文件中匹配 Lead SNP（精确匹配 -> ±1 bp 容差 -> 5kb 最近邻）
    bfile_prefix <- paste0(if (p_grp == "EUR") LD_EUR_DIR else LD_EAS_DIR, chr_num)
    bim_file <- paste0(bfile_prefix, ".bim")

    bim_sub <- fread(
      cmd = sprintf("awk '$1==%d && $4>=%d && $4<=%d {print $2, $4}' %s", chr_num, lo - 10, hi + 10, bim_file),
      header = FALSE, col.names = c("VAR_ID", "BP")
    )

    lead_var <- bim_sub[BP == lead_pos, VAR_ID][1]
    match_note <- "exact_pos"
    if (is.na(lead_var)) {
      bim_1bp <- bim_sub[abs(BP - lead_pos) <= 1L]
      if (nrow(bim_1bp) > 0) {
        best_1bp <- bim_1bp[order(abs(BP - lead_pos))][1]
        lead_var <- best_1bp$VAR_ID
        match_note <- sprintf("shift_%+dbp", best_1bp$BP - lead_pos)
      } else {
        bim_sub[, dist := abs(BP - lead_pos)]
        if (nrow(bim_sub) > 0 && min(bim_sub$dist) <= 5000L) {
          best_r <- bim_sub[which.min(dist)]
          lead_var <- best_r$VAR_ID
          match_note <- sprintf("nearest_%dbp", best_r$dist)
        } else {
          match_note <- "not_in_1000G"
        }
      }
    }

    # 3. 运行 PLINK 计算窗口内 r2，回填时同样支持 ±1 bp 容差替代
    n_exact_r2 <- 0L
    n_1bp_r2   <- 0L
    if (!is.na(lead_var)) {
      out_prefix <- sprintf("tmp_ld/ld_%s_%s", g, p_grp)
      plink_cmd <- sprintf(
        "%s --bfile %s --chr %d --from-bp %d --to-bp %d --r2 --ld-snp %s --ld-window-kb 1000 --ld-window 99999 --ld-window-r2 0 --out %s >/dev/null 2>&1",
        PLINK_BIN, bfile_prefix, chr_num, lo - 10, hi + 10, lead_var, out_prefix
      )
      system(plink_cmd)
      ld_file <- paste0(out_prefix, ".ld")
      if (file.exists(ld_file)) {
        ld_dt <- fread(ld_file)
        ld_dt <- ld_dt[order(-R2)]
        ld_dt <- unique(ld_dt, by = "BP_B")

        # 3a. 精确坐标匹配
        m_exact <- match(dt$pos[idx], ld_dt$BP_B)
        r2_vec  <- ld_dt$R2[m_exact]
        n_exact_r2 <- sum(!is.na(r2_vec))

        # 3b. 对未命中的 SNP，依次用 pos - 1 和 pos + 1 替代回填
        miss_local <- which(is.na(r2_vec))
        if (length(miss_local) > 0) {
          miss_pos <- dt$pos[idx[miss_local]]
          r2_minus1 <- ld_dt$R2[match(miss_pos - 1L, ld_dt$BP_B)]
          r2_plus1  <- ld_dt$R2[match(miss_pos + 1L, ld_dt$BP_B)]
          r2_1bp    <- pmax(r2_minus1, r2_plus1, na.rm = TRUE)
          r2_1bp[!is.finite(r2_1bp)] <- NA_real_

          r2_vec[miss_local] <- r2_1bp
          n_1bp_r2 <- sum(!is.na(r2_1bp))
        }

        dt$r2[idx] <- r2_vec
        # 确保 Lead SNP 自身 r2 = 1.0
        dt$r2[idx[dt$pos[idx] == lead_pos]] <- 1.0
      }
    }

    lead_summary[[k]] <- data.table(
      gene           = g,
      pop            = p_grp,
      GWAS_Lead_ID   = lead_id,
      Lead_pos       = lead_pos,
      bim_VAR_ID     = ifelse(is.na(lead_var), "NA", lead_var),
      lead_match     = match_note,
      GWAS_neglog10P = round(lead_row$neglog10P_outcome, 2),
      mQTL_neglog10P = round(lead_row$neglog10P_exposure, 2),
      n_total        = length(idx),
      r2_exact       = n_exact_r2,
      r2_plus_1bp    = n_1bp_r2,
      r2_total       = sum(!is.na(dt$r2[idx]))
    )
    k <- k + 1L
  }
}

fwrite(dt, "01data/master_all_withLD.tsv", sep = "\t", na = "NA")

cat("\n================ STEP 2 SUMMARY: GWAS LEAD SNPs & PLINK r2 (±1bp TOLERANCE) ================\n")
print(rbindlist(lead_summary))
