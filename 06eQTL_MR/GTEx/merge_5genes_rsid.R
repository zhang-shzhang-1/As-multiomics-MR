suppressPackageStartupMessages(library(data.table))

base_dir  <- "/data2/projects/bioinfo/shzhang/As/06eQTL_MR/GTEx"
cache_dir <- file.path(base_dir, "tmp_5genes", "gbmi_by_chr")
gwas_file <- "/data2/projects/bioinfo/shzhang/COLOCMR/eur_validation/strategy1b/tmp_data/Asthma_Bothsex_eur_inv_var_meta_GBMI_052021_nbbkgt1.txt.gz"
genes     <- c("IL6R", "FCER1G", "GSDMB", "STX1B", "AHI1")

col_order <- c(
  "Gene", "Platform", "Tissue", "nIV", "SNP_details", "Mean_F",
  "Method_Main", "Beta_Main", "SE_Main", "P_Main",
  "Beta_Egger", "SE_Egger", "P_Egger",
  "Beta_WM", "SE_WM", "P_WM",
  "Q", "Q_df", "P_het",
  "Egger_Intercept", "se_intercept", "p_intercept"
)

# 1. 读取 5 个基因结果表
res_all <- list()
for (g in genes) {
  outdir <- file.path(base_dir, paste0("res_", g))
  m_file <- file.path(outdir, sprintf("%s_49tissues_MR.tsv", g))
  if (file.exists(m_file) && file.size(m_file) > 100) {
    dt <- fread(m_file)
  } else {
    p_files <- sort(list.files(outdir, pattern = sprintf("^%s__.*\\.tsv$", g), full.names = TRUE))
    if (length(p_files) == 0) next
    dt <- rbindlist(lapply(p_files, fread), use.names = TRUE, fill = TRUE)
  }
  setcolorder(dt, col_order)
  res_all[[length(res_all) + 1]] <- dt
}

merged_all <- rbindlist(res_all, use.names = TRUE, fill = TRUE)
setcolorder(merged_all, col_order)

# 2. 检查是否还有未转成 rsID 的四联 key，仅按需查询那几个坐标（极省内存）
all_tokens <- unique(trimws(unlist(strsplit(as.character(merged_all$SNP_details), ","))))
need_map   <- all_tokens[!grepl("^rs", all_tokens, ignore.case = TRUE) & nzchar(all_tokens)]

if (length(need_map) > 0) {
  cat(sprintf("发现 %d 个非 rs 编号位点，正在按需精确查找 rsID...\n", length(need_map)))
  rs_dict <- character(0)
  for (tok in need_map) {
    pts <- strsplit(toupper(tok), ":")[[1]]
    if (length(pts) != 4) next
    chr_tsv <- file.path(cache_dir, paste0("chr", pts[1], ".tsv"))
    cmd <- if (file.exists(chr_tsv) && file.size(chr_tsv) > 0) {
      sprintf("awk -F'\\t' '$2==\"%s\" && toupper($3)==\"%s\" && toupper($4)==\"%s\" {print $5; exit}' %s",
              pts[2], pts[3], pts[4], shQuote(chr_tsv))
    } else {
      sprintf("zcat %s | awk -F'\\t' '$1==\"%s\" && $2==\"%s\" && toupper($3)==\"%s\" && toupper($4)==\"%s\" {print $5; exit}'",
              shQuote(gwas_file), pts[1], pts[2], pts[3], pts[4])
    }
    hit <- system(cmd, intern = TRUE)
    if (length(hit) > 0 && nzchar(hit[1]) && hit[1] != "NA") rs_dict[tok] <- hit[1]
  }
  merged_all[, SNP_details := sapply(strsplit(as.character(SNP_details), ","), function(items) {
    items <- trimws(items)
    mapped <- ifelse(items %in% names(rs_dict), rs_dict[items], items)
    paste(mapped, collapse = ",")
  })]
}

final_out <- file.path(base_dir, "GTEx_5genes_49tissues_MR_merged.tsv")
fwrite(merged_all, final_out, sep = "\t", na = "NA")
cat(sprintf("==> 5 基因合并完成！总行数 = %d，总列数 = %d，输出文件: %s\n",
            nrow(merged_all), ncol(merged_all), final_out))
