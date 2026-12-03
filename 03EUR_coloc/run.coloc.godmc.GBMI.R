## coloc GoDMC (EUR 450K) × GBMI Asthma — 纯净成功结果版
Args <- commandArgs(trailingOnly = TRUE)
chrom <- Args[1]
cpu <- Args[2]

Sys.setenv(OPENBLAS_NUM_THREADS = 1)
Sys.setenv(OMP_NUM_THREADS = 1)

library(coloc)
library(dplyr)
library(doParallel)
library(data.table)

phenos <- c("Asthma")
BASE_MQTL <- "/data2/projects/bioinfo/yjiang/database/mqtl.ng2021.min.GoDMC"
BASE_GWAS <- "/data2/projects/bioinfo/shzhang/COLOCMR/eur_validation/strategy1b/tmp_data"
OUT_DIR   <- "/data2/projects/bioinfo/shzhang/As/03EUR_coloc/EUR_coloc_results"


dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

cpg_dt <- data.table(exposure = fread("/data2/projects/bioinfo/shzhang/As/03EUR_coloc/eur_450K_cpgs.txt", header=FALSE)$V1, platform = "450K-shared")

mqtl_file <- paste0(BASE_MQTL, "/hg38.fixref.assoc_meta_snp.fix-effect.chr", chrom)
if(!file.exists(mqtl_file)) {
  cat("mQTL file not found for chr:", chrom, "\n")
  quit(save="no", status=0)
}

mqtl_cols <- fread(mqtl_file, select=c("CpG"))
valid_cpgs <- unique(mqtl_cols$CpG)

cpg_keep <- cpg_dt[platform=="450K-shared" & exposure %in% valid_cpgs, unique(exposure)]
cat("目标 450K CpG 数 (chr", chrom, "):", length(cpg_keep), "\n")

if(length(cpg_keep) == 0) { quit(save="no", status=0) }

mqtl <- fread(mqtl_file, select=c("Marker.hg38","CpG","CpG_start","beta","se","pval","cistrans","freq_a1"))
setnames(mqtl, old=c("Marker.hg38","CpG_start","beta","se","pval","freq_a1"),
               new=c("SNP","Cpos","Beta","SE","Pval","MAF_orig"))
mqtl <- mqtl[CpG %in% cpg_keep & cistrans=="cis"]
mqtl[is.na(Beta), Beta:=0][is.na(SE), SE:=1]
mqtl[, MAF := ifelse(MAF_orig>0.5, 1-MAF_orig, MAF_orig)]

mqtlSampleSize <- 27750
frac_case <- 121940 / 1376071

temp_gwas <- paste0("/tmp/gwas_godmc_chr", chrom, ".txt")
gwas_file <- paste0(BASE_GWAS, "/", phenos[1], "_Bothsex_eur_inv_var_meta_GBMI_052021_nbbkgt1.txt.gz")
cmd <- paste0("zcat ", gwas_file, " | awk -v c=", chrom, " 'NR==1 || $1==c' > ", temp_gwas)
system(cmd)

gwas_dt <- fread(temp_gwas, select=c("#CHR","POS","REF","ALT","all_meta_AF","inv_var_meta_beta","inv_var_meta_sebeta","inv_var_meta_p","N_case","N_ctrl"))
setnames(gwas_dt, old=c("#CHR","POS","REF","ALT","all_meta_AF","inv_var_meta_beta","inv_var_meta_sebeta","inv_var_meta_p","N_case","N_ctrl"),
                    new=c("CHR","pos","REF","ALT","freq","b","se","p","ncase","nctrl"))
gwas_dt[, SNP := paste(CHR, pos, REF, ALT, sep=":")]
gwas_dt[, n := ncase + nctrl]
gwas_dt[, MAF := ifelse(freq>0.5, 1-freq, freq)]
gwas_dt <- gwas_dt[!duplicated(SNP)]
file.remove(temp_gwas)

out_file <- paste0(OUT_DIR, "/coloc.godmc.450k.success.chr", chrom, ".tsv")
header_line <- "CpG\tnsnps\tPP.H0.abf\tPP.H1.abf\tPP.H2.abf\tPP.H3.abf\tPP.H4.abf\tn_gwas_snps\tn_mqtl_orig_snps\tn_imputed_snps\tdrop_reason"
writeLines(header_line, out_file)

cl <- makeCluster(as.numeric(cpu))
registerDoParallel(cl)
clusterExport(cl, c("mqtl", "gwas_dt", "mqtlSampleSize", "frac_case"))

res_all <- foreach(cg=unique(cpg_keep), .packages=c("coloc","dplyr","data.table"), .combine=rbind) %dopar% {
  mqtl0 <- mqtl[CpG==cg][!duplicated(SNP)]
  n_mqtl_orig <- nrow(mqtl0)
  if (n_mqtl_orig == 0) return(NULL)

  Cpos <- mqtl0$Cpos[1]
  gwas0 <- gwas_dt[pos >= Cpos-1e6 & pos <= Cpos+1e6]
  n_gwas <- nrow(gwas0)
  if (n_gwas == 0) return(NULL)

  missing_snps <- setdiff(gwas0$SNP, mqtl0$SNP)
  n_imputed <- length(missing_snps)
  if (n_imputed > 0) {
    imputed_mqtl <- gwas0[SNP %in% missing_snps, .(SNP, MAF)]
    imputed_mqtl[, c("Cpos","Beta","SE","Pval") := .(Cpos, 0, 1, 1)]
    mqtl0 <- rbind(mqtl0, imputed_mqtl, fill=TRUE)
  }

  gwasfmt <- data.frame(pvalues=gwas0$p, N=gwas0$n, MAF=gwas0$MAF,
                        beta=gwas0$b, varbeta=gwas0$se^2, type="cc", snp=gwas0$SNP)
  gwasfmt <- gwasfmt[!is.na(gwasfmt$MAF) & gwasfmt$MAF>0.01, ]
  gwasfmt$s <- frac_case

  mqtlfmt <- data.frame(pvalues=mqtl0$Pval, N=mqtlSampleSize, MAF=mqtl0$MAF,
                        beta=mqtl0$Beta, varbeta=mqtl0$SE^2, type="quant", snp=mqtl0$SNP)
  mqtlfmt <- mqtlfmt[!is.na(mqtlfmt$MAF) & mqtlfmt$MAF>0.01, ]

  if (nrow(gwasfmt)==0 || nrow(mqtlfmt)==0) return(NULL)

  s <- tryCatch(coloc.abf(mqtlfmt, gwasfmt)$summary, error=function(e) NULL)
  if (is.null(s)) return(NULL)

  data.frame(CpG=cg, nsnps=as.numeric(s["nsnps"]),
             PP.H0.abf=as.numeric(s["PP.H0.abf"]), PP.H1.abf=as.numeric(s["PP.H1.abf"]),
             PP.H2.abf=as.numeric(s["PP.H2.abf"]), PP.H3.abf=as.numeric(s["PP.H3.abf"]),
             PP.H4.abf=as.numeric(s["PP.H4.abf"]),
             n_gwas_snps=n_gwas, n_mqtl_orig_snps=n_mqtl_orig, n_imputed_snps=n_imputed, drop_reason="OK")
}
stopCluster(cl)

if(!is.null(res_all) && nrow(res_all) > 0) {
  fwrite(res_all, file=out_file, sep="\t", row.names=F, col.names=F, append=T, quote=F)
  cat("GoDMC 完成 chr", chrom, "，有效写入行数：", nrow(res_all), "\n")
}
