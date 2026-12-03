#!/bin/bash
#SBATCH --job-name=precise_qtm_v3
#SBATCH --partition=cu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=20G
#SBATCH --output=/data2/projects/bioinfo/shzhang/As/04EUR_mr/05_40cpg_mr/logs/precise_qtm_v3.out

/home/yjiang/miniconda3/envs/R/bin/Rscript --vanilla - << 'R_EOF'
suppressPackageStartupMessages({ library(data.table) })
options(warn = 1)

BASE_DIR <- "/data2/projects/bioinfo/shzhang/As/04EUR_mr/05_40cpg_mr"
ANNO_FILE <- file.path(BASE_DIR, "03_mr_res/ULTIMATE_37_annotated.tsv")

# 1. 读取注释表
anno <- fread(ANNO_FILE, data.table=FALSE)
targets <- anno[, c("CpG", "UCSC_RefGene_Name")]

# ==========================================
# 2. 匹配 pQTM (保留 Effect, StdErr, P-value)
# ==========================================
cat("开始精确匹配 pQTM (保留完整统计量)...\n")
pqtm_dir <- "/home/zwzhu/zwzhu/9.immune/pQTM/model.meta_DFTJ_SY/res/"
pqtm_files <- list.files(pqtm_dir, pattern="\\.tbl$", full.names=TRUE)

pqtm_res <- list()
for(f in pqtm_files) {
    pqtm_gene <- sub(".*pQTM\\.", "", basename(f))
    pqtm_gene <- sub("\\.resi_lm1\\.tbl", "", pqtm_gene)
    
    # 先判断基因是否在名单里
    matched_cpgs <- targets$CpG[grepl(pqtm_gene, targets$UCSC_RefGene_Name)]
    if(length(matched_cpgs) == 0) next
    
    # 读取所需的全部列
    d <- tryCatch(fread(f, select=c("MarkerName", "Effect", "StdErr", "P-value"), data.table=FALSE), error=function(e) NULL)
    if(is.null(d) || nrow(d) == 0) next
    
    hit <- d[d$MarkerName %in% matched_cpgs & d$`P-value` < 0.05, ]
    if(nrow(hit) > 0) {
        hit$pQTM_Gene <- pqtm_gene
        pqtm_res[[length(pqtm_res)+1]] <- hit
    }
}
pqtm_final <- rbindlist(pqtm_res, fill=TRUE)
if(nrow(pqtm_final) > 0) {
    setnames(pqtm_final, old=c("MarkerName", "P-value"), new=c("CpG", "P_QTM"))
    fwrite(pqtm_final, file.path(BASE_DIR, "03_mr_res/QTM_matched_pQTM.tsv"), sep="\t", quote=FALSE)
    cat("pQTM 匹配到", nrow(pqtm_final), "条记录 (已保存)。\n")
} else {
    cat("pQTM 没有匹配到任何记录。\n")
}

# ==========================================
# 3. 匹配 eQTM (保留 logFC, t, P.Value)
# ==========================================
cat("开始精确匹配 eQTM (保留完整统计量)...\n")
eqtm_dir <- "/home/zwzhu/zwzhu/7.shiyan/eqtM/eqtm_v2/"
eqtm_files <- list.files(eqtm_dir, pattern="summ\\.csv$", full.names=TRUE)

eqtm_res <- list()
for(f in eqtm_files) {
    parts <- strsplit(basename(f), "\\.")[[1]]
    if(length(parts) < 3) next
    eqtm_gene <- sub("summ$", "", parts[3])
    
    matched_cpgs <- targets$CpG[grepl(eqtm_gene, targets$UCSC_RefGene_Name)]
    if(length(matched_cpgs) == 0) next
    
    # eQTM 读取: logFC, t, P.Value, IlmnID, gene_name
    d <- tryCatch(fread(f, select=c("IlmnID", "logFC", "t", "P.Value", "gene_name"), data.table=FALSE), error=function(e) NULL)
    if(is.null(d) || nrow(d) == 0) next
    
    hit <- d[d$IlmnID %in% matched_cpgs & d$P.Value < 0.05, ]
    if(nrow(hit) > 0) {
        hit$eQTM_Gene_File <- eqtm_gene
        eqtm_res[[length(eqtm_res)+1]] <- hit
    }
}
eqtm_final <- rbindlist(eqtm_res, fill=TRUE)
if(nrow(eqtm_final) > 0) {
    setnames(eqtm_final, old=c("IlmnID", "P.Value"), new=c("CpG", "P_QTM"))
    fwrite(eqtm_final, file.path(BASE_DIR, "03_mr_res/QTM_matched_eQTM.tsv"), sep="\t", quote=FALSE)
    cat("eQTM 匹配到", nrow(eqtm_final), "条记录 (已保存)。\n")
} else {
    cat("eQTM 没有匹配到任何记录。\n")
}
cat("精确匹配完成！\n")
R_EOF
