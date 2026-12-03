#!/bin/bash
#SBATCH --job-name=precise_qtm
#SBATCH --partition=cu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=20G
#SBATCH --output=/data2/projects/bioinfo/shzhang/As/04EUR_mr/05_40cpg_mr/logs/precise_qtm_v2.out

/home/yjiang/miniconda3/envs/R/bin/Rscript --vanilla - << 'R_EOF'
suppressPackageStartupMessages({ library(data.table) })
options(warn = 1)

BASE_DIR <- "/data2/projects/bioinfo/shzhang/As/04EUR_mr/05_40cpg_mr"
ANNO_FILE <- file.path(BASE_DIR, "03_mr_res/ULTIMATE_37_annotated.tsv")

# 1. 读取注释表，提取 CpG 和 UCSC_RefGene_Name
anno <- fread(ANNO_FILE, data.table=FALSE)
targets <- anno[, c("CpG", "UCSC_RefGene_Name")]

# 2. 匹配 pQTM
cat("开始精确匹配 pQTM...\n")
pqtm_dir <- "/home/zwzhu/zwzhu/9.immune/pQTM/model.meta_DFTJ_SY/res/"
pqtm_files <- list.files(pqtm_dir, pattern="\\.tbl$", full.names=TRUE)

pqtm_res <- list()
for(f in pqtm_files) {
    # 提取文件名里的蛋白名
    pqtm_gene <- sub(".*pQTM\\.", "", basename(f))
    pqtm_gene <- sub("\\.resi_lm1\\.tbl", "", pqtm_gene)
    
    # 看看这个基因是否出现在 37 个 CpG 的 UCSC 基因名里
    # 注意：一个 CpG 可能有多个基因 (如 "STX1B;STX1A")，所以用 grepl
    matched_cpgs <- targets$CpG[grepl(pqtm_gene, targets$UCSC_RefGene_Name)]
    if(length(matched_cpgs) == 0) next
    
    # 如果基因匹配上了，再去读表格找 P < 0.05 的 CpG
    d <- tryCatch(fread(f, select=c("MarkerName", "P-value"), data.table=FALSE), error=function(e) NULL)
    if(is.null(d) || nrow(d) == 0) next
    
    hit <- d[d$MarkerName %in% matched_cpgs & d$`P-value` < 0.05, ]
    if(nrow(hit) > 0) {
        hit$pQTM_Gene <- pqtm_gene
        pqtm_res[[length(pqtm_res)+1]] <- hit
    }
}
pqtm_final <- rbindlist(pqtm_res, fill=TRUE)
if(nrow(pqtm_final) > 0) {
    setnames(pqtm_final, "MarkerName", "CpG")
    setnames(pqtm_final, "P-value", "P_QTM")
    fwrite(pqtm_final, file.path(BASE_DIR, "03_mr_res/QTM_matched_pQTM.tsv"), sep="\t", quote=FALSE)
    cat("pQTM 匹配到", nrow(pqtm_final), "条记录 (已保存)。\n")
} else {
    cat("pQTM 没有匹配到任何记录。\n")
}

# 3. 匹配 eQTM
cat("开始精确匹配 eQTM...\n")
eqtm_dir <- "/home/zwzhu/zwzhu/7.shiyan/eqtM/eqtm_v2/"
eqtm_files <- list.files(eqtm_dir, pattern="summ\\.csv$", full.names=TRUE)

eqtm_res <- list()
for(f in eqtm_files) {
    # 提取文件名里的基因名
    parts <- strsplit(basename(f), "\\.")[[1]]
    if(length(parts) < 3) next
    eqtm_gene <- sub("summ$", "", parts[3])
    
    # 看看这个基因是否出现在 37 个 CpG 的 UCSC 基因名里
    matched_cpgs <- targets$CpG[grepl(eqtm_gene, targets$UCSC_RefGene_Name)]
    if(length(matched_cpgs) == 0) next
    
    d <- tryCatch(fread(f, select=c("IlmnID", "P.Value", "gene_name"), data.table=FALSE), error=function(e) NULL)
    if(is.null(d) || nrow(d) == 0) next
    
    hit <- d[d$IlmnID %in% matched_cpgs & d$P.Value < 0.05, ]
    if(nrow(hit) > 0) {
        hit$eQTM_Gene <- eqtm_gene
        eqtm_res[[length(eqtm_res)+1]] <- hit
    }
}
eqtm_final <- rbindlist(eqtm_res, fill=TRUE)
if(nrow(eqtm_final) > 0) {
    setnames(eqtm_final, "IlmnID", "CpG")
    setnames(eqtm_final, "P.Value", "P_QTM")
    fwrite(eqtm_final, file.path(BASE_DIR, "03_mr_res/QTM_matched_eQTM.tsv"), sep="\t", quote=FALSE)
    cat("eQTM 匹配到", nrow(eqtm_final), "条记录 (已保存)。\n")
} else {
    cat("eQTM 没有匹配到任何记录。\n")
}
cat("匹配完成！\n")
R_EOF
