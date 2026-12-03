#!/bin/bash
#SBATCH --job-name=match_qtm
#SBATCH --partition=cu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=20G
#SBATCH --output=/data2/projects/bioinfo/shzhang/As/04EUR_mr/05_40cpg_mr/logs/match_qtm.out

/home/yjiang/miniconda3/envs/R/bin/Rscript --vanilla - << 'R_EOF'
suppressPackageStartupMessages({ library(data.table) })
options(warn = 1)

BASE_DIR <- "/data2/projects/bioinfo/shzhang/As/04EUR_mr/05_40cpg_mr"
ANNO_FILE <- file.path(BASE_DIR, "03_mr_res/ULTIMATE_37_annotated.tsv")

## 1. 读取 37 个黄金位点及其官方注释基因
anno <- fread(ANNO_FILE, data.table=FALSE)
targets <- anno[, c("CpG", "UCSC_RefGene_Name")]

## 2. 去海量文件中匹配 pQTM
cat("开始匹配 pQTM...\n")
pqtm_dir <- "/home/zwzhu/zwzhu/9.immune/pQTM/model.meta_DFTJ_SY/res/"
pqtm_files <- list.files(pqtm_dir, pattern="\\.tbl$", full.names=TRUE)

pqtm_res <- list()
for(f in pqtm_files) {
    # 提取文件名中的蛋白名
    pqtm_gene <- sub(".*pQTM\\.", "", basename(f))
    pqtm_gene <- sub("\\.resi_lm1\\.tbl", "", pqtm_gene)
    
    # 只读取 MarkerName 和 P-value
    d <- tryCatch(fread(f, select=c("MarkerName", "P-value"), data.table=FALSE), error=function(e) NULL)
    if(is.null(d) || nrow(d) == 0) next
    
    # 匹配我们的 37 个 CpG
    hit <- d[d$MarkerName %in% targets$CpG & d$`P-value` < 0.05, ]
    if(nrow(hit) > 0) {
        hit$pQTM_Gene <- pqtm_gene
        pqtm_res[[length(pqtm_res)+1]] <- hit
    }
}
pqtm_final <- rbindlist(pqtm_res, fill=TRUE)
cat("pQTM 匹配到", nrow(pqtm_final), "条记录。\n")

## 3. 去海量文件中匹配 eQTM
cat("开始匹配 eQTM...\n")
eqtm_dir <- "/home/zwzhu/zwzhu/7.shiyan/eqtM/eqtm_v2/"
eqtm_files <- list.files(eqtm_dir, pattern="summ\\.csv$", full.names=TRUE)

eqtm_res <- list()
for(f in eqtm_files) {
    # eQTM 的文件名格式如: 10000.chr5.RHOBTB3summ.csv
    parts <- strsplit(basename(f), "\\.")[[1]]
    if(length(parts) < 3) next
    eqtm_gene <- sub("summ$", "", parts[3])
    
    d <- tryCatch(fread(f, select=c("IlmnID", "P.Value", "gene_name"), data.table=FALSE), error=function(e) NULL)
    if(is.null(d) || nrow(d) == 0) next
    
    hit <- d[d$IlmnID %in% targets$CpG & d$P.Value < 0.05, ]
    if(nrow(hit) > 0) {
        hit$eQTM_Gene <- eqtm_gene
        eqtm_res[[length(eqtm_res)+1]] <- hit
    }
}
eqtm_final <- rbindlist(eqtm_res, fill=TRUE)
cat("eQTM 匹配到", nrow(eqtm_final), "条记录。\n")

## 4. 合并并且判断基因名是否匹配 (只要 QTM 基因 等于 UCSC 基因即可)
cat("正在合并数据并筛选基因...\n")
pqtm_final <- merge(pqtm_final, targets, by.x="MarkerName", by.y="CpG")
pqtm_final$match <- mapply(function(qtm_g, ucsc_g) grepl(qtm_g, ucsc_g), pqtm_final$pQTM_Gene, pqtm_final$UCSC_RefGene_Name)
pqtm_pass <- pqtm_final[pqtm_final$match == TRUE, ]

eqtm_final <- merge(eqtm_final, targets, by.x="IlmnID", by.y="CpG")
eqtm_final$match <- mapply(function(qtm_g, ucsc_g) grepl(qtm_g, ucsc_g), eqtm_final$eQTM_Gene, eqtm_final$UCSC_RefGene_Name)
eqtm_pass <- eqtm_final[eqtm_final$match == TRUE, ]

## 5. 保存最终结果
fwrite(pqtm_pass, file.path(BASE_DIR, "03_mr_res/QTM_matched_pQTM.tsv"), sep="\t", quote=FALSE)
fwrite(eqtm_pass, file.path(BASE_DIR, "03_mr_res/QTM_matched_eQTM.tsv"), sep="\t", quote=FALSE)

cat("=========================================\n")
cat("匹配完成！\n")
cat("pQTM 命中的 CpG-基因对数量:", nrow(pqtm_pass), "\n")
cat("eQTM 命中的 CpG-基因对数量:", nrow(eqtm_pass), "\n")
cat("结果已保存至: 03_mr_res/QTM_matched_*.tsv\n")
R_EOF
