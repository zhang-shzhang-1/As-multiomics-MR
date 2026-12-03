#!/bin/bash
#SBATCH --job-name=check_overlap
#SBATCH --partition=cu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=40G
#SBATCH --output=/data2/projects/bioinfo/shzhang/As/03EUR_coloc/logs/check_overlap.out

cd /data2/projects/bioinfo/shzhang/As/03EUR_coloc

echo "========================================="
echo " 450K 平台 (339 个) 漏斗统计"
echo "========================================="

# 1. 提取 339 个 450K 名单
awk 'NR==FNR{cg[$1]=1;next} ($4 in cg)' eur_450K_cpgs.txt /data2/projects/bioinfo/yjiang/database/mqtl.ng2021.min.GoDMC/hg38.fixref.assoc_meta_snp.fix-effect.chr* > /tmp/hit_450k.txt 2>/dev/null
awk '{print $4}' /tmp/hit_450k.txt | sort -u > /tmp/cpg_450k_exposure.txt
echo "1. 在欧洲 450K 暴露 (GoDMC) 里存在的 CpG 数量: $(wc -l < /tmp/cpg_450k_exposure.txt)"

# 2. 这 339 个位点里的 SNP，去欧洲 GWAS 里匹配
awk '{print $1}' /tmp/hit_450k.txt | sort -u > /tmp/snp_450k.txt
zcat /data2/projects/bioinfo/yjiang/database/GBMI_eur/Asthma_Bothsex_eur_inv_var_meta_GBMI_052021_nbbkgt1.txt.gz 2>/dev/null | awk -v c="16" 'NR==1 || $1==c' > /dev/null # 占位防报错
# 实际读取所有 GWAS SNP
zcat /data2/projects/bioinfo/shzhang/COLOCMR/eur_validation/strategy1b/tmp_data/Asthma_Bothsex_eur_inv_var_meta_GBMI_052021_nbbkgt1.txt.gz | awk 'NR>1{print $1":"$2":"$3":"$4}' | sort -u > /tmp/gwas_snps.txt
awk 'NR==FNR{gwas[$1]=1;next} ($1 in gwas)' /tmp/gwas_snps.txt /tmp/snp_450k.txt > /tmp/snp_450k_intersect.txt
echo "2. 欧洲 450K 暴露的 SNP 与欧洲 GWAS 的交集 SNP 数量: $(wc -l < /tmp/snp_450k_intersect.txt)"

# 3. 只要有一个交集 SNP，该 CpG 就算有交集
awk 'NR==FNR{hit[$1]=1;next} ($1 in hit){print $4}' /tmp/snp_450k_intersect.txt /tmp/hit_450k.txt | sort -u > /tmp/cpg_450k_intersect.txt
echo "3. 这些 CpG 中，在欧洲 GWAS 中至少有一个交集 SNP 的 CpG 数量: $(wc -l < /tmp/cpg_450k_intersect.txt)"


echo "========================================="
echo " EPIC 平台 (396 个) 漏斗统计"
echo "========================================="

# 1. 提取 396 个 EPIC 名单
awk 'NR==FNR{cg[$1]=1;next} ($5 in cg)' eur_EPIC_cpgs.txt /data2/projects/bioinfo/yjiang/database/mqtl.gb2023.EUR_EPIC/hg38.fixref.meQTL_full.chr* > /tmp/hit_epic.txt 2>/dev/null
awk '{print $5}' /tmp/hit_epic.txt | sort -u > /tmp/cpg_epic_exposure.txt
echo "1. 在欧洲 EPIC 暴露里存在的 CpG 数量: $(wc -l < /tmp/cpg_epic_exposure.txt)"

# 2. 这 396 个位点里的 SNP，去欧洲 GWAS 里匹配
awk '{print $1}' /tmp/hit_epic.txt | sort -u > /tmp/snp_epic.txt
awk 'NR==FNR{gwas[$1]=1;next} ($1 in gwas)' /tmp/gwas_snps.txt /tmp/snp_epic.txt > /tmp/snp_epic_intersect.txt
echo "2. 欧洲 EPIC 暴露的 SNP 与欧洲 GWAS 的交集 SNP 数量: $(wc -l < /tmp/snp_epic_intersect.txt)"

# 3. 只要有一个交集 SNP，该 CpG 就算有交集
awk 'NR==FNR{hit[$1]=1;next} ($1 in hit){print $5}' /tmp/snp_epic_intersect.txt /tmp/hit_epic.txt | sort -u > /tmp/cpg_epic_intersect.txt
echo "3. 这些 CpG 中，在欧洲 GWAS 中至少有一个交集 SNP 的 CpG 数量: $(wc -l < /tmp/cpg_epic_intersect.txt)"

rm -f /tmp/hit_450k.txt /tmp/cpg_450k_exposure.txt /tmp/snp_450k.txt /tmp/gwas_snps.txt /tmp/snp_450k_intersect.txt /tmp/cpg_450k_intersect.txt
rm -f /tmp/hit_epic.txt /tmp/cpg_epic_exposure.txt /tmp/snp_epic.txt /tmp/snp_epic_intersect.txt /tmp/cpg_epic_intersect.txt
