#!/bin/bash
#SBATCH --job-name=split_coloc
#SBATCH --partition=cu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=10G
#SBATCH --output=/data2/projects/bioinfo/shzhang/As/01EAS_coloc/logs/split_coloc.out

cd /data2/projects/bioinfo/shzhang/As/01EAS_coloc/EAS_coloc_results
mkdir -p chr_res

echo "=== 开始拆分 450K ==="
> /tmp/cpg2chr.txt
for chr in {1..22}; do
    f="/data2/projects/bioinfo/yjiang/mqtl.cohorts/coloc/coloc.bbj/mqtl.dftj_match450K/cis.chr${chr}"
    if [ -f "$f" ]; then
        awk -v c="$chr" 'NR>1 {print $4"\t"c}' "$f" >> /tmp/cpg2chr.txt
    fi
done
sort -u /tmp/cpg2chr.txt > /tmp/cpg2chr_uniq.txt

for chr in {1..22}; do
    awk -v c="$chr" '$2==c {print $1}' /tmp/cpg2chr_uniq.txt > /tmp/current_chr_cpgs.txt
    if [ -s /tmp/current_chr_cpgs.txt ]; then
        head -n 1 all_450k_bbj.tsv > chr_res/coloc.dftj_match450K-BBJ.As.chr${chr}
        grep -F -f /tmp/current_chr_cpgs.txt all_450k_bbj.tsv >> chr_res/coloc.dftj_match450K-BBJ.As.chr${chr}
        echo "chr${chr} 拆分完成！行数: $(wc -l < chr_res/coloc.dftj_match450K-BBJ.As.chr${chr})"
    fi
done

echo "=== 开始拆分 EPIC ==="
> /tmp/cpg2chr_epic.txt
for chr in {1..22}; do
    f="/data2/projects/bioinfo/yjiang/mqtl.cohorts/coloc/coloc.bbj/mqtl.dftj_epic_spec/cis.chr${chr}"
    if [ -f "$f" ]; then
        awk -v c="$chr" 'NR>1 {print $5"\t"c}' "$f" >> /tmp/cpg2chr_epic.txt
    fi
done
sort -u /tmp/cpg2chr_epic.txt > /tmp/cpg2chr_epic_uniq.txt

for chr in {1..22}; do
    awk -v c="$chr" '$2==c {print $1}' /tmp/cpg2chr_epic_uniq.txt > /tmp/current_chr_cpgs.txt
    if [ -s /tmp/current_chr_cpgs.txt ]; then
        head -n 1 all_epic_bbj.tsv > chr_res/coloc.dftj_epic_spec-BBJ.As.chr${chr}
        grep -F -f /tmp/current_chr_cpgs.txt all_epic_bbj.tsv >> chr_res/coloc.dftj_epic_spec-BBJ.As.chr${chr}
        echo "chr${chr} 拆分完成！行数: $(wc -l < chr_res/coloc.dftj_epic_spec-BBJ.As.chr${chr})"
    fi
done

rm -f /tmp/cpg2chr.txt /tmp/cpg2chr_uniq.txt /tmp/current_chr_cpgs.txt /tmp/cpg2chr_epic.txt /tmp/cpg2chr_epic_uniq.txt
echo "全部拆分完成！"
