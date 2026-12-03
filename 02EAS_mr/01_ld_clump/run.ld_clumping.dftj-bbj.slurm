#!/bin/bash
#SBATCH --job-name=clp.dftj-bbj
#SBATCH --mail-user=15372439346@163.com
#SBATCH --mail-type=FAIL
#SBATCH --partition=amdcu
#SBATCH --ntasks=1 # number of CPUs for each task
#SBATCH --time=120:00:00
#SBATCH --mem=10G
#SBATCH --array=1-268%140
#SBATCH --output=logs/clump.dftj-bbj-%A_%a.out
#SBATCH --error=logs/clump.dftj-bbj-%A_%a.err

echo "SLURM_JOBID: " $SLURM_JOBID
echo "SLURM_ARRAY_TASK_ID: " $SLURM_ARRAY_TASK_ID

date

binInfo=$(awk 'NR=='$SLURM_ARRAY_TASK_ID /data2/projects/bioinfo/yjiang/mqtl.cohorts/list.bins)
type=$(echo $binInfo |cut -d. -f1)
chrom=$(echo $binInfo |cut -d. -f2)
bin=$(echo $binInfo |cut -d. -f3)
binfile=${type}.${chrom}.${bin}

# Except for T2D, all other risk factors have the same SNP list with BMI, so only run CAD, BMI, and T2D.
# CAD: 7863950; T2D: 12565915; BMI and other risk factors: 12380257 (12289807 overlapped with T2D) 
# for phe in CAD BMI SBP DBP Glucose HbA1c T2D RBC Hb Ht UA; do zcat /data2/projects/bioinfo/yjiang/database/gwas.bbj.220_traits.ng2021/3.lift_fixref/gwas.hg38.${phe}.gz |wc -l; done

#for phe in CAD BMI SBP DBP Glucose HbA1c T2D RBC Hb Ht UA; do
for phe in As; do
    phefile=${binfile}.${phe}
    echo -e "\n#####################\n>>> $phefile <<<\n#####################\n"
    
    if [ ! -e mqtl.5e-8.dftj-bbj_new/tmp.i ]; then mkdir mqtl.5e-8.dftj-bbj_new/tmp.i; fi
    if [ ! -e mqtl.5e-8.dftj-bbj_new/tmp.o ]; then mkdir mqtl.5e-8.dftj-bbj_new/tmp.o; fi
    if [ ! -e mqtl.5e-8.dftj-bbj_new/tmp.i/${phefile} ]; then mkdir mqtl.5e-8.dftj-bbj_new/tmp.i/${phefile}; fi
    if [ ! -e mqtl.5e-8.dftj-bbj_new/tmp.o/${phefile} ]; then mkdir mqtl.5e-8.dftj-bbj_new/tmp.o/${phefile}; fi

    ## Prepare input files
    awk '
        BEGIN{FS="\t"; OFS="\t"; prefix="mqtl.5e-8.dftj-bbj_new/tmp.i/'${phefile}'"}
        ARGIND==1&&$2>=0.05&&$2<=0.95{common[$1]++}
        ARGIND==2&&($4 in common){gwas[$4]++}
        ARGIND==3{cg[$1]++}
        ARGIND==4&&($3 in cg)&&($6 in gwas){
            fn=prefix"/"$3
            if(!a[$3]++){
                print "SNP\tP" > fn
                print $3 > prefix"/cpglist"
            }
            print $6,$9 >> fn
        }
    ' /data2/projects/bioinfo/yjiang/database/sg10k/SGCHS-SGMAS-EAS.${chrom}.af.rmdup <(zcat /data2/projects/bioinfo/yjiang/database/gwas.bbj.220_traits.ng2021/3.lift_fixref/gwas.hg38.${phe}.gz) /data2/projects/bioinfo/shzhang/As/02EAS_mr/EAS_new_cpgs.txt /data2/projects/bioinfo/yjiang/mqtl.cohorts/meta/filter.FE.5e-8/${binfile}
    #<(cat /data2/projects/bioinfo/yjiang/mqtl.cohorts/meta/filter.FE.5e-8/${binfile} |perl -F'\t' -lane 'if($F[12]>5e-8){print}')

    ## Prepare input files (deprecated)
    # cat ../../meta/split.metal/${binfile} |perl -F'\t' -lane 'if($F[8]<5e-5&&$F[12]>5e-8){print}' |awk '
    #     BEGIN{FS="\t";OFS="\t"; prefix="mqtl.5e-8.dftj-bbj_new/tmp.i/'${phefile}'"}
    #     NR>1{
    #         fn=prefix"/"$3
    #         if(!a[$3]++){
    #             print "SNP\tP" > fn
    #             print $3 > prefix"/cpglist"
    #         }
    #         print $6,$9 >> fn
    #     }
    # '

    ## LD clumping
    if [ $type == "cis" ]; then # cis-mQTL
        cat mqtl.5e-8.dftj-bbj_new/tmp.i/${phefile}/cpglist |while read cpg; do
            /data2/projects/bioinfo/rche/software/plink1.9/plink --bfile /data2/projects/bioinfo/yjiang/database/sg10k/SGCHS-SGMAS-EAS.${chrom} --clump mqtl.5e-8.dftj-bbj_new/tmp.i/${phefile}/${cpg} --out mqtl.5e-8.dftj-bbj_new/tmp.o/${phefile}/${cpg} --clump-p1 5e-8 --clump-p2 5e-8 --clump-r2 0.001 --clump-kb 10000
        done
    fi

    ## If no variants in the reference LD panel, use the top-1st mQTL for each chromosome
    cat mqtl.5e-8.dftj-bbj_new/tmp.i/${phefile}/cpglist |while read cpg; do
        if [ ! -e mqtl.5e-8.dftj-bbj_new/tmp.o/${phefile}/${cpg}.clumped ]; then
            tail -n +2 mqtl.5e-8.dftj-bbj_new/tmp.i/${phefile}/${cpg} |sort -t $'\t' -k2,2g |awk 'BEGIN{FS=":"}!a[$1]++' |awk '{split($1,s,":"); print s[1],1,$1}' > mqtl.5e-8.dftj-bbj_new/tmp.o/${phefile}/${cpg}.clumped
        fi
    done

    ## Format results
    awk 'FNR>1&&$3!=""{print FILENAME"\t"$3}' mqtl.5e-8.dftj-bbj_new/tmp.o/${phefile}/*.clumped |awk 'BEGIN{FS="/"}{print $NF}' |sed -e's/.clumped//' > mqtl.5e-8.dftj-bbj_new/tmp.o/${phefile}/cpg2vid.clumped
    awk '
        BEGIN{FS="\t";OFS="\t"; print "SNP\tother_allele.exposure\teffect_allele.exposure\tsamplesize.exposure\teaf.exposure\tbeta.exposure\tse.exposure\texposure\tpval.exposure"}
        ARGIND==1{af[$1]=$2}
        ARGIND==2{clump[$1,$2]++}
        ARGIND==3&&(($3,$6) in clump){split($6,s,":"); print $6,s[3],s[4],15241,af[$6],$7,$8,$3,$9}
    ' /data2/projects/bioinfo/yjiang/database/sg10k/SGCHS-SGMAS-EAS.${chrom}.af mqtl.5e-8.dftj-bbj_new/tmp.o/${phefile}/cpg2vid.clumped /data2/projects/bioinfo/yjiang/mqtl.cohorts/meta/filter.FE.5e-8/${binfile} > mqtl.5e-8.dftj-bbj_new/${phefile}

    ## Remove temp files
    # rm -r mqtl.5e-8.dftj-bbj_new/tmp.i/${phefile}
    # rm -r mqtl.5e-8.dftj-bbj_new/tmp.o/${phefile}
done

date
