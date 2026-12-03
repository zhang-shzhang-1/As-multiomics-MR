As 项目工作目录注释
工作目录：/data2/projects/bioinfo/shzhang/As

一、目录与工作对应
01EAS_coloc/   工作1 EAS-coloc
02EAS_mr/      工作2 EAS-mr
03EUR_coloc/   工作3 EUR-coloc
04EUR_mr/      工作4 EUR-mr（mQTL部分）+ 工作5 物理位置匹配/eQTM/pQTM
05eQTL/        工作4（eQTL部分）+ 工作6 eQTL

二、关键结果文件
05eQTL/GTEx/res/GTEx_MR_results.tsv          6基因×49组织 GTEx MR 结果，23列
05eQTL/eQTLGen/res/eQTLGen_MR_results.tsv    6基因 eQTLGen 全血 MR 结果，23列
04EUR_mr/05_40cpg_mr/03_mr_res/40cpg_MR_final_24col.tsv    40 CpG mQTL MR 结果
04EUR_mr/05_40cpg_mr/03_mr_res/ULTIMATE_37_MEGA_TABLE.tsv  37 CpG 整合总表
02EAS_mr/02_run_mr/res/MR_FINAL_ALL.tsv      EAS mQTL MR 合并结果
01EAS_coloc/EAS_coloc_results/all_450k_bbj.tsv   EAS coloc 450K
01EAS_coloc/EAS_coloc_results/all_epic_bbj.tsv   EAS coloc EPIC

三、ULTIMATE_37_MEGA_TABLE.tsv 列说明
CpG / Platform / chr / pos
UCSC_RefGene_Name        最近基因
UCSC_RefGene_Group       5'UTR/TSS200/TSS1500/1stExon/Body/3'UTR
Relation_to_Island       Island/N_Shore/S_Shore/N_Shelf/S_Shelf/OpenSea
Beta_Main_EUR, SE_Main_EUR, P_Main_EUR, FDR_EUR      EUR mQTL MR
EUR_PPH4                                            EUR coloc
Beta_Main_EAS, SE_Main_EAS, P_Main_EAS, FDR_EAS      EAS mQTL MR
EAS_PPH4                                            EAS coloc
same_dir                                            EUR 与 EAS 方向是否一致
logFC_eQTM, t_eQTM, P_eQTM, eQTM_name, eQTM_Gene_File   eQTM 匹配
pQTM_Effect, pQTM_StdErr, P_pQTM, pQTM_Gene             pQTM 匹配

四、6 项工作完成度
1 EAS-coloc    01EAS_coloc/          已完成
2 EAS-mr       02EAS_mr/             已完成
3 EUR-coloc    03EUR_coloc/          已完成但分染色体未合并
4 EUR-mr       04EUR_mr/ + 05eQTL/   已完成
5 物理位置+eQTM/pQTM  04EUR_mr/.../03_mr_res/ULTIMATE_37_MEGA_TABLE.tsv  已完成
6 eQTL         05eQTL/GTEx/res/ + 05eQTL/eQTLGen/res/   已完成
