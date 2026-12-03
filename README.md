# As-multiomics-MR
# Cross-ancestry multi-omics Mendelian randomization for asthma

This repository includes scripts to reproduce the main results presented in the following paper:

<Author list>. <Title>. <Journal>. <Year>.

In the following sections, we describe step by step how to reproduce the results. The scripts are organized into seven directories corresponding to the seven analysis stages. Please enter each directory and run the scripts according to the description below. The scripts here are meant for reproduction of the results in the paper.

**Note**: All scripts contain hard-coded paths from the original computing environment. Users should modify the working directory and file paths at the start of each script to match their own environment.

## 1_EAS_coloc
Bayesian colocalization between East Asian mQTLs (DFTJ 450K and EPIC) and the BioBank Japan asthma GWAS.

- `run.coloc.R`: main colocalization script (per chromosome, per cohort; `coloc.abf` with default priors).
- `run.coloc.slurm`: SLURM array job wrapper.
- `split_coloc.slurm`: splits chromosome-level coloc results into per-CpG tables.

## 2_EAS_MR
LD clumping and two-sample MR in the East Asian discovery stage.

- `01_ld_clump/run.ld_clumping.dftj-bbj.slurm`: PLINK v1.9 clumping of mQTL instruments (r² < 0.001, 10,000 kb, MAF 0.05–0.95) against the BBJ asthma GWAS.
- `02_run_mr/run_mr_track.slurm`: two-sample MR (Wald ratio for 1 IV; fixed-effect IVW for >= 2 IVs), F-statistic filtering (F > 10), MR-Egger / weighted median / Cochran's Q sensitivity analyses, and BH-FDR correction.

## 3_EUR_coloc
Colocalization in the European replication stage.

- `run.coloc.godmc.GBMI.R`: GoDMC 450K x GBMI asthma, with zero-effect imputation (beta = 0, se = 1, P = 1) for GWAS variants absent from the mQTL data.
- `run.coloc.epic.GBMI.R`: gb2023 EPIC x GBMI asthma, same imputation scheme.
- `run_eur_coloc.slurm`: SLURM array job wrapper.
- `check_*.slurm`: diagnostic scripts for overlap and evidence inspection.

## 4_EUR_MR
Two-sample MR replication in Europeans (restricted to CpGs with PPH4 > 0.8 in the European colocalization).

- `run_40cpg_mr_v3.R`: main replication MR script (Wald ratio / fixed-effect IVW / MR-Egger / weighted median; F > 10 filter; BH-FDR).
- `run_v3.slurm`, `run_24col_final.slurm`: SLURM job wrappers.

## 5_QTM_annotation
Positional gene mapping and pQTM / eQTM annotation of cross-ancestry-supported CpGs.

- `get_anno.slurm`: annotates each CpG with the nearest gene, UCSC_RefGene_Group, and Relation_to_Island.
- `match_qtm.slurm`: matches CpGs to published pQTM and eQTM pairs.
- `precise_match_qtm_v2.slurm`, `precise_qtm_v3.slurm`: refined matching with distance and significance filters.

## 6_eQTL_MR
Gene-level cis-eQTL MR using eQTLGen (whole blood) and GTEx V8 (49 tissues).

- `eQTLGen/run_all_QTL_master.sh`: eQTLGen MR (P < 5e-8, LD clumping r² < 0.001, F > 10, Wald ratio / IVW / MR-Egger / weighted median, BH-FDR).
- `GTEx/run_GTEx_MR.R`: GTEx MR per tissue (P < 1e-5, F > 10, per-tissue estimates).
- `GTEx/run_GTEx_MR.sh`: SLURM wrapper.
- `GTEx/merge_5genes.sh`, `GTEx/merge_5genes_rsid.R`: merge per-gene per-tissue results into a single table.

## 7_LocusZoom
Regional association plots for the GSDMB (cg27435903), STX1B (cg05418781), and SIK3 (cg23111342) loci.

- `step1_extract_rawP.R`: extracts raw P-values from GWAS and mQTL summary statistics within +/- 500 kb of each CpG.
- `step2_calc_LD.R`: computes LD (r²) against the 1000 Genomes EUR and EAS reference panels.
- `fast_extract_eas.sh`: fast extraction of EAS mQTL summary statistics.
- `run_locuszoom.sh`: end-to-end LocusZoom-style plotting pipeline.
- `fix_gene_layout.R`, `rebuild_extract.R`, `run_all_perfect.R`: auxiliary formatting scripts.

## Software
- R 4.1.3 (2022-03-10)
- coloc 5.1.0.1
- TwoSampleMR 0.5.6
- data.table 1.14.2
- PLINK v1.90b7.2 (11 Dec 2023)
- SLURM workload manager

## Data availability
All summary-level data analyzed in this study are publicly available or available through controlled access as listed in Supplementary Table 1 of the paper.

## Citation
<To be filled upon publication>

## Contact
<Corresponding author email>
