## coloc for cis region

Args <- commandArgs(TRUE)
chrom <- Args[1]  # chrom <- 1
cpu <- Args[2]    # cpu <- 5
cohort <- Args[3] # cohort <- "dftj_epic_spec" / "dftj_match450K" / "nspt_epic_spec" / "nspt_match450K" / "godmc"
#pheno <- Args[2] # pheno <- "HDL"

Sys.setenv(OPENBLAS_NUM_THREADS =1)
Sys.setenv(OMP_NUM_THREADS =1)

library(coloc)
library(dplyr)
library(doParallel)

## GWAS phenotypes in BBJ
#phenos <- c("Alb", "ALP", "ALT", "AST", "BAS", "BMI", "BUN", "BW", "Ca", "CRP", "DBP", "EOS", "GGT", "Glucose", "HbA1c", "Hb", "HDLC", "Hei", "Ht", "LDLC", "LYM", "MAP", "MCHC", "MCH", "MCV", "MON", "NEU", "PLT", "PP", "RBC", "SBP", "sCr", "TBil", "TC", "TG", "TP", "UA", "WBC", "A02B", "A10", "AA", "Abo", "AC", "AD", "AF", "AG", "AIH", "Ang", "ApA", "AP", "ARF", "AR", "As", "ATR", "B01A", "BC", "BD", "BP", "Br", "Bro", "BtC", "BT", "C01D", "C02", "C03", "C07", "C08", "C09", "C10AA", "Car", "Cat", "CA_Un", "CB", "CC", "CD", "CeAn", "CeC", "CF", "CG", "CHB", "CHC", "CHF", "ChG", "Cho", "ChP", "ChS", "Cir", "CL", "Co", "COPD", "CP", "CRF", "CS", "CSOM", "CTS", "CVD", "Cys", "DC", "Dep", "Dip", "DN", "Dys", "EC", "EcP", "EM", "EnC", "Ep", "EV", "FA", "FNP", "FS", "GBP", "GC", "GD", "GERD", "Gla", "Goi", "GP", "GU", "H03A", "HAV", "HC", "HD", "Her", "HI", "HL", "Hype", "Hypo", "IDA", "IH", "ILD", "Ile", "IN", "InH", "Ins", "Iri", "IS", "ITP", "JRA", "Kel", "L04", "LiC", "LuC", "M01A", "M05B", "MA", "Mas", "Men", "MG", "MI", "ML", "Myo", "N02A", "N02BA", "N02BE", "N02C", "N06A", "NB", "NMI", "NP", "NS", "OC", "OP", "OvC", "PaC", "PAD", "PA", "PD", "PeD", "PE", "Per", "PF", "PKD", "PLC", "Pl", "PM", "Pne", "Pneu", "Pn", "Pol", "PrC", "PsV", "PT", "Pye", "R03A", "R03BA", "R06A", "RA", "RD", "RF", "RP", "RW", "S01E", "SAP", "Sar", "SAS", "Sch", "SCS", "SD", "SH", "SkC", "SLE", "SS", "T1D", "T2D", "Tat", "ThC", "Ton", "TS", "Typ", "UAP", "UC", "UF", "UP", "Uro", "Urt", "Uve", "VA", "Var", "Zos", "CAD")
#phenos <- c("CAD", "IS", "Ang", "MI", "CHF", "BMI", "BW", "Hei", "DBP", "SBP", "MAP", "PP", "TC", "TG", "HDLC", "LDLC", "Glucose", "HbA1c", "CRP", "WBC", "NEU", "EOS", "BAS", "MON", "LYM", "RBC", "Hb", "Ht", "MCHC", "PLT")
phenos <- c("As")
#phenos <- c("CAD", "MI", "Ang", "IS", "CHF")
phenos_quant <- c("Alb", "ALP", "ALT", "AST", "BAS", "BMI", "BUN", "BW", "Ca", "CRP", "DBP", "EOS", "GGT", "Glucose", "HbA1c", "Hb", "HDLC", "Hei", "Ht", "LDLC", "LYM", "MAP", "MCHC", "MCH", "MCV", "MON", "NEU", "PLT", "PP", "RBC", "SBP", "sCr", "TBil", "TC", "TG", "TP", "UA", "WBC")

## read mQTL
mqtl <- read.table(paste0("/data2/projects/bioinfo/yjiang/mqtl.cohorts/coloc/coloc.bbj/mqtl.", cohort, "/cis.chr", chrom), header=T, sep="\t", stringsAsFactors=F) %>% 
    mutate(Pval = ifelse(Pval < 1e-300, 1e-300, Pval))
mqtl[is.na(mqtl$Beta), "Beta"] <- 0
mqtl[is.na(mqtl$SE), "SE"] <- 1
cglist <- unique(mqtl$CpG)
print(paste(Sys.time(), "Finished reading mQTL"))

## read MAF
if(grepl("^dftj|^nspt", cohort)){
    if(grepl("^dftj", cohort)){
        mqtlSampleSize <- 15241
    }else if(grepl("^nspt", cohort)){
        mqtlSampleSize <- 3523
    }
    d <- read.table(paste0("/data2/projects/bioinfo/yjiang/database/sg10k/SGCHS-SGMAS-EAS.chr", chrom, ".af.rmdup"), header=F, sep="\t", stringsAsFactors=F) %>% dplyr::filter(V1 %in% mqtl$SNP)
    maf <- d$V2; names(maf) <- d$V1; maf[maf>0.5] <- 1 - maf[maf>0.5]
    mqtl <- mqtl[mqtl$SNP %in% names(maf),]
    rm(d); gc()
}else if(cohort=="godmc"){
    mqtlSampleSize <- 27750
    d1 <- read.table(paste0("mqtl.godmc/af.chr", chrom), header=F, sep="\t", stringsAsFactors=F)
    colnames(d1) <- c("snp", "af")
    d2 <- read.table(paste0("/data2/projects/bioinfo/yjiang/database/1000G_phase3_b38_lifted/af.chr", chrom), header=T, sep="\t", stringsAsFactors=F)
    d2$snp <- apply(d2[,c("CHROM", "POS", "REF", "ALT")], 1, function(x) paste(x, collapse=":"))
    d2 <- d2 %>% dplyr::filter(!(snp %in% d1$snp), snp %in% mqtl$SNP)
    maf <- as.numeric(c(d1$af, d2$EUR_AF)); names(maf) <- c(d1$snp, d2$snp); maf[maf>0.5] <- 1 - maf[maf>0.5]
    mqtl <- mqtl[mqtl$SNP %in% names(maf),]
    rm(d1, d2); gc()
}else{
    print("Invalid third parameter: cohort")
    q()
}
print(paste(Sys.time(), "Finished reading MAF"))

## read fraction of cases for BBJ GWAS
d <- read.table("/data2/projects/bioinfo/yjiang/database/gwas.bbj.220_traits.ng2021/frac_cases.tableS2", header=T, sep="\t", stringsAsFactors=F)
frac_case <- d$frac_case; names(frac_case) <- d$abbr
frac_case["CAD"] <- 29319/(29319+183134)
rm(d); gc()

## mqtl变量占用内存太大，传递到子进程失败，所以无法完成多进程。按CpG拆分后再开始多进程。
for(pheno in phenos){
    write.table("CpG\tnsnps\tPP.H0.abf\tPP.H1.abf\tPP.H2.abf\tPP.H3.abf\tPP.H4.abf", file=paste0("/data2/projects/bioinfo/shzhang/As/01EAS_coloc/EAS_coloc_results/coloc.", cohort, "-BBJ.", pheno, ".chr", chrom), sep="\t", row.names=F, quote=F, col.names=F)
}
round_cpgnum <- 1000
total_round <- ceiling(length(cglist) / round_cpgnum)
cglist_split <- split(cglist, ceiling(1:length(cglist)/round_cpgnum))
for(rnd_i in names(cglist_split)){
    cgsub <- cglist_split[[rnd_i]]
    mqtl_sub <- mqtl %>% dplyr::filter(CpG %in% cgsub)
    cl <- makeCluster(as.numeric(cpu))
    registerDoParallel(cl)
    foreach (pheno=phenos, .packages=c("coloc", "dplyr")) %dopar% {
        ## read GWAS
        gwas <- read.table(paste0("/data2/projects/bioinfo/yjiang/mqtl.cohorts/coloc/coloc.bbj/gwas/", pheno, ".chr", chrom, ".ma"), header=T, sep="\t", stringsAsFactors=F, colClasses=c("character", "NULL", "NULL", rep("numeric", 5))) %>% dplyr::filter(!duplicated(SNP))
        gwas$pos <- as.numeric(do.call(rbind, strsplit(gwas$SNP, split=":"))[,2])
        gwas$MAF <- ifelse(gwas$freq > 0.5, 1 - gwas$freq, gwas$freq)
        if(pheno %in% phenos_quant){
            gwasType <- "quant"
        }else{
            gwasType <- "cc"
        }
        
        ## run coloc
        res <- list()
        for(cg in cgsub){
            mqtl0 <- mqtl_sub %>% dplyr::filter(CpG == cg) %>% dplyr::filter(!duplicated(SNP))
            Cpos <- mqtl0$Cpos[1]
            gwas0 <- gwas %>% dplyr::filter(pos >= Cpos - 1000000, pos <= Cpos + 1000000)
            if(nrow(gwas0) > 0){
                gwasfmt <- data.frame(
                    "pvalues"=gwas0$p,
                    "N"=gwas0$n,
                    "MAF"=gwas0$MAF,
                    "beta"=gwas0$b,
                    "varbeta"=gwas0$se^2,
                    "type"=gwasType,
                    "snp"=gwas0$SNP
                ) %>% dplyr::filter(!is.na(MAF), MAF>0.01)
                mqtlfmt <- data.frame(
                    "pvalues"=mqtl0$Pval,
                    "N"=mqtlSampleSize,
                    "MAF"=as.numeric(maf[mqtl0$SNP]),
                    "beta"=mqtl0$Beta,
                    "varbeta"=mqtl0$SE^2,
                    "type"="quant",
                    "snp"=mqtl0$SNP
                ) %>% dplyr::filter(!is.na(MAF), MAF>0.01)
                if(nrow(gwasfmt)==0 | nrow(mqtlfmt)==0){
                    res[[cg]] <- c(nsnps=0, PP.H0.abf=NA, PP.H1.abf=NA, PP.H2.abf=NA, PP.H3.abf=NA, PP.H4.abf=NA)
                    next
                }
                if(!(pheno %in% phenos_quant)){
                    gwasfmt$s <- frac_case[pheno]
                }
                if(length(intersect(mqtlfmt$snp, gwasfmt$snp)) > 0){
                    coloc_result <- coloc.abf(mqtlfmt, gwasfmt)
                    res[[cg]] <- coloc_result$summary
                }else{
                    res[[cg]] <- c(nsnps=0, PP.H0.abf=NA, PP.H1.abf=NA, PP.H2.abf=NA, PP.H3.abf=NA, PP.H4.abf=NA)
                }
            }else{
                res[[cg]] <- c(nsnps=0, PP.H0.abf=NA, PP.H1.abf=NA, PP.H2.abf=NA, PP.H3.abf=NA, PP.H4.abf=NA)
            }
        }
        res <- do.call(rbind, res)
        write.table(res, file=paste0("/data2/projects/bioinfo/shzhang/As/01EAS_coloc/EAS_coloc_results/coloc.", cohort, "-BBJ.", pheno, ".chr", chrom), sep="\t", row.names=T, quote=F, col.names=F, append=T)
    }
    stopImplicitCluster()
    stopCluster(cl)
    
    Sys.sleep(5)
    gc()
    print(paste(Sys.time(), "Finished coloc: round", rnd_i, "/", total_round))
}

print(paste(Sys.time(), "Finished coloc"))
