library(snpR)
# for the breeders
d <- readRDS("../../data/second_run/pass-maf-0_maf0.05_concat_minGP0.95_lmiss_0.9.recode_hfhet0.55_all_snpR.RDS")
bad <- which(is.na(sample.meta(d)$Long))
bad <- c(bad, which(sample.meta(d)$BGP_ID == "22N12084")) # remove outlier FL sample
if(length(bad) > 0){
  d <- d[,-bad]
}


# for the nonbreeders
d_unk <- read_vcf("../../results/GRSP/WGSassign/unknowns/pass-maf-0_assignment_SNPs_concat.vcf")
fmeta <- fread("../../data/metadata/second_round_meta.txt")
fmeta <- fmeta[match(sample.meta(d_unk)$sampID, sample),]
sample.meta(d_unk) <- as.data.frame(fmeta[,.(sample, State, sg, Long, Lat, breeding_call)])
d_unk <- d_unk[,-c(grep("KY_old_unsure", sample.meta(d_unk)$breeding_call), # remove the dup KY samples
                   which(sample.meta(d_unk)$State == "FL"), # remove Florida -- WGSassign
                   which(is.na(sample.meta(d_unk)$Lat)))] # remove sample with no location info
sample.meta(d_unk)$breeding_call <- ifelse(sample.meta(d_unk)$breeding_call == "nonbreeding",
                                           "nonbreeding", "breeding")


# make the table
breeders_tab <- table(sample.meta(d)$State)
nonbreeders_tab <- table(sample.meta(d_unk)[sample.meta(d_unk)$breeding_call == "nonbreeding",]$State)
c(breeders_tab, nonbreeders_tab)
