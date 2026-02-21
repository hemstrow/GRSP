args <- commandArgs(TRUE)
parmfile <- normalizePath(as.character(args[1]))
iter <- as.numeric(args[2])
outfile_path <- normalizePath(as.character(args[3]))
genotypes <- normalizePath(as.character(args[4]))

gone_script <- "~/usr/bin/GONE/script_GONE.sh"
GONE_install <- "~/usr/bin/GONE"
minimum_percent_genotyped <- .7
chr_col <- "chr"

cat("Reading in data:\n")

library(data.table); library(snpR);
#===================read in data=================
# normalize paths
gone_script <- normalizePath(gone_script)
GONE_install <- normalizePath(GONE_install)

# parmfile
parms <- unlist(data.table::fread(parmfile)[iter,])
pop <- as.character(parms[1])
seed <- as.numeric(parms[2])
facet <- as.character(parms[3])

# import data and filter
genos <- readRDS(genotypes)
genos <- snpR:::.subset_snpR_data(genos, facets = facet, subfacet = pop)
genos <- filter_snps(genos, min_ind = minimum_percent_genotyped, non_poly = TRUE)

# genotypes, selecting 50k at most per chr
cat("Preparing data:\n")
sample <- dplyr::slice_sample(snp.meta(genos), n = 50000, by = chr_col)
sample <- which(snp.meta(genos)$.snp.id %in% sample$.snp.id)
genos <- genos[sample,]

# format as plink
cat("Done, reformatting.\n")

outname <- paste0(pop, "_r", iter)

# change our directory
owd <- getwd()
suppressWarnings(tdir <- normalizePath(file.path(outfile_path, outname)))
if(dir.exists(tdir)){
  cat("Cleaning directory and re-populating with GONE:", tdir, "\n")
  unlink(tdir, recursive = TRUE)
  dir.create(tdir)
  file.copy(list.files(GONE_install, full.names = TRUE), tdir, recursive = TRUE)
}
if(!dir.exists(tdir)){
  cat("Creating directory and populating with GONE:", tdir, "\n")
  dir.create(tdir)
  file.copy(list.files(GONE_install, full.names = TRUE), tdir, recursive = TRUE)
}



format_snps(genos, "plink", outfile = file.path(tdir, outname), chr = "chr", plink_recode_numeric = TRUE)

cat("Done. Plink files at:", file.path(tdir, outname), "\n")
#====================run GONE==========================
cat("Preparing to run GONE.\n")

setwd(tdir)

cat("Running GONE with command:")

cmd <- paste0("bash ", gone_script, " ", outname)

cat(cmd, "\n")
system(cmd)

cat("Done. Writing outputs into:")

final_outfile <- file.path(outfile_path, paste0(pop,"_GONE_results_r", iter, ".txt"))

cat(final_outfile, "\n")

if(file.exists(final_outfile)){
  file.remove(final_outfile)
}

cmd <- paste0("tail -n +3 ", paste0("Output_Ne_", outname), " > ", final_outfile)
system(cmd)

cat("Job Complete.\n")
