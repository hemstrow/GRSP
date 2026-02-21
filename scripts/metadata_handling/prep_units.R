library(data.table)
setwd("scripts/metadata_handling/")
# read in metadata and fqlist, get sample IDs
meta <- fread("../../data/metadata/Grassland_Bird_Metadata.csv")
meta2 <- fread("../../data/metadata/Nancy_samples.txt")
bgpdf <- list.files("../../data/metadata/", pattern = "FMall", full.names = TRUE)
all <- lapply(bgpdf, openxlsx::read.xlsx)
all <- rbindlist(all)
all <- all[-which(duplicated(all$BGP_ID)),]
meta3 <- fread("../../data/metadata/2024 Project Genoscape Feather Datasheet.csv")
meta <- snpR:::.smart.merge(meta, meta2, "BGP_ID", "BGP_ID") # using snpR's internal meta merger for cleaner, NA and dup-less merges.
meta <- snpR:::.smart.merge(meta, meta3, "BGP_ID", "BGP_ID")
meta <- snpR:::.smart.merge(meta, all, "BGP_ID", "BGP_ID")

fqlist <- fread("../../data/metadata/fqlist.txt", header = FALSE)
fqlist <- fqlist[,c(5, 9)]
fqlist[,V5 := as.numeric(gsub("K", "", V5))]

# adjust sample, plate IDs
fqlist[,sample := gsub(".+/", "", V9)]
fqlist[,sample := gsub("^G_", "", sample)]
fqlist[,sample := gsub("_.+", "", sample)]
fqlist[,plate := stringr::str_extract(V9, "(Plate|plate).+_")]
fqlist[,plate := gsub("plate_0", "plate0", plate)]
fqlist[,plate := gsub("_.+", "", plate)]
fqlist[,plate := gsub("/.+", "", plate)]
fqlist[,plate := gsub("P", "p", plate)]
fqlist[,plate := gsub("F00", "F", plate)]
colnames(fqlist)[1:2] <- c("V1", "V2")

# read in the header data
headers <- fread("../../data/metadata/headers_p2.txt", header = FALSE)
headers[,c("t1", "t2", "flowcell", "lane", "t3", "t4", "t5") := tstrsplit(V2, ":", fixed=TRUE)]
fqlist <- merge(fqlist, headers, by.x = "V2", by.y = "V1")

# split and merge f1, f2
f1IDs <- c(grep("_1\\.fq.+", fqlist$V2),
           grep("_R1_.+", fqlist$V2))

f1 <- fqlist[f1IDs,]
f2 <- fqlist[-f1IDs,]

fqlist <- merge(f1, f2, by = c("sample", "plate"))
fqlist <- fqlist[,c("sample", "plate", "V1.x", "V2.x", "V1.y", "V2.y", "flowcell.x", "lane.x")]
colnames(fqlist) <- c("sample", "plate","kb1", "fq1", "kb2", "fq2", "flowcell", "lane") 

fqlist[,fq1 := paste0("/scratch/alpine/c837403421@colostate.edu/GRASS/fastqs/", fq1)]
fqlist[,fq2 := paste0("/scratch/alpine/c837403421@colostate.edu/GRASS/fastqs/", fq2)]


# append species ID
fqlist[,species := meta$Species_code[match(sample, meta$BGP_ID)]]

# append the rest of the metadata, determine which samples we are changing IDs for
fqlistm <- meta
colnames(fqlistm)[which(colnames(meta) == "BGP_ID")] <- "sample"
fqlistm <- merge(fqlist, fqlistm, by = "sample")
fqlistm[which(fqlistm$State == "KY" & fqlistm$plate != "plate2"), sample := paste0(sample, "_orig")]

# make the final file, split by species, write
units_file <- data.table(sample = fqlistm$sample, 
                         unit = 1, 
                         library = fqlistm$plate,
                         flowcell = fqlistm$flowcell,
                         platform = "ILLUMINA", 
                         lane = fqlistm$lane,
                         sample_id = fqlistm$sample,
                         barcode = paste0(fqlistm$sample, "-", fqlist$plate),
                         fq1 = fqlistm$fq1,
                         fq2 = fqlistm$fq2,
                         kb1 = fqlistm$kb1,
                         kb2 = fqlistm$kb2)
units_file[,unit := 1:.N, by = sample_id]

units_file <- split(units_file, fqlist$species)

lapply(names(units_file), 
       function(x) fwrite(units_file[[x]], 
                          paste0("../../data/metadata/units_", x, ".tsv"), 
                          sep = "\t", 
                          col.names = TRUE, row.names = FALSE))

save_meta <- fqlistm[-which(duplicated(sample)),]
rm.cols <- c("fq1", "fq2", "kb1", "kb2")
save_meta <- save_meta[,-..rm.cols]
fwrite(save_meta, "../../data/metadata/all_sequenced_ind_meta.tsv", row.names = TRUE, col.names = TRUE, quote = FALSE, sep = "\t")



# prepare the chromosome and scaffold groups
## read and prepare chomosomes.tsv
chr_size <- 4e6
genome_key <- data.table(file = c("GCA_031885435_1_SAVS.fna.gz.fai", "GCA_031885435_1_SAVS.fna.gz.fai", "GCA_039654755_1_LLSP.fna.gz.fai"),
                         species = c("GRSP", "BAIS", "CCLO"))
gfai <- unlist(lapply(genome_key$file, function(x) list.files("../../data/metadata/", x, full.names = TRUE)))
genome_fais <- lapply(gfai, fread, header = FALSE, col.names = c("chrom", "num_bases", "x1", "x2", "x3"))
genome_fais <- lapply(genome_fais, function(x) x[,cumlen := cumsum(num_bases)])

names(genome_fais) <- genome_key$species

chroms <- lapply(genome_fais, function(x) x[num_bases >= chr_size,])
lapply(names(chroms), function(x){
  fwrite(chroms[[x]][,c("chrom", "num_bases")], paste0("../../data/metadata/chromosomes_", x, ".tsv"), sep = "\t", col.names = TRUE, quote = FALSE)
})

## prepare scaffolds file
chunk_size <- as.list(rep(chr_size,3))
names(chunk_size) <- names(genome_fais)
scaff_group <- function(x, csize){
  
  # scaff <- x[num_bases < chr_size & num_bases >= min_size,]
  scaff <- x[num_bases < chr_size,]
  tbin <- 0
  prog <- 0
  for(i in 1:nrow(scaff)){
    prog <- prog + scaff[i,num_bases]
    out_of_bin <- floor(prog/csize)
    if(out_of_bin > 0){
      tbin <- tbin + 1
      prog <- scaff[i,num_bases]
    }
    scaff[i,bin := tbin]
  }
  scaff[,scaff_cumlen := cumsum(num_bases), by = bin]
  scaff[,bin := bin + 1]

  
  
  # scaff[,cumlen := cumsum(num_bases)]
  # scaff[,bin := floor(cumlen/csize)]
  # scaff[,scaff_cumlen := cumsum(num_bases), by = bin]
  # adjusts <- scaff$scaff_cumlen %% csize == 0
  # if(any(adjusts)){
  #   scaff[which(adjusts), bin := bin - 1]
  #   scaff[,scaff_cumlen := cumsum(num_bases), by = bin]
  # }
  # if(any(scaff$bin == 0)){
  #   scaff[,bin := bin + 1]
  # }
  # 
  # 
  #
  hist(table(scaff$bin))
  cat("Nbins:", length(unique(scaff$bin)), "\t", "Max len:", max(scaff$scaff_cumlen), "\nMax scaffs per bin:", max(table(scaff$bin)), "\n" )
  gaps <- !1:max(scaff$bin) %in% unique(scaff$bin)
  print(unique(scaff$bin))
  if(any(gaps)){stop("Some scaffolds are too big to fit in chunks!\nBad chunks:", paste0((1:max(scaff$bin))[gaps], collaspe = ","))}
  
  return(scaff)
}

scaffs <- lapply(names(genome_fais), function(x) scaff_group(genome_fais[[x]], chunk_size[[x]]))
names(scaffs) <- names(genome_fais)
scaffs <- lapply(names(scaffs), function(x){
  y <- scaffs[[x]]
  y[,cumul := cumsum(num_bases)]
  y[,id := sprintf("scaff_group_%03d", bin)]
  y[,len := num_bases]
  y <- y[,c("id", "chrom", "len", "cumul")]
  return(y)
})

names(scaffs) <- names(genome_fais)

lapply(names(scaffs), function(x){
  fwrite(scaffs[[x]], paste0("../../data/metadata/scaffold_groups_", x, ".tsv"), col.names = TRUE, row.names = FALSE, sep = "\t", quote = FALSE)
})

# make the scatter files using a slightly edited version of Eric's script
options(scipen = 999)
cmd <- paste0("Rscript sequence-scatter-bins.R ", 
              paste0("../../data/metadata/chromosomes_", names(genome_fais), ".tsv "),
              paste0("../../data/metadata/scaffold_groups_", names(genome_fais), ".tsv "),
              2000000, " ",
              paste0("../../data/metadata/scatters_2000000_", names(genome_fais), ".tsv")
              )
lapply(cmd, system)