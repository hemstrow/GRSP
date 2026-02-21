library(data.table)
target_depth <- 6
min_depth <- 3
i <- as.numeric(commandArgs(TRUE)[1])
info <- fread("./results/bqsr-round-0/DS_control/sample_info.tsv", header = TRUE)
bdir <- "./results/bqsr-round-0/mkdup"
units <- fread("/projects/c837403421@colostate.edu/GRASS/data/metadata/units_GRSP.tsv", header = TRUE)

# read and figure out targets
info$ave_depth <- as.numeric(info$ave_depth)
info[,sub := target_depth/ave_depth]
if(!dir.exists(paste0(bdir, "/sub_", target_depth))){dir.create(paste0(bdir,"/sub_", target_depth))}

keeps <- info[ave_depth > 3,]

# downsample
cat("Working on sample ", i, ", ", keeps$sample[i], ":\tdepth = ", keeps$ave_depth[i], "\t")
ofile <- paste0(bdir,"/sub_", target_depth, "/", keeps$sample, ".bam")
ifile <- paste0(bdir, "/", keeps$sample, ".bam")
if(keeps$sub[i] < 1){
  cat("Downsampling to: ", keeps$sub[i], "\n")
  cmd <- paste0("samtools view --subsample ", keeps$sub[i], " --subsample-seed 1 ",
                "-b ", ifile[i],
                "> ", ofile[i])
  system(cmd)
  cmd <- paste0("samtools index ", ofile[i])
  system(cmd)
}
if(keeps$sub[i] >= 1){
  cat("Copying.\n")
  file.copy(ifile[i], ofile[i])
  file.copy(gsub("\\.bam$", ".bai", ifile[i]), gsub("\\.bam$", ".bai", ofile[i]))
}



# # note res--do only this on a non-array run
# units_adjusted <- units[sample %in% info$sample,]
# fwrite(units_adjusted, "adjusted_units_GRASS.tsv", col.names = TRUE, row.names = TRUE, sep = "\t")
# fwrite(keeps, "sample_info.tsv", col.names = TRUE, row.names = TRUE, sep = "\t")

