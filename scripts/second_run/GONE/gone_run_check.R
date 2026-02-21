library(data.table)
dir <- "data/processed/even_GONE_mgc1/"
parmfile <- "gone_parmfile.txt"
new_parmfile <- "gone_parmfile_bads.txt"

cmd <- paste0("ls -lS ", dir, "*results*.txt", " > ", dir, "run_info.txt")
cat("ls command:", cmd, "\n")

system(cmd)
d <- fread(paste0(dir, "run_info.txt"))

p <- fread(parmfile)

d[,r := gsub(".+_results_r", "", V9)]
d[,r := gsub("\\.txt", "", r)]

completed_runs <- as.numeric(d$r)
completed_runs <- sort(d$r)
missing_runs <- which(!(1:nrow(p) %in% completed_runs))


d <- d[which(d$V5 == "0"),]

d <- sort(as.numeric(unlist(d$r)))

p <- fread(parmfile)

p[d,2] <- sample(1000000, length(d), FALSE)


fwrite(p, "gone_parmfile_bads.txt", col.names = FALSE, 
       row.names = FALSE, quote = FALSE, sep = "\t")

missing_runs <- sort(unique(d, missing_runs))

mlr <- paste0(dir, "bad_runs.txt")
writeLines(paste0(missing_runs, collapse = ","), mlr)
cat("Number of missing runs:", length(d), "\n")
if(length(d) > 0){writeLines(paste0(missing_runs, collapse = ","), mlr);cat("Missing runs file:", mlr, "\n")}
