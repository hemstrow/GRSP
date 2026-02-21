library(data.table); library(ggplot2);

#============initial prep=============
meta <- fread("data/metadata/second_round_meta.txt")
header <- readLines("data/metadata/assignment_all_samps_header.txt")
header <- strsplit(header, "\t")
header <- unlist(header)
header <- header[-c(1:9)]


metas <- data.table(vcf = header)
metas <- merge(metas, meta, by.x = "vcf", by.y = "sample", sort = FALSE)


metas[,class := ifelse(metas$breeding_call == "nonbreeding", "UNK",
                       ifelse(metas$State == "FL", "FL",
                              ifelse(metas$State == "GA", "GA",
                                     "WE")))]

metas$samp_num <- 0:(nrow(metas) - 1)
metas <- metas[-which(breeding_call == "KY_old_unsure"),]

reference_samples <- metas[which(class != "UNK"),]
reference_samples[,Ind := paste0("Ind", samp_num)]
fwrite(reference_samples[,.(Ind, class)], "results/GRSP/WGSassign/WGSassign_breeders_metafile.txt", sep = "\t",
       col.names = FALSE, row.names = FALSE, eol = "\n")

# After this, run the 1_known_eff_ne.sh script with the correct inputs

#==================even out NeObs for all SNPs============
# run after completing a burnin WGSassign run.
meta <- fread("results/GRSP/WGSassign/WGSassign_breeders_metafile.txt", header = FALSE)
obs <- fread("results/GRSP/WGSassign/breeders_check_all_SNPs_WGSassign_1ne.ne_ind.txt")

meta$ne <- obs$V1

meta <- merge(meta, reference_samples, by.x = "V1", by.y = "Ind", sort = FALSE)

## select samples in an even way spatially
total_ne <- tapply(meta$ne, meta$class, sum)

min_ess <- total_ne[which.min(total_ne)]

get_requested_ess <- function(x, target, by = NULL, fudge = 0.1){
  keeps <- numeric()
  total_ess <- 0
  
  type_opts <- target
  hit_opts <- character()
  while(total_ess < target){
    # choose
    poss <- which(!x[[by]] %in% hit_opts)
    poss <- poss[!(poss %in% keeps)]
    poss <- poss[!(x[poss,]$ne > ((target + (target*fudge)) - total_ess))]
    if(length(poss) < 1){
      break
    }
    
    # update
    keeps <- c(keeps, sample(poss, 1))
    total_ess <- total_ess + x$ne[keeps[length(keeps)]]
    hit_opts <- c(hit_opts, x[[by]][keeps[length(keeps)]])
    
    # reset hit_opts if done all groups
    if(all(x[[by]] %in% hit_opts)){
      hit_opts <- character()
    }
  }
  
  return(x[sort(keeps),])
}

# figure out targeted breeding groups
background <- rnaturalearth::ne_states(country = c("United States of America", "Canada", "Mexico"), returnclass = 'sf')

range <- sf::st_read("data/graspa_range_2022/graspa_range_2022.gpkg")
range <- range[range$season == "breeding",]
range <- sf::st_transform(range, sf::st_crs(background))
range <- sf::st_as_sf(range)
ggplot() +
  geom_sf(data = background) +
  geom_sf(data = range) +
  geom_point(data = meta, aes(x = Long, y = Lat, ID = sg, state = State))

target_groups <- c(3, #CA
                   17, #MT
                   29, #AB
                   6, #SD/ND
                   7, #CO
                   16, #MN
                   4, #KS
                   8,#AZ
                   11) #MD 

set.seed(12329) # this seed keeps one sample from each group above
WE_keeps <- get_requested_ess(meta[class == "WE" & sg %in% paste0(target_groups, "_breeding"),],
                              target = min_ess, 
                              by = "sg")
nrow(WE_keeps)


set.seed(12323)
GA_keeps <- get_requested_ess(meta[class == "GA",],
                              target = min_ess, 
                              by = "sg")

total_keeps <- rbindlist(list(WE_keeps, GA_keeps,
                              meta[class == "FL",]))
total_keeps <- dplyr::arrange(total_keeps, samp_num)
total_keeps
tapply(total_keeps$ne, total_keeps$class, sum)
fwrite(total_keeps[,.(V1, class)], "results/GRSP/WGSassign/WGSassign_breeders_balanced_metafile.txt", 
       sep = "\t",
       col.names = FALSE, row.names = FALSE, eol = "\n")

# After this, run the 2_run_knowns.sh script with the correct inputs

#=============evaluate self-assignment accuracy across 10 partitions========
meta <- fread("results/GRSP/WGSassign/WGSassign_breeders_balanced_metafile.txt", header = FALSE)

LF <- list.files("results/GRSP/WGSassign/", "LOO", full.names = TRUE)
LFl <- vector("list", length(LF))
for(i in 1:length(LFl)){
  LFl[[i]] <- fread(LF[i], header = FALSE)
  colnames(LFl[[i]]) <- fread(gsub("like_LOO", "names", LF[i]), header = FALSE)[[1]]
  LFl[[i]] <- cbind(meta, LFl[[i]])
  LFl[[i]][,partition := gsub(".+inds_", "", gsub("\\.pop_like.+", "", LF[i]))]
}
LFl <- rbindlist(LFl)

LFl <- melt(LFl, id.vars = c("V1", "V2", "partition"), 
            value.name = "AssignedLike",
            variable.name = "AssignedPop")

LFl <- LFl[,AssignedProb := round(exp(AssignedLike - max(AssignedLike)) / sum(exp(AssignedLike - max(AssignedLike))),2 ),
           by = c("V1", "partition")]

LFsum <- LFl[,list(prop_assigned = sum(AssignedProb)/length(unique(LFl$partition))),
             by = .(V1, V2, AssignedPop)]
LFsumd <- dcast(LFsum, V1 + V2 ~ AssignedPop, value.var = "prop_assigned") # MD and WE are very conflated  (as suspected), probably best to lump these and re-run
# Pretty good without MD, only one FL sample assigns to Western.

#==============prepare stuff for unknown assignment==========================
meta <- fread("data/metadata/second_round_meta.txt")
header <- readLines("data/metadata/assignment_all_samps_header.txt")
header <- strsplit(header, "\t")
header <- unlist(header)
header <- header[-c(1:9)]


metas <- data.table(vcf = header)
metas <- merge(metas, meta, by.x = "vcf", by.y = "sample", sort = FALSE)


metas[,class := ifelse(metas$breeding_call == "nonbreeding", "UNK",
                       ifelse(metas$State == "FL", "FL",
                              ifelse(metas$State == "GA", "GA",
                                     "WE")))]

metas$samp_num <- 0:(nrow(metas) - 1)
metas <- metas[-which(breeding_call == "KY_old_unsure"),]

unk_samples <- metas[which(class == "UNK"),]
unk_samples[,Ind := paste0("Ind", samp_num)]
fwrite(unk_samples[,.(Ind, class)], "results/GRSP/WGSassign/WGSassign_nonbreeders_metafile.txt", sep = "\t",
       col.names = FALSE, row.names = FALSE, eol = "\n")

# After this, run the 3_run_unknowns.sh script with the correct inputs

#=============check results=========================================
