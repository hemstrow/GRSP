library(data.table); source("../../genoscape_func.R"); library(sf); library(ggplot2)

#==========prep input poplists for preparing data for GONE===========
# define spatial groups to run
meta <- fread("../../../data/metadata/second_round_meta.txt")
header <- readLines("../../../data/metadata/mac2_header.txt")
header <- header[length(header)]
header <- strsplit(header, "\t")
header <- unlist(header)
header <- header[-c(1:9)]


header <- gsub("_orig", "", header)


background <- rnaturalearth::ne_states(country = c("United States of America", "Canada", "Mexico", "Guatemala", "Panama", "Belize", "Nicaragua", "Costa Rica", "Honduras", "El Salvador"), returnclass = 'sf')
meta <- meta[meta$sample %in% header,]
meta <- meta[-which(is.na(meta$Long)),]
groups <- group_points(meta, 5e4, crs = st_crs(background), coords = c("Long", "Lat"))

large_groups <- groups$simplified[which(groups$simplified$n >= 10),]
ggplot() + geom_sf(data = background) +
  geom_point(data = large_groups, aes(x = Long, y = Lat, size = n), color = "red")


# write out popfiles
bn <- "../../../data/metadata/GONE_popfiles/"
for(i in 1:nrow(large_groups)){
  tm <- groups$full[which(groups$full$group  == large_groups$group[i]),]
  writeLines(tm$sample, paste0(bn, "sg_", large_groups$group[i], "_popfile.txt"))
}

# year info and more for metadata file
year_medians <- groups$full[,list(med_year = median(Year)), by = group]
large_groups <- merge(large_groups, year_medians, by = "group", sort = FALSE)
fwrite(large_groups[,.(group, Long, Lat, med_year)], paste0(bn, "popkey.txt"))

# lastly, the merged file
tm <- meta[!meta$State %in% c("FL", "GA", "MD") & meta$Year > 2020,]
median(tm$Year)
writeLines(tm$sample, paste0(bn, "sg_W", "_popfile.txt"))

#========define GONE parameter file=========
p <- c("GONE/sg_10_popfile_sub.RDS",
       "GONE/sg_11_popfile_sub.RDS",  
       "GONE/sg_4_popfile_sub.RDS",  
       "GONE/sg_7_popfile_sub.RDS",  
       "GONE/sg_9_popfile_sub.RDS",
       "GONE/sg_6_popfile_sub.RDS",  
       "GONE/sg_8_popfile_sub.RDS")

seeds <- 162514:(162514+99)
seeds <- rep(seeds, length.out = 100*length(p))

p <- data.frame(rep(p, each = 100), seeds)
p$pop <- gsub(".+/", "", gsub("_popfile.+", "", p[,1]))
write.table(p, "../../../data/metadata/GONE_popfiles/gone_parmfile.txt", row.names = F, col.names = F, sep = "\t", quote = F)

#========define parmfile for W vcf run======
p <- c("sg_W_popfile_sub.recode.vcf")

seeds <- 162514:(162514+99)
seeds <- rep(seeds, length.out = 100*length(p))

p <- data.frame(rep(p, each = 100), seeds)
p$pop <- gsub(".+/", "", gsub("_popfile.+", "", p[,1]))
write.table(p, "../../../data/metadata/GONE_popfiles/gone_parmfile_W_vcf.txt", row.names = F, col.names = F, sep = "\t", quote = F)
