library(snpR); library(ggplot2); library(sf)
d <- readRDS("data/second_run/pass-maf-0_maf0.05_concat_minGP0.95_lmiss_0.9.recode_hfhet0.55_snpR.RDS")
snp.meta(d)$CHROM <- gsub("\\.", "_", snp.meta(d)$CHROM)

d <- d[CHROM = c("CM063133_1")]
dsub <- d[sample(nrow(d), 5000, FALSE)]

dsub <- calc_pairwise_ld(dsub, verbose = TRUE, par = 2)
plot_pairwise_ld_heatmap(dsub)
ld <- get.snpR.stats(dsub, stats = "ld")
ld$LD$prox
ggplot(ld$LD$prox[ld$LD$prox$proximity >= 10e6 & ld$LD$prox$s1_position <= 10e6,],
       aes(x = s1_position, y = CLD, color = s2_position)) + geom_point() +
  khroma::scale_color_batlow()

ggplot(ld$LD$prox[ld$LD$prox$proximity >= 10e6 & ld$LD$prox$s2_position >= 20e6 & ld$LD$prox$CLD > .25,],
       aes(x = s2_position, y = CLD, color = s1_position)) + geom_point() +
  khroma::scale_color_batlow()

# start point for inv ~ 9389569
# end point for inv ~ 24096898
rm(dsub, ld)
d_inv <- d[which(snp.meta(d)$position >= 9300000 & snp.meta(d)$position <= 24200000)]
pca <- plot_clusters(d_inv)
type <- cutree(hclust(dist(pca$data$pca[,c("PC1")])), k = 3)
ggplot(cbind(pca$data$pca, type = type)) + geom_point(aes(x = PC1, y = PC2, color = as.factor(type))) +
  khroma::scale_color_highcontrast() + theme_bw()
table(data.frame(type = type,State = sample.meta(d)$State))

distrib <- cbind(sample.meta(d), type = type - 1)
source("scripts/genoscape_func.R")

background <- rnaturalearth::ne_states(country = c("United States of America", "Canada", "Mexico"), returnclass = 'sf')

groups <- group_points(distrib, crs = sf::st_crs(background), coords = c("Long", "Lat"), vars_to_average = "type")

gp <- as.data.table(groups$full)
freq_func <- function(x){
  sum(x)/(2*length(x))
}
freq <- gp[,list(freq = freq_func(type)), by = group]
groups$simplified <- merge(groups$simplified, freq, by = "group")
groups$simplified <- sf::st_as_sf(groups$simplified)
sf::st_crs(groups$simplified) <- st_crs(background)

ggplot(groups$simplified) + 
  geom_sf(data = background, fill = "#FEFCF7") +
  geom_sf(aes(color = freq, size = n)) +
  theme_bw() +
  khroma::scale_color_batlow() +
  scale_size_continuous(range = c(3, 10), breaks = seq(1, max(groups$simplified$n), by = 5)) +
  coord_sf(ylim = c(23, 60), xlim = c(-140, -65)) +
  theme(panel.background = element_rect(fill = "#DDEBF6"))
  
fwrite(distrib, "data/second_run/chr7_inversion_type.txt", sep = "\t", col.names = TRUE, row.names = FALSE)

d_chr7_noinv <- d[which(snp.meta(d)$position < 9300000 | snp.meta(d)$position > 24200000)]
saveRDS(d_chr7_noinv, "data/second_run/pass-maf-0_maf0.05_concat_minGP0.95_lmiss_0.9.recode_hfhet0.55_chr7noinv_snpR.RDS")
