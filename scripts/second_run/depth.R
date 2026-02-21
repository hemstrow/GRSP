library(data.table); library(ggplot2)
meta <- fread("data/metadata/second_round_meta.txt")

idepths <- fread("data/second_run/pass-maf-0_maf0.05_GQ6_lmiss.5_depth.idepth")

idepths <- merge(idepths, meta, by.x = "INDV", by.y = "sample")

ggplot(idepths, aes(x = State, y = MEAN_DEPTH)) +
  geom_boxplot() +
  geom_jitter(height = 0)


pca <- data.table::fread("results/GRSP/second_run/pcangsd_k4.cov")
colnames(pca) <- paste0("PC", 1:ncol(pca))
fam <- data.table::fread("results/GRSP/second_run/pass-maf-0_maf0.05_GQ6_lmiss.5_imiss.75_GQF13_concat_minGP0.95_finallimiss_0.9.recode_plink.fam")
fam <- data.table(sample=fam$V2)

pca <- cbind(pca, fam)

pca <- merge(pca, idepths, all.x = TRUE, by.x = "sample", by.y = "INDV")

ggplot(pca, aes(x = PC1, y = PC2, color = MEAN_DEPTH, state = State)) + geom_point() +
  theme_bw() + 
  khroma::scale_color_batlow()


ggplot(pca) +
  geom_boxplot(aes(y = MEAN_DEPTH, x = State), outliers = FALSE) +
  geom_jitter(aes(y = MEAN_DEPTH, x = State, color = -log10(PC2)), height = 0, size = 4) +
  khroma::scale_color_batlow()


ldepths <- fread("data/second_run/pass-maf-0_maf0.05_GQ6_lmiss.5_depth.ldepth")
ggplot(ldepths, aes(x = SUM_DEPTH)) +
  geom_density()





q <- fread("results/GRSP/fastmixture/ld_pruned/second_run/pop_K4/pop_K4-combined-merged.txt")
q <- q[,-c(1,6)]
colnames(q) <- paste0("Clust", 1:4)
famtq <- data.table::fread("results/GRSP/fastmixture/ld_pruned/second_run/plink_input.fam")
q$sample <- famtq$V2
q <- merge(q, fread("data/second_run/pass-maf-0_maf0.05_GQ6_lmiss.5_depth.idepth"), by.y = "INDV", by.x = "sample", all.x = TRUE)
q <- merge(q, meta[,c("sample", "State")], by = "sample")
q <- melt(q, id.vars = c("sample", "MEAN_DEPTH", "N_SITES", "State"))

ggplot(q, aes(x = State, y = MEAN_DEPTH, color = value)) +
  geom_boxplot(outliers = FALSE) +
  geom_jitter(height = 0, size = 2) +
  khroma::scale_color_batlow() +
  facet_grid(variable~.) +
  theme_bw()

ggplot(q, aes(y = value, x = MEAN_DEPTH)) +
  geom_jitter(aes(color = State), height = 0, size = 2) +
  khroma::scale_color_batlow(discrete = TRUE) +
  facet_grid(variable~.) +
  theme_bw() +
  geom_smooth(method = "lm")



flt_depth <- fread("data/second_run/flt_depths.txt", header = TRUE)
flt_depth[,sample := gsub(".+\\/", "", gsub("\\.sort.+", "", file))]
flt_depth <- merge(flt_depth, meta, by = "sample", all.x = TRUE)

ggplot(flt_depth[breeding_call != "nonbreeding",], aes(x = State, y = depth, color = State)) +
  geom_boxplot() +
  geom_jitter(height = 0) +
  theme_bw() +
  khroma::scale_color_batlow(discrete = TRUE) +
  theme(axis.text.x = element_text(angle = 90)) +
  geom_hline(yintercept = 3, color = "red") +
  geom_hline(yintercept = 4, color = "red", linetype = "dashed") +
  geom_hline(yintercept = 6, color = "blue")


ggplot(flt_depth, aes(x = State, y = depth, color = State)) +
  geom_boxplot() +
  geom_jitter(height = 0) +
  theme_bw() +
  khroma::scale_color_batlow(discrete = TRUE) +
  theme(axis.text.x = element_text(angle = 90)) +
  geom_hline(yintercept = 3, color = "red") +
  geom_hline(yintercept = 4, color = "red", linetype = "dashed") +
  geom_hline(yintercept = 6, color = "blue")

ggplot(flt_depth, aes(y = depth, x = ave_depth, color = State)) +
  geom_point() +
  theme_bw() +
  khroma::scale_color_batlow(discrete = TRUE) +
  geom_abline(intercept = 0, slope = 1)

  
