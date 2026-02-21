library(ggplot2); library(sf); library(data.table);
library(cowplot)

#===========Panel A: map=========
# background
background <- rnaturalearth::ne_states(country = c("United States of America", "Canada", "Mexico"), 
                                       returnclass = 'sf')
crs <- st_crs(background)
ncrs <- "+proj=robin +lon_0=0 +x_0=0 +y_0=0 +datum=WGS84"

background <- rbind(as.data.table(background), 
                    as.data.table(rnaturalearth::ne_countries(
                      country = c("Guatemala", "Panama", "Belize", "Nicaragua", 
                                  "Costa Rica", "Honduras", "El Salvador",
                                  "Brazil", "Colombia", "Ecuador",
                                  "Peru", "Guyana",
                                  "Suriname", 
                                  "France", # French Guiana ...no comment
                                  "Venezuela", "Bolivia",
                                  "Chile"), 
                      returnclass = 'sf')),
                    fill = TRUE)
background <- st_as_sf(background)
st_crs(background) <- crs
background <- st_crop(background, y = c(xmin = -150, xmax = -30, ymin = -60, ymax = 80))

# "populations"
pop_lims <- data.table(pop = c("A", "B", "C", "D"),
                       ymin = c(35, 40, 20, 25),
                       ymax = c(50, 50, 35, 30),
                       xmin = c(-120, -90, -90, -105),
                       xmax = c(-100, -60, -60, - 95))

pops <- vector('list', nrow(pop_lims))
for(i in 1:nrow(pop_lims)){
  tlim <- unlist(pop_lims[i,-1])
  pops[[i]] <- st_polygon(
    list(cbind(
        tlim[c(3,4,4,3,3)], # x
        tlim[c(1,1,2,2,1)]))) # y
  pops[[i]] = st_as_sf(st_sfc(pops[[i]], crs=crs))
  pops[[i]]$pop <- pop_lims$pop[i]
}

pops <- rbindlist(pops)
pops <- st_as_sf(pops, crs = crs)
pops <- st_transform(pops, st_crs(background))

# grid
gbck <- st_crop(background, 
                c(xmin = -150, xmax = -30, ymin = 10, ymax = 80))
grid <- st_as_sf(st_make_grid(gbck, 
                              n = 300))
# grid <- st_centroid(grid)
grid <- st_filter(grid, background)
grid$id <- 1:nrow(grid)
## remove the yucatan part
rmbbox <- st_bbox(c(xmin = -95, xmax = -84, ymax = 25, ymin = 0), crs = crs)
rmbbox <- st_as_sfc(rmbbox)
rmbbox <- st_filter(grid, rmbbox)
grid$rm <- ifelse(grid$id %in% rmbbox$id, 1, 0)
grid <- grid[-which(grid$rm == 1),]

# alphas
dists <- st_distance(grid, pops)
alphas <- matrix(1, nrow = nrow(dists), ncol = ncol(dists))
colnames(alphas) <- pops$pop
dists <- matrix(as.numeric(dists), nrow(dists))
alphas[dists == 0] <- 0
tvals <- which(dists > 0 & dists < 500000)
alphas[tvals] <- 0 + (dists[tvals] - 0) * ((1 - 0) / (500000 - 0))
alphas <- 1 - alphas

# format grid
grid <- cbind(grid, alphas)
grid <- as.data.table(grid)
temp <- st_as_sf(grid)
st_crs(temp) <- crs
mgrid <- melt(grid, id.vars = c("x", "id"))
mgrid$value <- as.numeric(mgrid$value)
mgrid <- st_as_sf(mgrid)
mgrid <- mgrid[-which(mgrid$value == 0),]
st_crs(mgrid) <- crs
mgrid <- st_transform(mgrid, ncrs)
background <- st_transform(background, crs = ncrs)
pops <- st_transform(pops, crs = ncrs)

mpoly_centroid <- function(mpoly, return = "coords"){
  c1 <- st_centroid(mpoly)
  tcrs <- st_crs(mpoly)
  c1 <- st_multipoint(st_coordinates(c1))
  c2 <- st_centroid(c1)
  c2 <- st_coordinates(c2)
  if(return == "coords"){
    return(c2)
  }
  c2 <- st_as_sf(as.data.frame(c2),coords = c("X", "Y"), crs = tcrs)
  return(c2)
}
# non-breeding
nb <- cbind(data.table(pop = c("A", "B", "C", "D")),
            rbind(st_coordinates(st_centroid(background[which(background$name == "Baja California Sur"),])),
                  st_coordinates(st_centroid(background[which(background$name == "Venezuela"),])),
                  st_coordinates(st_centroid(background[which(background$name == "Nicaragua"),])),
                  st_coordinates(st_centroid(background[which(background$name == "Chiapas"),]))
            ))

colnames(nb) <- c("pop", "winterX", "winterY")
nb <- cbind(nb,
            rbind(mpoly_centroid(mgrid[which(mgrid$variable == "A" & mgrid$value == 1),]),
                  mpoly_centroid(mgrid[which(mgrid$variable == "B" & mgrid$value == 1),]),
                  mpoly_centroid(mgrid[which(mgrid$variable == "C" & mgrid$value == 1),]),
                  mpoly_centroid(mgrid[which(mgrid$variable == "D" & mgrid$value == 1),])))

# demographies
logistic_growth <- function(n, K, r, gens){
  out <- numeric(gens + 1)
  out[1] <- n
  for(i in 2:length(out)){
    out[i] <-  (K*out[i-1]*exp(r))/(K + out[i-1]*(exp(r*1) - 1))
  }
  return(out)
}
demoA <- data.table(pop = "A",
                    gen = 1:100,
                    n = logistic_growth(10000, 1000, .02, 99))
demoB <- data.table(pop = "A",
                    gen = 1:100,
                    n = logistic_growth(10000, 15000, .05, 99))
demoAp <- ggplot(demoA, aes(x = gen, y = n)) +
  geom_line(size = .5) +
  theme_classic() +
  scale_x_continuous(expand = c(0,0)) +
  theme(axis.text = element_blank(),
        axis.ticks = element_blank(),
        axis.title = element_text(size = 6),
        plot.background = element_rect(fill = alpha("white", .95),
                                       color = NA),
        panel.background = element_rect(fill = NA,
                                        color = NA)) +
  xlab("Generation") +
  ylab(expression(italic(N[e])))
posA <- mpoly_centroid(mgrid[which(mgrid$variable == "A" & mgrid$value == 1),])
adj <- .5e6
posA <- c(xmin = posA[1] - adj,
          xmax = posA[1] + adj,
          ymin = posA[2] - adj,
          ymax = posA[2] + adj)

demoBp <- ggplot(demoB, aes(x = gen, y = n)) +
  geom_line(size = .5) +
  theme_classic() +
  scale_x_continuous(expand = c(0,0)) +
  theme(axis.text = element_blank(),
        axis.ticks = element_blank(),
        axis.title = element_text(size = 6),
        plot.background = element_rect(fill = alpha("white", .95),
                                       color = NA),
        panel.background = element_rect(fill = NA,
                                       color = NA)) +
  xlab("Generation") +
  ylab(expression(italic(N[e])))
posB <- mpoly_centroid(mgrid[which(mgrid$variable == "B" & mgrid$value == 1),])
posB[1] <- posB[1] - adj
posB <- c(xmin = posB[1] - adj,
          xmax = posB[1] + adj,
          ymin = posB[2] - adj,
          ymax = posB[2] + adj)

# make the map
map <- ggplot() +
  geom_sf(data = background, color = "darkgray", fill = "#e6e9ed") +
  geom_sf(data = mgrid, aes(alpha = value, fill = variable, color = variable), color = NA,
          show.legend = FALSE) +
  geom_sf(data = background, color = alpha("darkgray", .2), fill = NA) +
  ggspatial::geom_spatial_segment(data = nb,
                                  aes(x = X, y = Y,
                                      xend = winterX, yend = winterY,
                                      color = pop,
                                  ), show.legend = FALSE,
                                  linewidth = .75,
                                  arrow = grid::arrow(length = unit(.5, "lines")),
                                  crs = ncrs) +
  coord_sf(xlim = c(-1.2e7, -.35e7),
           ylim = c(.6e7, 0)) +
  scale_alpha_identity() +
  khroma::scale_color_bright() +
  khroma::scale_fill_bright() +
  theme_bw() +
  theme(panel.background = element_rect(fill = "#e6e9ff")) +
  theme(panel.background = element_rect()) +
  xlab("Longitude") +
  ylab("Latitude") +
  annotation_custom(ggplot2::ggplotGrob(demoAp), 
                    xmin = posA["xmin"], xmax = posA["xmax"],
                    ymin = posA["ymin"], ymax = posA["ymax"]
                    ) +
  annotation_custom(ggplot2::ggplotGrob(demoBp), 
                    xmin = posB["xmin"], xmax = posB["xmax"],
                    ymin = posB["ymin"], ymax = posB["ymax"]
  )

#===================Panel B: Spatially continuous variables=============
grid <- st_as_sf(st_make_grid(gbck, 
                              n = 300, square = FALSE)) # 300 makes it nice and smooth
grid <- st_transform(grid, ncrs)
grid <- st_filter(grid, background)
grid <- cbind(grid, st_coordinates(st_centroid(grid)))
grid$color <- grid$X + grid$Y

dcents <- rbind(st_centroid(background[background$name == "Ohio" & !is.na(background$name),]),
                st_centroid(background[background$name == "Kansas" & !is.na(background$name),]),
                st_centroid(background[background$name == "Baja California" & !is.na(background$name),]),
                st_centroid(background[background$name == "Georgia" & !is.na(background$name),]),
                st_centroid(background[background$name == "Alberta" & !is.na(background$name),]),
                st_centroid(background[background$name == "Utah" & !is.na(background$name),]))
cfs <- st_nearest_feature(grid, 
                             dcents)
dists <- numeric(length(cfs))
for(i in 1:length(unique(cfs))){
  dists[cfs == i] <- st_distance(grid[which(cfs == i),], dcents[i,])
}

alphas <- rep(1, length(dists))
alphas[dists == 0] <- 0
cdist <- 1.5e6
tvals <- which(dists > 0 & dists < cdist)
alphas[tvals] <- 0 + (dists[tvals] - 0) * ((1 - 0) / (cdist - 0))
alphas <- 1 - alphas

grid$alpha <- alphas
grid <- grid[which(grid$alpha != 0),]

l1s <- st_coordinates(st_centroid(background[background$name == "Arizona" & !is.na(background$name),]))
l1e <- st_coordinates(st_centroid(background[background$name == "Ohio" & !is.na(background$name),]))
arrows <- data.table(xstart = l1s[,"X"],
                     xend = l1e[,"X"],
                     ystart = l1s[,"Y"],
                     yend = l1e[,"Y"])

line1 <- st_linestring(matrix(c(l1s[,"X"], l1s[,"Y"], 
                                l1e[,"X"], l1e[,"Y"]),
                              ncol = 2, 
                              byrow = TRUE))
line1 <- st_sfc(line1, crs = ncrs)
arrows_sf <- st_sf(geometry = line1)
label_point <- st_coordinates(st_centroid(arrows_sf))

ggplot() +
  geom_sf(data = grid, aes(fill = color, alpha = alpha), color = NA) +
  geom_sf(data = background, color = "#505050FF", fill = NA) +
  coord_sf(xlim = c(-1.2e7, -.5e7),
           ylim = c(.6e7, .2e7)) +
  ggspatial::geom_spatial_segment(data = arrows,
               aes(x = xstart, y = ystart,
                   xend = xend, yend = yend), 
               crs = ncrs,
               show.legend = FALSE,
               linewidth = .9,
               arrow = grid::arrow(length = unit(.5, "lines"))) +
  ggtext::geom_richtext(data = as.data.frame(label_point),
                       aes(x = X, y = Y + Y*.075),
                       label = "Population Trend",
                       size = 4,
                       fill = alpha("white", .5),
                       angle = 12.3,
                       label.color = NA) +
  khroma::scale_fill_batlow() +
  scale_alpha_identity() +
  theme_bw() +
  theme(panel.background = element_rect(fill = "#e6e9ff")) +
  theme(panel.background = element_rect()) +
  xlab("Longitude") +
  ylab("Latitude") +
  guides(fill = guide_colorbar(title = "Environmental Suitability"))


