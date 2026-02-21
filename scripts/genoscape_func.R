plot_genoscape <- function(qfile, coords, background = NULL, range, resolution = c(500, 500),
                           palette = khroma::color("batlow"),
                           cluster_names = NULL,
                           alpha_cut = .7,
                           alpha_cut_low = .3,
                           alpha_scale = 1,
                           buffer_dist = 5e5,
                           dist_max_penalty = .5,
                           pure_color_cut = .8,
                           plot_limits = NULL){

  #============setup================
  if(!is.matrix(qfile) & !is.data.frame(qfile)){
    q <- data.table::fread(qfile)
  }
  else{
    q <- as.matrix(qfile); rm(qfile)
  }
  
  
  
  window <- if(!is.null(background)){
    sf::st_bbox(background)
  }
  else{
    sf::st_bbox(range)
  }
  
  #===========interpolate===========
  if(is.function(palette)){pal <- palette(ncol(q))}
  else{pal <- palette}
  genoscape_brick <- tess3Q_map_rasters_raw(
    x = as.matrix(q), 
    coord = sf::st_coordinates(coords),  
    map.polygon = range,
    window = window,
    resolution = resolution, # if you want more cells in your raster, set higher
    # this next lines need to to be here, but don't do much...
    col.palette = tess3r::CreatePalette(pal, ncol(q)), 
    method = "map.max", 
    interpol = tess3r::FieldsKrigModel(10),  
    main = "Ancestry coefficients",
    xlab = "Longitude", 
    ylab = "Latitude", 
    cex = .4
  )
  
  if(!is.null(cluster_names)){
    names(genoscape_brick) <- cluster_names
  }
  else{
    names(genoscape_brick) <- paste0("Cluster ", 1:ncol(q))
  }
  
  raster::crs(genoscape_brick) <- raster::crs(range)
  genoscape_brick <- raster::stack(genoscape_brick)
  
  
  #==========scale===============
  rsm <- qprob_rando_raster_gs(
    TRB = genoscape_brick,
    coords = coords,
    palette = palette,
    alpha_cut = alpha_cut,
    alpha_scale = alpha_scale,
    buffer_dist = buffer_dist,
    dist_max_penalty = dist_max_penalty,
    alpha_cut_low = alpha_cut_low,
    pure_color_cut = pure_color_cut
  )
  
  base_colors <- rsm$base_colors
  names(base_colors) <- names(genoscape_brick)
  rsm <- rsm$rs


  p <- ggplot() + 
    geom_sf(data = background) +
    geom_sf(data = range, color = ggplot2::alpha("black", .25)) +
    geom_tile(data = rsm, aes(x = x, y = y, fill = color, alpha = alpha_distpen_scale),
              show.legend = FALSE) +
    # geom_sf(data = dplyr::distinct(coords), aes(alpha = .05)) +
    geom_sf(data = background, fill = NA) +
    scale_fill_identity() +
    scale_alpha_identity() +
    ggnewscale::new_scale_fill() +
    geom_col(data = data.frame(Population = names(base_colors), # dummy points to allow for color guide
                                 X = min(rsm$x), Y = min(rsm$y)),
               aes(x = X, y = Y, fill = Population), alpha = 0) + 
    scale_fill_manual(values = base_colors, breaks = names(base_colors), drop = FALSE) +
    guides(fill = guide_legend(override.aes = list(alpha = 1))) +
    theme_bw()
  
  if(!is.null(plot_limits)){
    p <- p + coord_sf(xlim = plot_limits$x,
                      ylim = plot_limits$y)
  }
  
  return(list(genoscape_raw = genoscape_brick, genoscape_scaled = rsm, plot = p))
}

#' Spatially interpolate and plot (genetic) statistics
#' 
#' Interpolate any number of quantitative statistics (genetic or otherwise) 
#' across space by applying spatial population structure methods
#' to other variables.
#' 
#' Spatial interpolation is done at it's core by an adjusted
#' \code{\link[tess3r]{plot.tess3Q}} call. Point alpha (transparency) is then
#' adjusted based on proximity to sampled points according to user options to
#' reflect uncertainty farther away from where data was actually collected.
#' 
#' @param input_stats Statistics to impute and plot, either as a matrix
#'   with any number of columns or as a path to a file with such.
#' @param coords \code{\link[sf]{sf_multipoint}} object containing spatial
#'   coordinates for each point associated with the \code{input_stats}.
#' @param background \code{\link[sf]{sf_polygon}}, 
#'   \code{\link[sf]{sf_multipolygon}}, or NULL. Optional background layer
#'   on which to plot interpolations (such as a base map).
#' @param range \code{\link[sf]{sf_polygon}} or 
#'   \code{\link[sf]{sf_multipolygon}}. Area to which to restrict spatial
#'   interpolation, such as species range limit.
#' @param resolution numeric, default c(500, 500). Resolution at which to
#'   interpolate. Higher means longer run-time but denser interpolation.
#' @param palette \code{\link[ggplot2]{scale_fill_viridis}}-style palette
#'   function, default \code{\link[khroma]{scale_fill_hawaii}}. 
#'   The color scale to use for plotting, must be the function object and not
#'   a function call (e.g. no ending parentheses).
#' @param alpha_scale numeric, default 1. A scaling factor applied to the alpha
#'   used to down-weight points far from sampling locations.
#' @param buffer_dist numeric, default 5e5. Distance (in whatever coordinate
#'   units the CRS of the input \code{coords} are in) at which to apply the 
#'   maximum penalty for distance when calculating transparency.
#' @param dist_max_penalty numeric, default .75. Alpha penalty to apply to 
#'   points at the \code{buffer_dist} or beyond.
#' @param add_points logical or \code{\link[sf]{sf_multipoint}}, default FALSE. 
#'   Option to add observed points on top of spatial interpolation. If TRUE, 
#'   uses the provided \code{coords} and \code{input_stats}. If a different
#'   \code{\link[sf]{sf_multipoint}}, uses that instead by matching column
#'   names to the \code{input_stats}.
#' @param point_size numeric, default 3. Size of points to plot if using
#'   \code{add_points}.
#' @param plot_limits named list, default NULL. If provided, a list giving the
#'   bounding range for the plot, in the format 
#'   \code{list(y = c(23, 60), x = c(-140, -65)}.
#' @param jitter FALSE or length two numeric vector containing the x and y
#'   (width and height) to jitter points to allow multiple overlapping points
#'   to be visualized.
plot_spatial_interp <- function(input_stats, coords, background = NULL, range, resolution = c(500, 500),
                                palette = khroma::scale_fill_hawaii,
                                stat_names = NULL,
                                alpha_scale = 1,
                                buffer_dist = 5e5,
                                dist_max_penalty = .75,
                                add_points = FALSE,
                                point_size = 3,
                                plot_limits = NULL,
                                jitter = FALSE){

  #============setup================
  if(!is.matrix(input_stats) & !is.data.frame(input_stats)){
    q <- as.matrix(data.table::fread(input_stats))
  }
  else{
    q <- as.matrix(input_stats); rm(input_stats)
  }
  
  
  
  window <- if(!is.null(background)){
    sf::st_bbox(background)
  }
  else{
    sf::st_bbox(range)
  }
  
  #===========interpolate===========
  tpal <- khroma::color("batlow")
  genoscape_brick <- tess3Q_map_rasters_raw(
    x = as.matrix(q), 
    coord = sf::st_coordinates(coords),  
    map.polygon = range,
    window = window,
    resolution = resolution, # if you want more cells in your raster, set higher
    # this next lines need to to be here, but don't do much...
    col.palette = tess3r::CreatePalette(tpal(ncol(q)), ncol(q)), 
    method = "map.max", 
    interpol = tess3r::FieldsKrigModel(10),  
    main = "Ancestry coefficients",
    xlab = "Longitude", 
    ylab = "Latitude", 
    cex = .4
  )
  
  names(genoscape_brick) <- colnames(q)
  
  raster::crs(genoscape_brick) <- raster::crs(range)
  genoscape_brick <- raster::stack(genoscape_brick)
  
  
  #==========scale===============
  rsm <- qprob_rando_raster_interp(
    TRB = genoscape_brick,
    coords = coords,
    palette = palette,
    alpha_scale = alpha_scale,
    buffer_dist = buffer_dist,
    dist_max_penalty = dist_max_penalty,
    scale_ancestry = FALSE
  )
  
  if(is.null(stat_names)){
    stat_names <- unique(rsm$variable)
  }

  if(length(unique(rsm$variable)) == 1){
    p <- ggplot() + 
      geom_sf(data = background) +
      geom_sf(data = range, color = ggplot2::alpha("black", .25)) +
      geom_tile(data = rsm, aes(x = x, y = y, fill = value, alpha = alpha_distpen_scale)) +
      # geom_sf(data = dplyr::distinct(coords), aes(alpha = .05)) +
      palette() +
      scale_alpha_identity() +
      geom_sf(data = background, fill = NA) +
      labs(fill = stat_names) +
      theme_bw() +
      xlab("Longitude") +
      ylab("Latitude")

    if(!isFALSE(add_points)){
      if(!is.data.frame(add_points)){
        if(isFALSE(jitter[1])){
          p <- p +
            geom_point(data = cbind.data.frame(q, st_coordinates(coords)), 
                       aes_string(fill = as.character(unique(rsm$variable)), x = "X", y = "Y"), inherit.aes = FALSE, show.legend = FALSE,
                       color = "white", shape = 21, size = point_size)
        }
        else{
          p <- p +
            geom_jitter(data = cbind.data.frame(q, st_coordinates(coords)), 
                        aes_string(fill = as.character(unique(rsm$variable)), x = "X", y = "Y"), inherit.aes = FALSE, show.legend = FALSE,
                        color = "white", shape = 21, size = point_size, 
                        width = jitter[1], height = jitter[2])
        }
      }
      else{
        if(isFALSE(jitter[1])){
          p <- p +
          geom_sf(data = add_points, 
                  aes_string(fill = as.character(unique(rsm$variable))), inherit.aes = FALSE,show.legend = FALSE,
                  color = "white", shape = 21, size = point_size)
        }
        else{
          coords <- sf::st_coordinates(add_points)
          colnames(coords) <- c(".XX", ".YY")
          add_points <- cbind(as.data.frame(add_points), coords)
          p <- p +
            geom_jitter(data = add_points, 
                    aes_string(fill = as.character(unique(rsm$variable)),
                               x = ".XX",
                               y = ".YY"), inherit.aes = FALSE,show.legend = FALSE,
                    color = "white", shape = 21, size = point_size, height = jitter[1],
                    width = jitter[2])
        }
        
      }
    }
    
    if(!is.null(plot_limits)){
      p <- p + coord_sf(xlim = plot_limits$x,
                        ylim = plot_limits$y)
    }
    else{
      p <- p + coord_sf()
    }
  }
  else{
    pl <- vector("list", length(unique(rsm$variable)))
    for(i in 1:length(pl)){
      pl[[i]] <- ggplot() + 
        geom_sf(data = background) +
        geom_sf(data = range, color = ggplot2::alpha("black", .25)) +
        geom_tile(data = rsm[rsm$variable == unique(rsm$variable)[i],], aes(x = x, y = y, fill = value, alpha = alpha_distpen_scale)) +
        # geom_sf(data = dplyr::distinct(coords), aes(alpha = .05)) +
        palette() +
        scale_alpha_identity() +
        labs(fill = stat_names[i]) +
        geom_sf(data = background, fill = NA) +
        ggtitle(stat_names[i]) +
        theme_bw() +
        xlab("Longitude") +
        ylab("Latitude")
      
      if(!isFALSE(add_points)){
        if(!is.data.frame(add_points)){
          
          
          
          if(isFALSE(jitter[1])){
            pl[[i]] <- pl[[i]] +
              geom_point(data = cbind.data.frame(q, st_coordinates(coords)), 
                         aes_string(fill = as.character(unique(rsm$variable)[i]), x = "X", y = "Y"), inherit.aes = FALSE, show.legend = FALSE,
                         color = "white", shape = 21, size = point_size)
          }
          else{
            p[[i]] <- p[[i]] +
              geom_jitter(data = cbind.data.frame(q, st_coordinates(coords)), 
                          aes_string(fill = as.character(unique(rsm$variable))[i], x = "X", y = "Y"), inherit.aes = FALSE, show.legend = FALSE,
                          color = "white", shape = 21, size = point_size, 
                          width = jitter[1], height = jitter[2])
          }
        }
        else{
          
          if(isFALSE(jitter[1])){
             pl[[i]] <- pl[[i]] +
            geom_sf(data = add_points, 
                    aes_string(fill = as.character(unique(rsm$variable)[i])), inherit.aes = FALSE, show.legend = FALSE,
                    color = "white", shape = 21, size = point_size)
          }
          else{
            tcoords <- sf::st_coordinates(add_points)
            colnames(tcoords) <- c(".XX", ".YY")
            tadd_points <- cbind(as.data.frame(tadd_points), tcoords)
            p <- p +
              geom_jitter(data = tadd_points, 
                          aes_string(fill = as.character(unique(rsm$variable))[i],
                                     x = ".XX",
                                     y = ".YY"), inherit.aes = FALSE,show.legend = FALSE,
                          color = "white", shape = 21, size = point_size, height = jitter[1],
                          width = jitter[2])
          }
        }
      }
      
      if(!is.null(plot_limits)){
        pl[[i]] <- pl[[i]] + coord_sf(xlim = plot_limits$x,
                          ylim = plot_limits$y)
      }
      else{
        pl[[i]] <- pl[[i]] + coord_sf()
      }
    }
    
    p <- cowplot::plot_grid(plotlist = pl, axis = "bl", align = "hv")
  }
  
  
  
  return(list(genoscape_raw = genoscape_brick, genoscape_scaled = rsm, plot = p))
}

qprob_rando_raster_gs <- function(TRB, alpha_cut = .8,
                               coords,
                               palette = khroma::color("batlow"),
                               alpha_scale = 2,
                               buffer_dist = 750000,
                               dist_max_penalty = .75,
                               alpha_cut_low = .3,
                               scale_ancestry = TRUE,
                               pure_color_cut = .8) {
  if(scale_ancestry){
    rs <- as.data.frame(raster::rasterToPoints(TRB))
    rsq <- as.matrix(rs[,-c(1:2)])
    
    scal <- apply(rsq, 1, function(x){
      if(min(x) < 0){
        x <- x + abs(min(x))
      }
      
      x <- x/sum(x)
      x
    })
    scal <- t(scal)
    
    # alpha via cut
    maxes <- matrixStats::rowMaxs(scal)
    rs <- cbind(rs[,1:2], scal)
    rs$alpha <- ifelse(maxes >= alpha_cut, 1,
                       ifelse(maxes < alpha_cut_low, 0,
                              (maxes - alpha_cut_low)/(alpha_cut - alpha_cut_low)))
  }
  
  else{
    rs <- as.data.frame(raster::rasterToPoints(TRB))
  }
  
  # decrease alpha when far from points
  pois <- sf::st_as_sf(as.data.frame(raster::rasterToPoints(TRB)), coords = c("x", "y"))
  sf::st_crs(pois) <- sf::st_crs(coords)
  
  dists <- nngeo::st_nn(pois, y = coords, maxdist = buffer_dist, returnDist = TRUE, progress = TRUE)
  nn <- unlist(lapply(dists$nn, function(x) length(x) != 0))
  nn <- as.numeric(nn)
  nn_d <- unlist(lapply(dists$dist, function(x) ifelse(length(x) == 0, NA, x)))
  omin <- min(nn_d, na.rm = TRUE)
  omax <- max(nn_d, na.rm = TRUE)
  nn_d <- 0 + (nn_d - omin) * ((dist_max_penalty - 0) / (omax - omin))
  nn_d[is.na(nn_d)] <- dist_max_penalty
  
  rs$pointID <- 1:nrow(rs)
  rs$dist_alpha <- nn_d
  
  
  rs$alpha_distpen <- rs$alpha * (1-rs$dist_alpha)
  rs$alpha_distpen_scale <- rs$alpha_distpen*alpha_scale
  
  # figure out colors -- blend via "alpha"-ing each then mix
  mixcolors <- rs[,c(2 + (1:(raster::nlayers(TRB))))]
  # mixcolors <- 1 - (pure_color_cut - mixcolors)
  # mixcolors[mixcolors > 1] <- 1
  # mixcolors <- mixcolors/rowSums(mixcolors)
  if(is.function(palette)){
    base_colors <- palette(raster::nlayers(TRB))
  }
  else{
    base_colors <- palette
  }
  if(length(base_colors) != raster::nlayers(TRB)){
    stop("Please supply a color for each ancestry cluster.\n")
  }
  mixcolors <- lapply(seq_along(base_colors), function(i){
    return(scales::alpha(base_colors[i], mixcolors[,i]))
  })
  mixcolors <- as.data.frame(mixcolors)
  
  # apply the pure color to anything above the pure_color_cut
  rowmaxes <- matrixStats::rowMaxs(as.matrix(rs[,c(raster::labels(TRB))]))
  pure_colors <- which(rowmaxes >= pure_color_cut)
  pure_color_choice <- max.col(as.matrix(rs[pure_colors,c(raster::labels(TRB))]))
  rs$color <- ""
  rs$color[pure_colors] <- base_colors[pure_color_choice]
  
  # get the final colors for each pixel
  rs$color[-pure_colors] <- apply(mixcolors[-pure_colors,], 1, function(x){
    return(colorjam::blend_colors(unlist(x)))
  })

  return(list(rs = rs, base_colors = base_colors))
}

qprob_rando_raster_interp <- function(TRB, alpha_cut = .8,
                               coords,
                               palette = khroma::color("batlow"),
                               alpha_scale = 2,
                               buffer_dist = 750000,
                               dist_max_penalty = .75,
                               alpha_cut_low = .3,
                               scale_ancestry = TRUE) {

  if(scale_ancestry){
    # fix negative values
    mins <- raster::cellStats(TRB, min)
    if(min(mins) < 0){
      scal <- TRB + abs(min(mins))
    }
    else{
      scal <- TRB
    }
    
    # rescale each cell such that the ancestry values sum to 1
    scal <- scal/sum(scal)
    
    # alphas for each layer
    # scaled by q, with values above alpha_cut <- 1 and below alpha_cut <- 0
    alphas <- scal
    alphas[alphas > alpha_cut] <- alpha_cut
    alphas[alphas < alpha_cut_low] <- alpha_cut_low
    gmin <- min(raster::cellStats(alphas, min))
    gmax <- max(raster::cellStats(alphas, max))
    alphas <- (alphas - gmin) * ((1 - 0) / (gmax - gmin))
    
    names(scal) <- names(TRB)
    names(alphas) <- paste0("alpha_", 1:length(names(TRB)))
    rs <- as.data.frame(raster::rasterToPoints(raster::stack(scal, alphas)))
  }
  
  else{
    rs <- as.data.frame(raster::rasterToPoints(TRB))
  }
  
  
  # decrease alpha when far from points
  pois <- sf::st_as_sf(as.data.frame(raster::rasterToPoints(TRB)), coords = c("x", "y"))
  sf::st_crs(pois) <- sf::st_crs(coords)
    
  dists <- nngeo::st_nn(pois, y = coords, maxdist = buffer_dist, returnDist = TRUE, progress = TRUE)
  nn <- unlist(lapply(dists$nn, function(x) length(x) != 0))
  nn <- as.numeric(nn)
  nn_d <- unlist(lapply(dists$dist, function(x) ifelse(length(x) == 0, NA, x)))
  omin <- min(nn_d, na.rm = TRUE)
  omax <- max(nn_d, na.rm = TRUE)
  nn_d <- 0 + (nn_d - omin) * ((dist_max_penalty - 0) / (omax - omin))
  nn_d[is.na(nn_d)] <- dist_max_penalty
  
  rs$pointID <- 1:nrow(rs)
  rs$dist_alpha <- nn_d
  rsm <- reshape2::melt(rs[,c("x", "y", "pointID", names(TRB))], id.vars = c("x", "y", "pointID"))
  
  if(scale_ancestry){
    rsma <- reshape2::melt(rs[,c("x", "y", "pointID", names(alphas))], id.vars = c("x", "y", "pointID"))
    rsm <- cbind(rsm, alpha = rsma$value)
  }
  else{
    rsm$alpha <- 1
  }
  
  
  rsm$nna <- rs$dist_alpha[match(rsm$pointID, rs$pointID)]
  rsm$alpha_distpen <- rsm$alpha * (1-rsm$nna)
  rsm$alpha_distpen_scale <- rsm$alpha_distpen*alpha_scale
  
  return(rsm)
}

#' Spatially group points.
#' 
#' Uses buffers around points to group them spatially via any overlaps in
#' buffers. Optionally can also average variables within those buffers while 
#' grouping points.
#' 
#' @param x points to group, as a data.frame or sf obj.
#' @param dist numeric, default 100000. Size of buffers for grouping, see
#'   \code{\link[sf]{st_buffer}}.
#' @param by character, default NULL. If a character matching a column name
#'   in \code{x}, points will only be grouped within levels of that column.
#' @param crs \code{\link[sf]{st_crs}} for \code{x}.
#' @param coords character, default \code{c("Long", "Lat")}. Name of longitude
#'   and latitude columns in \code{x}.
#' @param vars_to_average character, default NULL. Optional variables to average
#'   within each spatial group, matching column names in \code{x}.
group_points <- function(x, dist = 100000, by = NULL, 
                         crs, coords = c("Long", "Lat"), 
                         vars_to_average = NULL,
                         dist_is_degrees = FALSE){
  x <- as.data.table(x)
  NAs <- which(rowSums(is.na(x[,..coords])) > 0)
  if(length(NAs) > 0){
    NA.x <- x[NAs,]
    x <- x[-NAs,]
  }
  x.sp <- sf::st_as_sf(x, coords = coords)
  sf::st_crs(x.sp) <- sf::st_crs(crs)
  
  old_use_s2 <- sf::sf_use_s2()
  if(dist_is_degrees){
    sf::sf_use_s2(FALSE)
  }
  else{
    sf::sf_use_s2(TRUE)
  }
  radii <- sf::st_buffer(x.sp, dist = dist) |> sf::st_as_sf()
  sf::sf_use_s2(old_use_s2)
  
  radii$group <- st_intersects(radii, sparse = FALSE) |>
    igraph::graph.adjacency() |>
    igraph::components() |>
    getElement('membership') |>
    as.character()
  
  x.sp$group <- radii$group
  x.sp <- as.data.table(x.sp)
  if(!is.null(by)){
    x.sp[,group := snpR:::.paste.by.facet(x.sp, c("group", by))]
  }
  x.sp[,n :=.N, by = group]
  if(!is.null(vars_to_average)){
    ncn <- paste0("mean_", vars_to_average)
    x.sp[,c(ncn) := lapply(.SD, mean), by = group, .SDcols = vars_to_average]
  }
  data.table::set(x.sp, j = coords, value = x[,..coords])
  tcoords <- sf::st_as_sf(x.sp[,..coords], coords = coords)
  st_crs(tcoords) <- st_crs(crs)
  
  ugrp <- unique(x.sp$group)
  for(i in 1:length(ugrp)){
    icoords <- sf::as_Spatial(tcoords[which(x.sp$group == ugrp[i]),])
    if(nrow(icoords@coords) > 1){
      tmean <- geosphere::geomean(icoords)
      set(x.sp, i = which(x.sp$group == ugrp[i]), j = coords, 
          value = as.data.table(tmean[rep(1,sum(x.sp$group == ugrp[i])),]))
    }
  }
  
  simplified <- x.sp[-which(duplicated(x.sp$group)),]
  
  if(length(NAs) > 0){
    x.sp <- rbindlist(list(x.sp, NA.x), fill = TRUE)
  }
  
  return(list(full = x.sp, simplified = simplified))
}



### Function to assess niche innerness and outerness based on  distance in two-dimensions ecological space
### Written by Blaise Petitpierre, 15.11.2015 / update 22.03.2018 by Olivier Broennimann
### Requires the packages rgeos and sp 
### foc.pop = SpatialPoints object of the population of interest in the environmental space
### niche = SpatialPolygon object used to delimit the margin of the niche in the environmental space
NMI <- function(foc.pop, niche){

  margin <- as(niche, 'SpatialLines') #niche margin
  niche.regpoints <- sp::spsample(niche, n = 100000, "regular") #regular points within the niche
  max.inner <- max(sf::st_distance(sf::st_as_sf(niche.regpoints), sf::st_as_sf(margin), byid = T)) # max distance to margin
  
  inout <- sp::over(foc.pop, niche) # belonging to the niche
  NMI.abs <- sf::st_distance(sf::st_as_sf(foc.pop), sf::st_as_sf(margin), byid = T)
  if(any(is.na(inout))){
    NMI.abs[which(is.na(inout))] <- -NMI.abs[which(is.na(inout))]
  }
  NMI <- NMI.abs/max.inner
  
  # # plotting--for validation
  # test <- sf::st_as_sf(foc.pop)
  # test2 <- sf::st_as_sf(margin)
  # test$NMI <- NMI
  # ggplot(test) + geom_sf(aes(color = NMI)) + 
  #   geom_sf(data = test2, fill = NA, color = "red") + 
  #   khroma::scale_color_broc(midpoint = 0)
  return(list(NMI = NMI, NMI.abs = NMI.abs))
}
mve <- function(x, m.cov = robustbase::covMcd(x), thresh=0.95, robust=FALSE) {
  ellips <- function(loc, cov) {
    dist <- sqrt(qchisq(thresh, 2)) 
    A <- solve(cov)
    eA <- eigen(A)
    ev <- eA$values
    lambda1 <- max(ev)
    lambda2 <- min(ev)
    eigvect <- eA$vectors[, order(ev)[2]]
    z <- seq(0, 2 * pi, by = 0.01)
    z1 <- dist/sqrt(lambda1) * cos(z)
    z2 <- dist/sqrt(lambda2) * sin(z)
    alfa <- atan(eigvect[2]/eigvect[1])
    r <- matrix(c(cos(alfa), -sin(alfa), sin(alfa), cos(alfa)), 
                ncol = 2)
    t(loc + t(cbind(z1, z2) %*% r))
  }
  
  if (is.data.frame(x)) 
    x <- data.matrix(x)
  if (!is.matrix(x) || !is.numeric(x)) 
    stop("x is not a numeric dataframe or matrix.")
  n <- dim(x)[1]
  p <- dim(x)[2]
  if (p != 2) 
    stop("Dimension {= ncol(x)} must be 2!")
  if (!is.numeric(m.cov$center) || !is.numeric(m.cov$cov)) 
    stop("argument 'm.cov' must have numeric components 'center' and 'cov'")
  x.loc <- m.cov$center
  x.cov <- n/(n - 1) * m.cov$cov
  xM <- colMeans(x)
  z1 <- ellips(loc = xM, cov = n/(n - 1) * cov.wt(x)$cov)
  z2 <- ellips(loc = x.loc, cov = x.cov)
  if(robust) out <- z2 else out <- z1
  out.poly <- sp::SpatialPolygons(list(sp::Polygons(list(sp::Polygon(out)), ID=1))) 
  return(out.poly)
}


#' @param env_scaling_info nested named list. First level is each env name, second is "mean" and "sd" containing the mean
#'   and sd of each env, as went into the RDA. If NULL, no scaling is assumed to have been used for the rda.
plot_offset <- function(rda, K, range_points, files_t0, files_t1 = NULL, env_scaling_info = NULL, background,
                        NMI_grain = 10,
                        NMI_envelope = "kdm",
                        NMI_level = 99,
                        NMI_sampled_envs = NULL,
                        sampling_points = NULL,
                        dist_max_penalty = .5,
                        buffer_dist = 5e5,
                        dist_penalty_ratio = 1,
                        alpha_min = 0.2){
  # see https://github.com/Capblancq/RDA-landscape-genomics/blob/main/src/genomic_offset.R

  # subfunc
  do_pred <- function(rp, K, rda, weights){
    # pred for each RDA axis
    for(i in 1:K){
      rp[,paste0("RDA", i)] <-
        as.matrix(as.data.frame(rp)[,names(rda$CCA$biplot[,i])]) %*% rda$CCA$biplot[,i]
    }
    
    # weighted RDA values (should de-emphasize un-important contributors to spatial genetic variation)
    rp_weightedRDA <- t(t(as.matrix(as.data.frame(rp)[,paste0("RDA", 1:K)]))*weights) # multiply columns by weights
    
    
    rp_weightedRDA <- as.data.table(rp_weightedRDA)
    
    rp_weightedRDA[,weighted_RDA := rowSums(.SD), .SDcols = c(paste0("RDA", 1:K))]
    
    rp_weightedRDA[, c("x", "y") := as.data.frame(st_coordinates(rp))]
    print(head(rp_weightedRDA))
    
    
    # plot weighted value
    RDA_plot <- ggplot(rp_weightedRDA) + 
      geom_sf(data = background) +
      geom_tile(mapping = aes(fill = weighted_RDA, x = x, y = y)) +
      khroma::scale_fill_nightfall() +
      theme_bw()
    
    return(list(plot = RDA_plot, range_points = rp))
  }
  
  filesets <- list(files_t0, files_t1)
  
  rp_out <- vector("list", length(filesets))
  
  for(j in 1:length(filesets)){
    rp_out[[j]] <- range_points
    
    # env for each point
    for(i in 1:length(files)){
      # read in the correct raster
      tfile <- filesets[[j]][i]
      cat(tfile, "\n")
      ras <- raster::raster(tfile)
      rp_out[[j]] <- sf::st_transform(rp_out[[j]], raster::crs(ras))
      
      ext <- raster::extract(ras, as(rp_out[[j]], "Spatial"))
      rp_out[[j]][,names(filesets[[j]])[i]] <- ext
    }
  }

  # rescale if requested
  if(!is.null(env_scaling_info)){
    means <- purrr::map(env_scaling_info[names(files_t0)], "mean")
    sds <- purrr::map(env_scaling_info[names(files_t0)], "sd")
    
    p1 <- t(as.matrix(as.data.frame(rp_out[[1]])[,names(means)]))
    p1 <- (p1 - unlist(means))/unlist(sds)
    p1 <- t(p1)
    rp_out[[1]][,names(means)] <- p1
    
    
    if(length(rp_out) > 1){
      p2 <- t(as.matrix(as.data.frame(rp_out[[2]])[,names(means)]))
      p2 <- (p2 - unlist(means))/unlist(sds)
      p2 <- t(p2)
      rp_out[[2]][,names(means)] <- p2
    }
  }
  
  # strip NAs
  NA_entries <- lapply(rp_out, function(x) which(rowSums(is.na(as.matrix(x))) > 0))
  NA_entries_u <- Reduce(union, NA_entries)
  rp_out <- lapply(rp_out, function(x) x[-NA_entries_u,])
  
  # get predicted values
  rp_out <- lapply(rp_out, function(x) st_transform(x, st_crs(background)))
  weights <- (rda$CCA$eig/sum(rda$CCA$eig))[1:K]
  rp_out <- lapply(rp_out, do_pred, K = K, rda = rda, weights)
  
  # penalize niche margins
  if(any(!is.null(c(NMI_envelope, NMI_grain, NMI_level, NMI_sampled_envs)))){
    
    # see https://github.com/mgdesaix/bcrf-climate/blob/main/08_NicheMarginIndex/r-scripts/run-nmi-sites.Rmd

    
    # defaults, reset here if any are null but others aren't
    if(is.null(NMI_envelope)) NMI_envelope <- "kdm"
    if(is.null(NMI_grain)) NMI_grain <- 10
    if(is.null(NMI_level)) NMI_level <- 99
    if(is.null(NMI_sampled_envs)){stop("Must provide environmental information for the sampled data if conducting NMI.\n")}
    
    # set up kernal, nmi for sampled data
    # pca of t0 env
    env_pca <- ade4::dudi.pca(as.data.frame(NMI_sampled_envs)[,names(files_t0)], nf = 2, scannf = FALSE)
    scores <- na.omit(ade4::suprow(env_pca, as.data.frame(NMI_sampled_envs)[,names(files_t0)])$li)
    
    # kernal density
    fhat <- ks::kde(scores, compute.cont = TRUE)
    c99 <- grDevices::contourLines(fhat$eval.points[[1]],
                                   fhat$eval.points[[2]],
                                   fhat$estimate,
                                   level = fhat$cont[NMI_level])
    l99 <- list()        
    for(k in 1:length(c99)){
      l99[[k]] <- sp::Polygons(list(sp::Polygon(c99[[k]][-1])), ID = k)
    }
    sp.pol.kde <- sp::SpatialPolygons(l99)
    sp.pol.kde <- raster::aggregate(sp.pol.kde)
    
    sp.pol.mve <- mve(scores, thresh = NMI_level/100, robust = FALSE)
    
    nmi_res <- lapply(rp_out, function(x){
      intros.scores <- ade4::suprow(env_pca, as.data.frame(x$range_points)[,names(files_t0)])$li
      # NArows <- is.na(intros.scores$Axis1) # should be any NAs after the filtering above
      # intros.scores <- intros.scores[!NArows,]
      sp::coordinates(intros.scores) <- cbind(intros.scores$Axis1 , intros.scores$Axis2)
      return(NMI(foc.pop = intros.scores, niche = sp.pol.kde)$NMI)
    })
    
    for(i in 1:length(rp_out)){
      rp_out[[i]]$range_points$NMI <- nmi_res[[i]]
      rp_out[[i]]$plot$data$NMI <- nmi_res[[i]]
      
      if(is.null(sampling_points)){
        rp_out[[i]]$plot <- ggplot(rp_out[[i]]$plot$data) + 
          geom_sf(data = background) +
          geom_tile(mapping = aes(fill = weighted_RDA, x = x, y = y, alpha = NMI)) +
          scale_alpha_continuous(range = c(alpha_min, 1)) +
          khroma::scale_fill_vanimo() +
          theme_bw()
      }
    }
  }
  
  # penalize distance
  if(!is.null(sampling_points)){
    dists <- nngeo::st_nn(rp_out[[1]]$range_points, y = sampling_points, maxdist = buffer_dist, 
                          returnDist = TRUE, progress = TRUE)
    nn <- unlist(lapply(dists$nn, function(x) length(x) != 0))
    nn <- as.numeric(nn)
    nn_d <- unlist(lapply(dists$dist, function(x) ifelse(length(x) == 0, NA, x)))
    omin <- min(nn_d, na.rm = TRUE)
    omax <- max(nn_d, na.rm = TRUE)
    nn_d <- 0 + (nn_d - omin) * ((dist_max_penalty - 0) / (omax - omin))
    nn_d[is.na(nn_d)] <- dist_max_penalty
    
    for(i in 1:length(rp_out)){
      rp_out[[i]]$range_points$dist_nearest_sample <- nn_d
      rp_out[[i]]$plot$data$dist_nearest_sample <- nn_d
      
      
      if(exists("nmi_res")){
        scaled_alpha <- scale(rp_out[[i]]$plot$data[,c("NMI", "dist_nearest_sample")])
        scaled_alpha[,"dist_nearest_sample"] <- scaled_alpha[,"dist_nearest_sample"]*dist_penalty_ratio*-1
        scaled_alpha <- rowSums(scaled_alpha)
        rp_out[[i]]$plot$data$sum_scaled_confidence_pentalty <- scaled_alpha
        rp_out[[i]]$plot <- ggplot(rp_out[[i]]$plot$data) + 
          geom_sf(data = background) +
          geom_tile(mapping = aes(fill = weighted_RDA, x = x, y = y, alpha = sum_scaled_confidence_pentalty)) +
          scale_alpha_continuous(range = c(alpha_min, 1)) +
          khroma::scale_fill_vanimo() +
          guides(alpha = guide_legend(title = "Total Scaled Confidence Penalty")) +
          theme_bw()
      }
      else{
        rp_out[[i]]$plot <- ggplot(rp_out[[i]]$plot$data) + 
          geom_sf(data = background) +
          geom_tile(mapping = aes(fill = weighted_RDA, x = x, y = y, alpha = dist_nearest_sample)) +
          scale_alpha_continuous(range = c(1, alpha_min)) +
          khroma::scale_fill_vanimo() +
          guides(alpha = guide_legend(title = "Distance to Nearest Sample")) +
          theme_bw()
        
      }
    }
  }
  
  # done if only 1
  if(length(rp_out) == 1){
    return(c(rp_out[[1]], weights = weights))
  }

  # otherwise get offset and plot
  target_cols <- paste0("RDA", 1:K)
  
  vals1 <- as.matrix(as.data.frame(rp_out[[1]]$range_points)[,target_cols])
  vals2 <- as.matrix(as.data.frame(rp_out[[2]]$range_points)[,target_cols])
  
  overall_offset <- as.data.table(cbind(st_coordinates(rp_out[[1]]$range_points),
                                        abs(vals1 - vals2)))
  vals1 <- t(t(vals1)*weights)
  vals2 <- t(t(vals2)*weights)
  overall_offset[,weighted_overall := unlist(lapply(1:nrow(vals1), function(i) dist(rbind(vals1[i,], vals2[i,]), method = "euclidean")))]
  colnames(overall_offset)[match(c("X", "Y"), colnames(overall_offset))] <- c("x", "y")
  
  overall_offset_plot <- ggplot(overall_offset) + 
    geom_sf(data = background) +
    khroma::scale_fill_batlow() +
    theme_bw()
  
  if(exists("nmi_res")){
    if(!is.null(sampling_points)){
      overall_offset_plot <- overall_offset_plot + 
        geom_tile(mapping = aes(fill = weighted_overall, 
                                x = x, 
                                y = y,
                                alpha = rp_out[[2]]$plot$data$sum_scaled_confidence_pentalty)) +
        scale_alpha_continuous(range = c(alpha_min, 1)) +
        guides(alpha = guide_legend(title = "Total Scaled Confidence Penalty"),
               fill = guide_legend(title = "Offset"))
    }
    else{
      overall_offset_plot <- overall_offset_plot + 
        geom_tile(mapping = aes(fill = weighted_overall, 
                                x = x, 
                                y = y,
                                alpha = rp_out[[2]]$range_points$NMI)) +
        scale_alpha_continuous(range = c(alpha_min, 1)) +
        guides(alpha = guide_legend(title = "NMI"),
               fill = guide_legend(title = "Offset"))
    }
  }
  else{
    if(!is.null(sampling_points)){
      overall_offset_plot <- overall_offset_plot + 
        geom_tile(mapping = aes(fill = weighted_overall, 
                                x = x, 
                                y = y,
                                alpha = rp_out[[2]]$plot$data$dist_nearest_sample)) +
        scale_alpha_continuous(range = c(1, alpha_min)) +
        guides(alpha = guide_legend(title = "Distance to Nearest Sample"),
               fill = guide_legend(title = "Offset"))
    }
    else{
      overall_offset_plot <- overall_offset_plot + 
        geom_tile(mapping = aes(fill = weighted_overall, 
                                x = x, 
                                y = y)) +
        guides(fill = guide_legend(title = "Offset"))
    }
  }
  
  
  return(list(plot = list(t0 = rp_out[[1]]$plot, t1 = rp_out[[2]]$plot, offset = overall_offset_plot),
              range_points = list(t0 = rp_out[[1]]$range_points, t1 = rp_out[[2]]$range_points),
              weights = weights))
}



#====================tess3r stuff=========
# pulled directly from https://raw.githubusercontent.com/eriqande/TESS3_encho_sen/2a0ce6c6f7afd46ecdc6d11dace153043cc0dc8d/R/erics-funcs.R
tess3Q_map_rasters_raw <- function(x, coord,
                                   method = "map.max",
                                   resolution = c(300,300), window = NULL,
                                   background = TRUE, map.polygon = NULL,
                                   raster.filename = NULL,
                                   interpolation.model = FieldsKrigModel(10),
                                   col.palette = CreatePalette(), ...) {
  
  tess3r:::CheckPlotParam(x, coord,
                          method,
                          resolution, window,
                          background, map.polygon,
                          raster.filename,
                          interpolation.model,
                          col.palette)
  
  
  if (method == "piechart") {
    stop("In development.")
    # PlotPiechartAncestryCoef(x, coord, window, background, col, ...)
  } else {
    interpol.stack <- tess3r:::ComputeInterpolStack(x, coord,
                                                    interpolation.model, resolution, window,
                                                    background, map.polygon, raster.filename)
  }
  return(interpol.stack)
}


#=========misc=====
plot_roh <- function(roh, d, chr, facet, lab_as_other = NULL){
  roh <- as.data.table(roh)
  snp_meta <- as.data.table(snp.meta(d))
  
  inds <- unique(sample.meta(d)$.sample.id)
  
  
  pd <- vector("list", length(inds))
  chrs <- unique(snp.meta(d)[,chr])
  chr_min <- tapply(snp.meta(d)$position, snp.meta(d)[,chr], min)
  chr_max <- tapply(snp.meta(d)$position, snp.meta(d)[,chr], max)
  
  
  
  if(!is.null(lab_as_other)){
    chrs <- c(sort(chrs[-which(chrs %in% lab_as_other)]), chrs[which(chrs %in% lab_as_other)])
  }
  chr_min <- chr_min[match(names(chr_min), chrs)]
  chr_max <- chr_max[match(names(chr_max), chrs)]
  
  
  null_df <- data.table(chr = chrs, xmin = as.numeric(chr_min[chrs]), 
                        xmax =as.numeric(chr_max[chrs]), roh = FALSE)
  
  for(i in 1:length(inds)){
    iroh <- roh[which(roh$.sample.id == inds[i]),]
    if(nrow(iroh) == 0){
      pd[[i]] <- cbind(ind = inds[i], null_df)
      next
    }
    
    pd[[i]] <- data.table(chr = iroh$snp.subfacet, xmin = iroh$start_position,
                          xmax = iroh$end_position, roh = TRUE)
    
    iroh <- dplyr::arrange(iroh, snp.subfacet, start_position, end_position)
    for(j in 1:length(chrs)){
      tiroh <- iroh[which(snp.subfacet == chrs[j]),]
      if(nrow(tiroh) == 0){
        pd[[i]] <- rbind(pd[[i]], null_df[chr == chrs[j],])
        next
      }
      
      # these define start end ends for NON rohs.
      ends <- c(tiroh$start_position - 1, chr_max[chrs[j]])
      starts <- c(chr_min[chrs[j]], tiroh$end_position + 1)
      
      # fix cases where the first ROH starts right at the beginning of the chr or the last ends at the end of the chr
      if(tiroh$start_position[1] == chr_min[chrs[j]]){
        ends <- ends[-1]
        starts <- starts[-1]
      }
      if(tiroh$end_position[nrow(tiroh)] == chr_max[chrs[j]]){
        ends <- ends[-length(ends)]
        starts <- starts[-length(starts)]
      }
      
      # add these non-roh windows
      if(length(ends) > 0){
        pd[[i]] <- rbind(pd[[i]], data.table(chr = chrs[j], xmin = starts,
                                             xmax = ends, roh = FALSE))
      }
    }
    pd[[i]] <- cbind(ind = inds[i], pd[[i]])
  }
  
  pd <- rbindlist(pd)
  
  # convert to manhattan style positions
  chr.centers <- (chr_max - chr_min)/2
  chr.info <- cumsum(chr_max - chr_min)
  cum.bp <- c(0, chr.info[-length(chr.info)])
  names(cum.bp) <- names(chr.info)
  cum.chr.centers <- cum.bp + chr.centers
  pd$start <- cum.bp[match(pd[, chr], names(cum.bp))]
  pd$cum_xmin <- pd$start + pd$xmin - chr_min[match(pd$chr, names(chr_min))]
  pd$cum_xmax <- pd$start + pd$xmax - chr_min[match(pd$chr, names(chr_min))]
  
  # add facet info
  pd$subfacet <- roh[match(pd$ind, roh$.sample.id),][[facet]]
  
  # add y info corresponding to individual
  pd[,yloc := as.integer(as.factor(paste0(as.integer(as.factor(subfacet)), 
                                          "__",
                                          as.integer(as.factor(ind)))))]
  
  # add alpha scaling for chrs to delineate
  chr_alph <- rep(c(1, .75), length(chrs))
  names(chr_alph) <- names(cum.chr.centers)
  pd[,alph := chr_alph[match(chr, names(chr_alph))]]
  
  # adjust the labeling for scaffolds to other if requ
  chr_labels <- cum.chr.centers
  if(!is.null(lab_as_other)){
    chr_labels <- c(chr_labels[-which(names(chr_labels) %in% lab_as_other)],
                    other = 
                      ((max(chr_labels[which(names(chr_labels) %in% lab_as_other)]) -
                          min(chr_labels[which(names(chr_labels) %in% lab_as_other)]))/2) + 
                      min(chr_labels[which(names(chr_labels) %in% lab_as_other)]))
  }
  
  
  # plot
  ybreaks <- tapply(pd$yloc, pd$subfacet, mean)
  p <- ggplot2::ggplot(pd, ggplot2::aes(xmin = cum_xmin, xmax = cum_xmax, ymin = yloc - 1, 
                                        ymax = yloc - 1 + ifelse(roh, 0, 1),
                                        fill = subfacet, alpha = alph,
                                        chr = chr)) +
    ggplot2::geom_rect() +
    ggplot2::scale_alpha_continuous(range = c(.75, 1)) +
    ggplot2::scale_y_continuous(expand = c(0,0), 
                                breaks = as.numeric(ybreaks), 
                                labels = names(ybreaks)) +
    ggplot2::scale_x_continuous(expand = c(0,0),
                                breaks = as.numeric(chr_labels),
                                labels = names(chr_labels)) +
    theme(axis.title = element_blank(),
          axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1),
          panel.background = element_blank(),
          panel.grid = element_blank()) +
    guides(alpha = "none") +
    khroma::scale_fill_batlow(discrete = TRUE)
  
  return(p)
  
}



# origen ConvertUnknownPEDData function, fixed (strings are no longer read as factors by default...). Also fixes a bug with all "T" ped columns.
ConvertUnknownPEDData_fix <- function (PlinkFileName, LocationFileName, PlinkUnknownFileName) 
{
  print("Note: This method assumes each geographical location in the location file has a unique character label in the first column.")
  print("It also assumes the longitude and latitude columns are labeled \"longitude\" and \"latitude\".")
  MAPFileName = paste(PlinkFileName, ".map", sep = "")
  MAPData = read.table(MAPFileName, header = FALSE, stringsAsFactors = TRUE)
  NumberSNPs = length(MAPData[[1]])
  print(c("NumberSNPs", NumberSNPs))
  LocationData = read.table(LocationFileName, header = TRUE, stringsAsFactors = TRUE)
  SampleSites = nlevels(LocationData[[1]])
  print(c("SampleSites", SampleSites))
  PEDFileName = paste(PlinkFileName, ".ped", sep = "")
  PEDData = read.table(PEDFileName, header = FALSE, stringsAsFactors = TRUE, tryLogical = FALSE)
  NumberIndividuals = length(PEDData[[1]])
  UnknownFileName = paste(PlinkUnknownFileName, ".ped", sep = "")
  UnknownRawData = read.table(UnknownFileName, header = FALSE, stringsAsFactors = TRUE)
  NumberUnknowns = length(UnknownRawData[[1]])
  DataArray = array(0, c(2, SampleSites, NumberSNPs))
  SampleCoordinates = array(0, c(SampleSites, 2))
  MembersList = levels(LocationData[[1]])
  UnknownData = array(0, c(NumberUnknowns, NumberSNPs))
  if (length(names(UnknownRawData)) != length(names(PEDData))) {
    stop(paste0("Different number of SNPs in ", PlinkFileName, 
                " and ", PlinkUnknownFileName))
  }
  SampleSitesLogical = array(FALSE, c(SampleSites, NumberIndividuals))
  for (i in 1:SampleSites) {
    SampleSitesLogical[i, ] = (as.numeric(LocationData[[1]]) == 
                                 i)
  }
  for (j in 1:NumberSNPs) {
    k = 2 * j - 1
    bothlevels = union(levels(PEDData[[6 + k]]), levels(PEDData[[7 + 
                                                                   k]]))
    PEDData[[6 + k]] = factor(PEDData[[6 + k]], levels = bothlevels)
    PEDData[[7 + k]] = factor(PEDData[[7 + k]], levels = bothlevels)
    counter = 1
    if (length(bothlevels) == 3) {
      if (bothlevels[1] == "0") {
        counter = 2
      }
      else {
        stop(paste0("3 alleles found at locus ", j))
      }
    }
    tempLogical61 = (as.numeric(PEDData[[6 + k]]) == counter)
    tempLogical62 = (as.numeric(PEDData[[6 + k]]) == (counter + 
                                                        1))
    tempLogical71 = (as.numeric(PEDData[[7 + k]]) == counter)
    tempLogical72 = (as.numeric(PEDData[[7 + k]]) == (counter + 
                                                        1))
    for (i in 1:SampleSites) {
      temp1 = sum(tempLogical61 * (SampleSitesLogical[i, 
      ]))
      temp2 = sum(tempLogical71 * (SampleSitesLogical[i, 
      ]))
      DataArray[1, i, j] = temp1 + temp2
      temp1 = sum(tempLogical62 * (SampleSitesLogical[i, 
      ]))
      temp2 = sum(tempLogical72 * (SampleSitesLogical[i, 
      ]))
      DataArray[2, i, j] = temp1 + temp2
    }
    temp1 = (UnknownRawData[[6 + k]] == bothlevels[counter])
    temp2 = (UnknownRawData[[7 + k]] == bothlevels[counter])
    UnknownData[, j] = temp1 + temp2
  }
  foundVector = array(1, SampleSites)
  temp = as.numeric(LocationData[[1]])[1]
  SampleCoordinates[temp, 1] = LocationData$longitude[1]
  SampleCoordinates[temp, 2] = LocationData$latitude[1]
  foundVector[temp] = 0
  for (i in 2:NumberIndividuals) {
    if (sum(foundVector) > 0) {
      temp = as.numeric(LocationData[[1]])[i]
      if (foundVector[temp]) {
        SampleCoordinates[temp, 1] = LocationData$longitude[i]
        SampleCoordinates[temp, 2] = LocationData$latitude[i]
        foundVector[temp] = 0
      }
    }
  }
  ResultsRaw = list(DataArray = DataArray, UnknownData = UnknownData, 
                    SampleCoordinates = SampleCoordinates, Membership = as.numeric(LocationData[[1]]), 
                    MembersList = MembersList, SampleSites = SampleSites, 
                    NumberSNPs = NumberSNPs, NumberIndividuals = NumberIndividuals, 
                    NumberUnknowns = NumberUnknowns, PEDFileName = PEDFileName, 
                    MAPFileName = MAPFileName, LocationFileName = LocationFileName)
  return(ResultsRaw)
}



FitOriGenModelFindUnknowns_check <- function (DataArray, SampleCoordinates, UnknownData, MaxGridLength = 20, 
          RhoParameter = 10) 
{
  if (!OriGen:::.is.wholenumber(MaxGridLength)) {
    stop("MaxGridLength must be an integer")
  }
  if (MaxGridLength <= 1) {
    stop("MaxGridLength must be greater than 1")
  }
  if (RhoParameter <= 0) {
    stop("RhoParameter must be greater than 0")
  }
  if (length(SampleCoordinates[1, ]) != 2) {
    stop("SampleCoordinates should give the Long/Lat coordinates of the grouped data so it should only contain 2 columns")
  }
  NumberSNPs = length(DataArray[1, 1, ])
  SampleSites = length(DataArray[1, , 1])
  GridLength = array(0, 2)
  GridCoordinates = array(0, dim = c(2, MaxGridLength))
  GridAndCoordResults = .Fortran("UPDATE_GRID_COORD_SQUARE2", 
                                 GridCoordinates = as.double(GridCoordinates), SampleCoordinates = as.double(SampleCoordinates), 
                                 GridLength = as.integer(GridLength), MaxGridLength = as.integer(MaxGridLength), 
                                 SampleSites = as.integer(SampleSites), PACKAGE = "OriGen")
  GridLength = GridAndCoordResults$GridLength
  GridCoordinates = GridAndCoordResults$GridCoordinates
  NumberUnknowns = length(UnknownData[, 1])
  UnknownGrids = array(0, dim = c(GridLength[1], GridLength[2], 
                                  NumberUnknowns))
  ResultsRaw = .Fortran("FITORIGENMODELFINDUNKNOWNS", UnknownGrids = as.double(UnknownGrids), 
                        DataArray = as.integer(DataArray), NumberSNPs = as.integer(NumberSNPs), 
                        GridLength = as.integer(GridLength), RhoParameter = as.double(RhoParameter), 
                        SampleSites = as.integer(SampleSites), MaxGridLength = as.integer(MaxGridLength), 
                        SampleCoordinates = as.double(SampleCoordinates), NumberUnknowns = as.integer(NumberUnknowns), 
                        UnknownData = as.integer(UnknownData), GridCoordinates = as.double(GridCoordinates), 
                        PACKAGE = "OriGen")
  ResultsRaw$UnknownGrids = array(ResultsRaw$UnknownGrids, 
                                  c(GridLength[1], GridLength[2], NumberUnknowns))
  ResultsRaw$DataArray = array(ResultsRaw$DataArray, c(2, 
                                                       SampleSites, NumberSNPs))
  ResultsRaw$SampleCoordinates = array(ResultsRaw$SampleCoordinates, 
                                       c(SampleSites, 2))
  ResultsRaw$GridCoordinates = array(ResultsRaw$GridCoordinates, 
                                     c(2, MaxGridLength))
  ResultsRaw$UnknownData = array(ResultsRaw$UnknownData, c(NumberUnknowns, 
                                                           NumberSNPs))
  return(ResultsRaw)
}
