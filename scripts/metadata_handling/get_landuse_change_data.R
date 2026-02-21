library(ncdf4)

nc <- nc_open("https://www.ncei.noaa.gov/thredds/dodsC/ncFC/sat/landcover-HYDEAREAVEG-fc/Historical_Land-Cover_Change_and_Land-Use_Conversions_Global_Dataset:_HYDE_AREAVEG_Feature_Collection_best.ncd")
names(nc$var)
nc$dim$time$units

start_time = "1940-01-01" # year dash month dash day
epoch_start_time <- as.numeric(as.POSIXct(start_time, format="%Y-%m-%d", origin="1770-07-02")) # %Y-%m-%d is telling the computer the format of our datestring is year dash month dash day
epoch_start_time <- epoch_start_time/3600

as.POSIXct(nc$dim$time$vals*3600, origin="1770-07-02") # index 151 is the 1920 (12/31, so almost 1921)

start_unit <- 150
end_unit <- length(nc$dim$time$vals)
start_long_unit <- which.min(abs((180 + (180 - 125)) - nc$dim$longitude$vals)) # 125--currently in degrees east from 0 so a bit wierd to convert
end_long_unit <- which.min(abs((180 + (180 - 64)) - nc$dim$longitude$vals)) # 64
start_lat_unit <- which.min(abs((22) - nc$dim$latitude$vals)) # 22
end_lat_unit <- which.min(abs((54) - nc$dim$latitude$vals)) # 54

time_unit_range <- c(start_unit, end_unit)
long_unit_range <- c(start_long_unit, end_long_unit)
lat_unit_range <- c(start_lat_unit, end_lat_unit)
get_nc_part <- function(nc, time_unit_range, long_unit_range, lat_unit_range,
                        var){
  
  long_unit_range <- sort(long_unit_range)
  lat_unit_range <- sort(lat_unit_range)
  time_unit_range <- sort(time_unit_range)
  
  d <- ncvar_get(nc, start = c(long_unit_range[1], lat_unit_range[1], time_unit_range[1]), 
                 count = c(long_unit_range[2] - long_unit_range[1] + 1, 
                           lat_unit_range[2] - lat_unit_range[1] + 1, 
                           time_unit_range[2] - time_unit_range[1] + 1), varid = var)
  
  dl <- vector("list", dim(d)[3])
  
  for(i in 1:dim(d)[3]){
    dl[[i]] <- data.table::data.table(Long = long_unit_range[1]:long_unit_range[2],
                                      Lat = rep(lat_unit_range[1]:lat_unit_range[2], each = dim(d)[1]),
                                      Time = (time_unit_range[1]:time_unit_range[2])[i],
                                      value = as.numeric(d[,,i]))
    
  }
  dl <- data.table::rbindlist(dl)
  dl[, Long := nc$dim$longitude$vals[dl$Long]]
  dl[, Lat := nc$dim$latitude$vals[dl$Lat]]
  dl[, Time := nc$dim$time$vals[dl$Time]]
  colnames(dl)[ncol(dl)] <- var
  return(dl)
}


background <- rnaturalearth::ne_states(country = c("United States of America", "Canada", "Mexico"), returnclass = 'sf')

sf_list <- lapply(names(nc$var)[-c(1:8)], function(var){
  d <- get_nc_part(nc, time_unit_range, long_unit_range, lat_unit_range, var)
  d$Long <- -180 + (d$Long - 180)
  d$Time <- as.POSIXct(d$Time*3600, origin="1770-07-02")
  d$Year <- lubridate::year(d$Time)
  d <- sf::st_as_sf(d, coords = c("Long", "Lat"))
  sf::st_crs(d) <- sf::st_crs(background)
  return(d)
})

final_sf <- sf_list[[1]]
for(i in 2:length(sf_list)){
  newcol <- as.data.frame(sf_list[[i]])[,2, drop = FALSE]
  final_sf <- cbind(final_sf, newcol)
}

sf::st_write(final_sf, "data/environmental_rasters/land_use/landcover-HYDEAREAVEG-fc_land_use_change.shp")

# Vocabulary [CF-1.0] (will be abbrivated in the saved shapefile...)
#   
#   BorDNF = Boreal Deciduous Needleleaf Forest =
#   BorENF = Boreal Evergreen Needleleaf Forest =
#   C3crop = Cropland following C3 photosynthetic pathway =
#   C3grass = Grasslands/Steppe following C3 photosynthetic pathway =
#   C3past = Pastureland following C3 photosynthetic pathway =
#   C4crop = Cropland following C4 photosynthetic pathway =
#   C4grass = Grasslands/Steppe following C4 photosynthetic pathway =
#   C4past = Pastureland following C4 photosynthetic pathway =
#   Denseshrub = Dense Shrublands =
#   Desert = Desert =
#   Dominant_type = Dominant land cover type within each land grid cells =
#   Grid_area (m2) = Area of Land Grid cells = grid_area
#   Mask = Land/Ocean Spatial Mask = land binary mask
#   Openshrub = Open Shrublands =
#   PdRI = Polar Desert/Rock/Ice =
#   Regionmask = The region each land grid point belongs to = region
#   Savanna = Savanna =
#   SecBorDNF = Secondary Boreal Deciduous Needleleaf Forest =
#   SecBorENF = Secondary Boreal Evergreen Needleleaf Forest =
#   SecTmpDBF = Secondary Temperate Deciduous Broadleaf Forest =
#   SecTmpEBF = Secondary Temperate Evergreen Broadleaf Forest =
#   SecTmpENF = Secondary Temperate Evergreen Needleleaf Forest =
#   SecTrpDBF = Secondary Tropical Deciduous Broadleaf Forest =
#   SecTrpEBF = Secondary Tropical Evergreen Broadleaf Forest =
#   TmpDBF = Temperate Deciduous Broadleaf Forest =
#   TmpEBF = Temperate Evergreen Broadleaf Forest =
#   TmpENF = Temperate Evergreen Needleleaf Forest =
#   TrpDBF = Tropical Deciduous Broadleaf Forest =
#   TrpEBF = Tropical Evergreen Broadleaf Forest =
#   Tundra = Tundra =
#   Urban = Urbanland =
#   Water = Water/Rivers (over land grid cells) = 


  
