library(sf)
library(terra)
library(tidyverse)
sf_use_s2(FALSE)

#Read vessel density file
vessel_density <- readRDS("outputs/vessel_density.rds")
# Cannot read vessel density file directly
# Recreate it from the tifs
# So replace SpatRaster with stored TIFs (but aren't actually using these raster files, just using this to get our seasons and vessel types)
x <- (rast("outputs/ais/ais_Summer_Pleasure.tif"))
for(i in 1:nrow(vessel_density)){
  vessel_density$ais_raster[[i]] <- rast(paste0("outputs/ais/ais_", 
                                              vessel_density$season[i], "_", 
                                              vessel_density$ReclassifiedVesselType[i], 
                                              ".tif"))
}

# Intersects whale shape and vessel shapes
# Creates new Rating field for sum of ratings
lik_of_inter <- function(season, vessel_type) {
  vessel_path <- file.path("outputs/ais", str_glue("ais_{season}_{vessel_type}.shp"))
  whale_path <- file.path("outputs/whales", str_glue("whales_{season}.shp"))
  spd_path <- file.path("outputs/speed", str_glue ("speed_{season}_{vessel_type}.shp"))
  vessel <- st_read(vessel_path) %>% 
    rename(vessel_rating = Rating)
  whale <- st_read(whale_path) %>% 
    rename(whale_rating = Rating)
  speed <- st_read(spd_path) %>% 
    rename(speed_rating = Rating)
  list(vessel, whale, speed) %>% 
    reduce(st_intersection) %>% 
    st_collection_extract("POLYGON") %>% 
    mutate(
      rating_sum = as.numeric(vessel_rating) +
        as.numeric(whale_rating) +
        as.numeric(speed_rating), 
      Rating = case_when(
        rating_sum %in% 3:4 ~ 1,
        rating_sum %in% 5:6 ~ 2,
        rating_sum %in% 7:9 ~ 3, 
        TRUE ~ NA_real_
      )
    ) %>% 
    dplyr::select(Rating, rating_sum, everything(), 
                  -vessel_rating, -whale_rating, -speed_rating)
}

# naming and identifying file paths, running lik_of_inter on each combo 
season_vessel <- str_split(
  paste0(vessel_density$season, "_", vessel_density$ReclassifiedVesselType),
  "_"
)

whale_vessel_loi <- map(
  season_vessel,
  \(s_v) lik_of_inter(s_v[1], s_v[2])
)

# walk whale_vessel_loi and loi_paths functions for all files

loi_paths <- map_chr(
  season_vessel,
  \(s_v) file.path(
    "outputs/likelihood",
    str_glue("loi_{s_v[1]}_{s_v[2]}.shp")
  )
)

walk2(whale_vessel_loi, 
      loi_paths, 
      \(v, p) write_sf(v, p))
