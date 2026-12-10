
# import libraries ----------------

library(ggplot2)
library(dplyr)
library(sf)
library(readr)
library(cmocean) #colormaps

# set data directory ------------------
# Set directory to save plots
# directory <- '/Users/kpitz/Projects/CN19all/Figures/'
# data_directory = "/Users/kpitz/Projects/CN19all/Data/Filtered_Seq_Data/"

plot_directory <- './figures/Map/'
data_directory = "./data/filtered_seq_data/"

# import metadata -----------------------
# #metadata table
# print('metadata table')
# file = "CN19S_COI_meta_Filtered.csv"
# filepath = paste(data_directory, file, sep='')
# print(filepath)
# samp.c <- read_csv(filepath) %>% rename('SampleID' = 'sample_name')
# head(samp.c)

# #metadata table ALL CN19S
# print('metadata table')
# file = "/Users/kpitz/Projects/CN19F/ESP/CN19all_CTD_ESP_sequenced_metadata_050321_annotated.csv"
# #filepath = paste(data_directory, file, sep='')
# print(file)
# samp.c <- read_csv(file) #%>% rename('SampleID' = 'sample_name')
# head(samp.c)

file = "CN19S_12S_meta_Filtered.csv"
file_path = paste(data_directory, file, sep='')
samp.c <- read_csv(file_path)
head(samp.c)

# import location points ----------------

# MARS:

MARS_name = c('MARS')
MARS_pts = data.frame(
  lon = c(-122.186898),
  lat = c(36.712468),
  names = MARS_name
)

# make sf object
MARS_points_sf <- st_as_sf(MARS_pts, coords = c("lon", "lat"), crs = "EPSG:4326") # EPSG:4326 is WGS84 (lat/lon)

# eDNA sample locations:
# CTD-only:
CTD_samps <- samp.c %>%
  select(decimalLatitude, decimalLongitude,SAMPLING_platform) %>%
  filter(SAMPLING_platform=='WESTERN FLYER') %>%
  mutate(CTD = 'CTD')
CTD_lats <- CTD_samps %>% pull(decimalLatitude)
CTD_lons <- CTD_samps %>% pull(decimalLongitude)
CTD_labels <- CTD_samps %>% pull(CTD)

CTD_names = CTD_labels
CTD_pts = data.frame(
  lon = CTD_lons,
  lat = CTD_lats,
  names = CTD_labels
)

# make sf object
CTD_points_sf <- st_as_sf(CTD_pts, coords = c("lon", "lat"), crs = "EPSG:4326") # EPSG:4326 is WGS84 (lat/lon)

# ESP only:
ESP_samps <- samp.c %>%
  select(decimalLatitude, decimalLongitude,SAMPLING_platform) %>%
  filter(SAMPLING_platform %in% c('daphne', 'makai')) %>%
  mutate(ESP = 'ESP')
ESP_lats <- ESP_samps %>% pull(decimalLatitude)
ESP_lons <- ESP_samps %>% pull(decimalLongitude)
ESP_labels <- ESP_samps %>% pull(ESP)

ESP_names = ESP_labels
ESP_pts = data.frame(
  lon = ESP_lons,
  lat = ESP_lats,
  names = ESP_labels
)

# make sf object
ESP_points_sf <- st_as_sf(ESP_pts, coords = c("lon", "lat"), crs = "EPSG:4326") # EPSG:4326 is WGS84 (lat/lon)





# mbts stations
# C1	36.79666667	-121.8466667
# M1	36.735	-122.02
# mbts_station_names = c('C1', 'M1', 'MARS')
# mbts_pts = data.frame(
#   lon = c(-121.8466667,-122.02, -122.186898),
#   lat = c(36.79666667,36.735, 36.712468),
#   names = mbts_station_names
# )
# wave glider
# Center - 36.7948, -121.8726, radius 3 km

# "move the Power Buoy to 800m southeast of the wire walker at 80m depth"
# 80.86m 36.77469, -121.86455

# CN25 <- data.frame(
#   lon = c(-121.8644),
#   lat = c(36.782),
#   names = c('CN25_ESP')
# )

# new CN25 ESP:
# 101m at 36.78343 -121.86490

# station_names = c('echosounder', 'ADCP', 'hydrophone', 'powerbuoy', 'wirewalker','CN25_ESP')
# pts = data.frame(
#   lon = c(-121.875,-121.891, -121.8763, -121.86455, -121.8720,-121.8644),
#   lat = c(36.778,36.770, 36.7763,36.77469,36.7791,36.782),
#   names = station_names
# )

# new powerbuoy location 04/28/25
# 36.767219°
# -121.865870°

# new powerbuoy location 04/29/25
# 36.772°
# -121.863°

# deployed powerbuoy location 05/01/25
# 36.77233, -121.86467

# station_names = c('echosounder', 'ADCP', 'hydrophone', 'powerbuoy', 'wirewalker','Solar Buoy', 'Docking NW', 'Docking SW')
# pts = data.frame(
#   lon = c(-121.875,-121.891, -121.8763, -121.86467, -121.8720,-122.1161, -122.27, -121.9),
#   lat = c(36.778,36.770, 36.7763,36.77233,36.7791,36.9057, 37.02, 36.91),
#   names = station_names
# )
# 
# # make sf object
# points_sf <- st_as_sf(pts, coords = c("lon", "lat"), crs = "EPSG:4326") # EPSG:4326 is WGS84 (lat/lon)


# mbts stations
# C1	36.79666667	-121.8466667
# M1	36.735	-122.02
# mbts_station_names = c('C1', 'M1', 'MARS')
# mbts_pts = data.frame(
#   lon = c(-121.8466667,-122.02, -122.186898),
#   lat = c(36.79666667,36.735, 36.712468),
#   names = mbts_station_names
# )
# 
# # make sf object
# mbts_points_sf <- st_as_sf(mbts_pts, coords = c("lon", "lat"), crs = "EPSG:4326") # EPSG:4326 is WGS84 (lat/lon)

# CN20S, CN20F triangle
# decimalLatitude
# 36.8218
# decimalLongitude
# -121.8855
# 
# decimalLatitude
# 36.766
# decimalLongitude
# -121.8648

# tri_station_names = c('N', 'S')
# tri_pts = data.frame(
#   lon = c(-121.8855,-121.8648),
#   lat = c(36.8218,36.766),
#   names = tri_station_names
# )

# make sf object
# tri_points_sf <- st_as_sf(tri_pts, coords = c("lon", "lat"), crs = "EPSG:4326") # EPSG:4326 is WGS84 (lat/lon)

# # CTD station points (CN25)
# CTD_station_names = c('Tri_N', 'Tri_S', 'WGac_center', 'North_100m', 'soquel_MID', 'soquel_NW', 'soquel_SE', 'canyon2', 'canyon3')
# CTD_pts = data.frame(
#   lon = c(-121.8855,-121.8648, -121.8726, -121.8705, -121.97416, -121.98378, -121.96301, -121.92816, -121.97227),
#   lat = c(36.8218,36.766, 36.7948, 36.80691, 36.83127, 36.83388, 36.8255, 36.78633, 36.77244),
#   names = CTD_station_names
# )
# 
# # make sf object
# CTD_points_sf <- st_as_sf(CTD_pts, coords = c("lon", "lat"), crs = "EPSG:4326") # EPSG:4326 is WGS84 (lat/lon)
# 


# import bathymetry ----------------------

###  OR import better bathymetry data
#go to this link:
#https://sccoos.org/data/bathy/?region=monterey
#download lat/lon/depth zipped data file
#file location
file = '/Users/kpitz/Projects/Maps/monterey.xyz'
# csv has lat, lon, depth columns
bf = read_csv(file, col_names=c("x", "y", "z"))

# make sf object
bathy_sf <- st_as_sf(bf, coords = c("x", "y"), crs = "EPSG:4326") # EPSG:4326 is WGS84 (lat/lon)

# waveglider circle -------------------
# wg <- c(36.7948, -121.8726)
# center_lon <- wg[2]
# center_lat <- wg[1]
# center_point <- data.frame(lon = center_lon, lat = center_lat)
# center_sf <- st_as_sf(center_point, coords = c("lon", "lat"), crs = "EPSG:4326") # EPSG:4326 is WGS84 (lat/lon)
# #center_utm <- st_transform(center_sf, "+proj=utm +zone=18")
# radius_meters <- 3000 # Example radius in meters
# circle_sf <- st_buffer(center_sf, radius_meters)
# 
# # check circle works:
# ggplot(data = circle_sf) +
#   # geom_sf(fill = "lightblue", color = "black") +  # Fill and outline the circle
#   geom_sf(fill=NA,color = "black") +  # Fill and outline the circle
#   geom_sf(data = center_sf, shape = 21, size = 3, color = "red", fill = "red") +  # Add the center point
#   theme_bw() # Add theme to the plot
# 

# MARS circle ----------------------

# MARS_pts = data.frame(
#   lon = c(-122.186898),
#   lat = c(36.712468),
#   names = MARS_name
# )

wg <- c(36.712468, -122.186898)
center_lon <- wg[2]
center_lat <- wg[1]
center_point <- data.frame(lon = center_lon, lat = center_lat)
center_sf_mars <- st_as_sf(center_point, coords = c("lon", "lat"), crs = "EPSG:4326") # EPSG:4326 is WGS84 (lat/lon)
#center_utm <- st_transform(center_sf, "+proj=utm +zone=18")
radius_meters <- 2000 # Example radius in meters
circle_sf_mars <- st_buffer(center_sf_mars, radius_meters)

# check circle works:
ggplot(data = circle_sf_mars) +
  # geom_sf(fill = "lightblue", color = "black") +  # Fill and outline the circle
  geom_sf(fill=NA,color = "black") +  # Fill and outline the circle
  geom_sf(data = center_sf_mars, shape = 21, size = 3, color = "red", fill = "red") +  # Add the center point
  theme_bw() # Add theme to the plot


# plot all together ---------------


# define boundaries of plot:
# lons = c(-121.93, -121.80)
# lats = c(36.72, 36.85)
lons = c(-122.35, -121.80)
lats = c(36.55, 36.95)

p <- ggplot()+
  # just land:
  geom_contour_filled(data = bf,
                      aes(x=x, y=y, z=z),
                      breaks=c(2000,0),
                      size=c(0.05),
                      fill="white",
                      colour="darkgrey")+
  # filled contours
  geom_contour_filled(data = bf,
                      aes(x=x, y=y, z=z),
                      #breaks=c(0,-50,-60,-70,-80,-90,-100, -200, -300, -400, -500,-1000, -3000),
                      breaks=c(0,-50,-100, -200,  -500,-1000, -3000),
                      size=c(0.1),
                      colour = NA
                      #colour="grey"
                      )+
  #geom_sf(data = bathy_sf, aes(color=z)) +
  # geom_sf(data=circle_sf, fill = NA, color = "black", alpha=0.3, linetype='dashed') +  # Fill and outline the circle
  geom_sf(data=circle_sf_mars, fill = NA, color = "black", alpha=0.3, linetype='dashed') +  # Fill and outline the circle
  #geom_sf(data = points_sf, aes(color=station_names, shape=station_names), size=4) +
  # geom_sf(data = points_sf,aes(label=station_names),  size=2, color='black') +
  geom_sf(data = CTD_points_sf,aes(label=names, shape="CTD"),  size=1, color='white', stroke = 0.2, alpha=0.9) +
  geom_sf(data = ESP_points_sf,aes(label=names, shape="LRAUV"),  size=1, color='white', alpha=0.9) +
  geom_sf_text(data = MARS_points_sf, aes(label=names),nudge_y = -0.01, size=2, color="black") +
  geom_sf(data = MARS_points_sf,aes(label=names),  size=1, color='black') +
  #geom_sf_text(data = tri_points_sf, aes(label=tri_station_names), size=2, color="black") +
  #geom_sf(data = CTD_points_sf, size=3, color='white', shape=10) +
  # check contours and points overlap
  #geom_point(data=pts,aes(x = lon, y = lat))+
  # colormaps:
  #scale_fill_cmocean(name = 'deep',discrete = TRUE) +
  scale_shape_manual(values=c("CTD"=1, "LRAUV"=3), name='sample type') +
  scale_fill_cmocean(name = 'gray',discrete = TRUE, direction = -1, start=0.1, end=0.9, 
                     labels=c("land", "<50m", "50-100m", "100-200m", "200-500m", "500-1000m", ">1000m"),
                     alpha=0.6) +
  scale_color_brewer(palette ='Dark2') +
  #scale_color_brewer(palette ='Accent') +
  # limit plot range
  coord_sf(xlim = lons, ylim = lats) +
  ylab("Latitude")+xlab("Longitude")+
  labs(fill='Depth Bins (m)', color='Stations and Assets',shape='Stations and Assets')+
  theme_bw()



file = 'CN19S_eDNA_samples_MB.png'
file_path = paste(plot_directory, file, sep='')
ggsave(file_path, 
       width = 8, height = 8, dpi = 600, units = "in")
file = 'CN19S_eDNA_samples_MB.svg'
file_path = paste(plot_directory, file, sep='')
ggsave(file_path, 
       width = 8, height = 8, units = "in", device = "svg" )


p

# zoomed-in map --------------------------

# define boundaries of plot:
# lons = c(-121.93, -121.80)
# lats = c(36.72, 36.85)
lons = c(-122.22, -122.155)
lats = c(36.68, 36.74)

p <- ggplot()+
  # just land:
  geom_contour_filled(data = bf,
                      aes(x=x, y=y, z=z),
                      breaks=c(2000,0),
                      size=c(0.05),
                      fill="white",
                      colour="darkgrey")+
  # filled contours
  geom_contour_filled(data = bf,
                      aes(x=x, y=y, z=z),
                      #breaks=c(0,-50,-60,-70,-80,-90,-100, -200, -300, -400, -500,-1000, -3000),
                      breaks=c(0,-50,-100, -200,  -500,-1000, -3000),
                      size=c(0.1),
                      colour = NA
                      #colour="grey"
  )+
  #geom_sf(data = bathy_sf, aes(color=z)) +
  # geom_sf(data=circle_sf, fill = NA, color = "black", alpha=0.3, linetype='dashed') +  # Fill and outline the circle
  geom_sf(data=circle_sf_mars, fill = NA, color = "black", alpha=0.3, linetype='dashed') +  # Fill and outline the circle
  #geom_sf(data = points_sf, aes(color=station_names, shape=station_names), size=4) +
  # geom_sf(data = points_sf,aes(label=station_names),  size=2, color='black') +
  geom_sf(data = CTD_points_sf,aes(label=names),  size=3, color='white', shape = 1 , stroke = 0.2, alpha=0.9) +
  geom_sf(data = ESP_points_sf,aes(label=names),  size=3, color='white', shape=3, alpha=0.9) +
  #geom_sf_text(data = MARS_points_sf, aes(label=names),nudge_y = -0.01, size=4, color="black") +
  geom_sf(data = MARS_points_sf,aes(label=names),  size=3, color='black') +
  #geom_sf_text(data = tri_points_sf, aes(label=tri_station_names), size=2, color="black") +
  #geom_sf(data = CTD_points_sf, size=3, color='white', shape=10) +
  # check contours and points overlap
  #geom_point(data=pts,aes(x = lon, y = lat))+
  # colormaps:
  #scale_fill_cmocean(name = 'deep',discrete = TRUE) +
  scale_fill_cmocean(name = 'gray',discrete = TRUE, direction = -1, start=0.1, end=0.9, 
                     labels=c("land", "<50m", "50-100m", "100-200m", "200-500m", "500-1000m", ">1000m"),
                     alpha=0.6) +
  scale_color_brewer(palette ='Dark2') +
  #scale_color_brewer(palette ='Accent') +
  # limit plot range
  coord_sf(xlim = lons, ylim = lats) +
  ylab("Latitude")+xlab("Longitude")+
  labs(fill='Depth Bins (m)', color='Stations and Assets',shape='Stations and Assets')+
  theme_bw()



file = 'CN19S_eDNA_samples_MB_zoom.png'
file_path = paste(plot_directory, file, sep='')
ggsave(file_path, 
       width = 8, height = 8, dpi = 600, units = "in")
file = 'CN19S_eDNA_samples_MB_zoom.svg'
file_path = paste(plot_directory, file, sep='')
ggsave(file_path, 
       width = 8, height = 8, units = "in", device = "svg" )

p

# zoomed-in with different depth bins ----------------------

# define boundaries of plot:
# lons = c(-121.93, -121.80)
# lats = c(36.72, 36.85)
lons = c(-122.22, -122.155)
lats = c(36.68, 36.74)

p <- ggplot()+
  # filled contours
  geom_contour_filled(data = bf,
                      aes(x=x, y=y, z=z),
                      breaks=c(-700, -800,-900,-1000, -1100, -1200, -1300),
                      size=c(0.1),
                      colour = NA
                      #colour="grey"
  )+
  geom_sf(data=circle_sf_mars, fill = NA, color = "black", alpha=0.3, linetype='dashed') +  # Fill and outline the circle
  geom_sf(data = CTD_points_sf,aes(label=names),  size=3, color='white', shape = 1 , alpha=0.9) +
  geom_sf(data = ESP_points_sf,aes(label=names),  size=3, color='white', shape=3, alpha=0.9) +
  geom_sf(data = MARS_points_sf,aes(label=names),  size=3, color='black') +
  # scale_fill_cmocean(name = 'gray',discrete = TRUE, direction = -1, start=0.01, end=0.4, 
  #                    labels=c( "<700m","700-800m", "800-900m", "900-1000m", "1000-1100m", "1100-1200m", "1200-1300m", ">1300m"),
  #                    alpha=0.6) +
  scale_fill_cmocean(name = 'gray',discrete = TRUE, direction = -1, start=0.01, end=0.4, 
                     labels=c( "700-800m", "800-900m", "900-1000m", "1000-1100m", "1100-1200m", "1200-1300m"),
                     alpha=0.6) +
  # limit plot range
  coord_sf(xlim = lons, ylim = lats) +
  ylab("Latitude")+xlab("Longitude")+
  labs(fill='Depth Bins (m)', color='Stations and Assets',shape='Stations and Assets')+
  theme_bw()+
  theme(axis.text = element_text(size = 6))



file = 'CN19S_eDNA_samples_MB_zoom2.png'
file_path = paste(plot_directory, file, sep='')
ggsave(file_path, 
       width = 6, height = 4, dpi = 600, units = "in")
file = 'CN19S_eDNA_samples_MB_zoom2.svg'
file_path = paste(plot_directory, file, sep='')
ggsave(file_path, 
       width = 6, height = 4, units = "in", device = "svg" )

p


# quick plot with depth ---------------------

samp.c %>%
  #mutate(count=1) %>%
  #group_by(depth) %>%
  #mutate(count = sum(count)) %>%
  #ungroup() %>%
  #distinct(depth, count) %>%
  ggplot(aes(x=depth)) +
  geom_histogram(bins = 20) +
  facet_grid(SAMPLING_platform~.)
