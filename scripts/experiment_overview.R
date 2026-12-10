# Experimental Overview
# kpitz
# 043026

# Load Libraries -----------------------------------------------------------------
library(readr) #read csv files
library(lubridate) #for date modifications
library(dplyr)
library(ggplot2)
library(magrittr)
library(tidyr)
#library(ggthemes)
#library(RColorBrewer) #colors for plotting
#library(forcats) 
library(stringr)
library(viridis) #color maps
library(wesanderson) #colors

library(arrow)

# Set Constants -----------------------------------------------------------------

marker = sym("12S")

# Set directory to save plots
plot_directory <- 'figures/experiment_overview/'
# Set directory to retrieve data
data_directory = "Data/filtered_seq_data/"

paletteDayNight <- c(wes_palette("Chevalier1", type = "discrete")[2], wes_palette("Darjeeling2", type = "discrete")[2], 'darkgrey')

# Import Data -------------------------------------------------------------

#ASV table
print('ASV table')
file = paste("CN19S_",marker,"_otu_filtered.csv", sep='')
filepath = paste(data_directory, file, sep='')
print(filepath)
otu.c <- read_csv(filepath) %>% dplyr::rename('ASV' = 1)

#taxa table
print('taxa table')
file = paste("CN19S_",marker,"_taxa_filtered.csv", sep='')
filepath = paste(data_directory, file, sep='')
print(filepath)
tax.c <- read_csv(filepath) %>% dplyr::rename('ASV' = 1)

#metadata table
print('metadata table')
#file = "A2W_12S_meta_Filtered.csv"
file = paste("CN19S_",marker,"_meta_filtered.csv", sep='')
filepath = paste(data_directory, file, sep='')
print(filepath)
samp.c <- read_csv(filepath) %>% dplyr::rename('SampleID' = 1)

#OTU table long format with percent total reads
potu.c <- otu.c %>%
  tidyr::pivot_longer( -ASV, names_to ='SampleID',values_to = 'reads' ) %>%
  dplyr::group_by(SampleID) %>%
  dplyr::mutate(per_tot = reads / sum(reads) *100) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(-reads)
head(potu.c)

# Import species ecological categories that have been manually determined

filepath = "data/metadata/Ecological_categories_041326.csv"
# species designations tibble:
sp_desig <- read_csv(filepath)

# Merge taxa table and ecological categories
# adjust Species label

species_label <- full_join(tax.c, sp_desig) %>%
  mutate(Species = case_when(Species=='unassigned' | Species =='unknown'| Species =='s_'| Species =='no_hit' ~as.character(Genus),
                             TRUE ~ as.character(Species))) %>%
  mutate(Species = case_when(Species=='unassigned' | Species =='unknown' | Species =='g_'| Species =='no_hit'~as.character(Family),
                             TRUE ~ as.character(Species))) %>%
  mutate(Species = case_when(Species=='unassigned' | Species =='unknown'| Species =='no_hit' ~as.character(Order),
                             TRUE ~ as.character(Species))) %>%
  mutate(Species = case_when(Species=='unassigned' | Species =='unknown'| Species =='no_hit' ~as.character(Class),
                             TRUE ~ as.character(Species))) %>%
  mutate(Species = case_when(Species=='unassigned' | Species =='unknown'| Species =='no_hit' ~as.character(Phylum),
                             TRUE ~ as.character(Species))) %>%
  mutate(Species = case_when(Species=='unassigned' | Species =='unknown'| Species =='no_hit' ~as.character('Unknown'),
                             TRUE ~ as.character(Species)))




# Create Seasonal Variables -----------------------------------------------

meta <- samp.c %>% 
  # create date/time format column from local time
  mutate(time = ymd_hms(local_time, tz="US/Pacific")) %>%
  #5/29/19 9:42
  mutate(start_GMT = mdy_hm(start_GMT, tz = "UTC")) %>%
  mutate(end_GMT = mdy_hm(end_GMT, tz = "UTC")) %>%
  mutate(start_local = with_tz(start_GMT, "US/Pacific")) %>%
  mutate(end_local = with_tz(end_GMT, "US/Pacific")) %>%
  mutate(time_since = as.numeric(time)) %>%
  mutate(ESP = case_when(str_detect(SampleID, 'SC')==TRUE ~'ESP',
                         str_detect(SampleID, 'Bongo')==TRUE ~'Bongo',
                         str_detect(SampleID, '_V')==TRUE ~'ROV',
                         TRUE~'CTD')) %>%
  mutate(month =  month(time)) %>%
  mutate(hour = hour(time)) %>%
  mutate(day =  day(time)) %>%
  mutate(year =  year(time)) %>%
  mutate(jday = yday(time)) %>%
  mutate(month_char = as.character(month)) %>%
  mutate(year_char = as.character(year)) %>%
  mutate(depth_bin = case_when(depth <=25 ~ "00_0-25m",
                               depth >25 & depth <=75 ~ "01_25-75m",
                               #depth >50 & depth <=75 ~ "02_50-75m",
                               depth >75 & depth <=100 ~ "03_75-100m",
                               depth >100 & depth <=150 ~ "04_100-150m",
                               depth >150 & depth <=200 ~ "05_150-200m",
                               depth >200 & depth <=250 ~ "06_200-250m",
                               depth >250 & depth <=300 ~ "07_250-300m",
                               depth >300 & depth <=400 ~ "08_300-400m",
                               depth >400 & depth <=500 ~ "09_400-500m",
                               depth >400 & depth <=600 ~ "10_500-600m",
                               depth >600 & depth <=750 ~ "11_600-750m", TRUE ~ "unknown"
  )) 

# Alternative depth bins

meta %<>% mutate(depth_bin2 = case_when(depth <=100 ~ "0-100m",
                                        depth >100 & depth <=200 ~ "100-200m",
                                        depth >200 & depth <=300 ~ "200-300m",
                                        depth >300 & depth <=400 ~ "300-400m",
                                        depth >400 & depth <=500 ~ "400-500m",
                                        depth >400 & depth <=600 ~ "500-600m",
                                        depth >600 & depth <=750 ~ "600-700m", TRUE ~ "unknown"
)) 

# Create 'cast' IDs for ESP samples:
# Adjust time-label to work? want consistent night bins?
# label with the night of the preceding day

meta %<>% 
  # if hour is <6 and diel == 'night', then new time label should be for preceding day
  mutate(night_label = case_when(hour<6 & diel == 'night' ~ paste(format(as.Date(time - days(1)), "%m-%d"), diel, sep=' '),
                                 hour<9 & diel == 'transition' ~ paste(format(as.Date(time ), "%m-%d"), 'dawn', sep=' '),
                                 hour>15 & diel == 'transition' ~ paste(format(as.Date(time ), "%m-%d"), 'dusk', sep=' '),
                                 TRUE ~ paste(format(as.Date(time), "%m-%d"), diel, sep=' ')))
meta %<>% 
  mutate(SAMPLING_rdepth = case_when(is.na(SAMPLING_rdepth) ~ depth,
                                     TRUE ~ SAMPLING_rdepth))

# plot samples taken through time and depth:
# by sampling platform:

p <- meta %>%
  ggplot(aes(x=local_time, y=depth,fill=SAMPLING_platform)) +
  geom_point(shape=21)+
  scale_y_reverse() +
  facet_grid(SAMPLING_platform~.)
p

# by temp/sal
p <- meta %>%
  ggplot(aes(x=salinity, y=temp,color=depth_bin, shape=SAMPLING_platform)) +
  geom_point(alpha=0.8)
  #scale_color_continuous(palette='viridis')
  #scale_color_discrete(palette='Dark2')
  #scale_color_reverse() #+
  #facet_grid(SAMPLING_platform~.)
p

# by temp/sal
p <- meta %>%
  ggplot(aes(x=salinity, y=temp,color=SAMPLING_platform, shape=SAMPLING_platform)) +
  geom_point(alpha=0.5)
#scale_color_continuous(palette='viridis')
#scale_color_discrete(palette='Dark2')
#scale_color_reverse() #+
#facet_grid(SAMPLING_platform~.)
p

# by temp/sal
p <- meta %>%
  ggplot(aes(x=salinity, y=temp,color=depth_bin, shape=SAMPLING_platform)) +
  geom_point(alpha=0.8) +
#scale_color_continuous(palette='viridis')
#scale_color_discrete(palette='Dark2')
#scale_color_reverse() #+
 facet_grid(.~SAMPLING_platform)
p

p <- meta %>%
  filter(depth <100) %>%
  ggplot(aes(x=salinity, y=temp,color=local_time, shape=SAMPLING_platform)) +
  geom_point(alpha=0.8) +
  scale_color_continuous(palette='viridis')
#scale_color_discrete(palette='Dark2')
#scale_color_reverse() #+
#facet_grid(SAMPLING_platform~.)
p

# plot ESP samples duration of filtering?
p <- meta %>%
  filter(ESP =='ESP') %>%
  ggplot(aes(y=depth)) +
  #geom_point(aes(x=start_GMT),alpha=0.8, color='black') +
  geom_point(aes(x=time),alpha=0.8, color='black', shape=1) +
  geom_segment(aes(x = start_local, xend = end_local, y = depth, yend = depth, color=SAMPLING_platform), 
                linewidth = 1)+
  scale_y_reverse()
  #scale_color_continuous(palette='viridis')
#scale_color_discrete(palette='Dark2')
#scale_color_reverse() #+
#facet_grid(SAMPLING_platform~.)
p



# over 24-hr period with depth
df <- meta %>%
  dplyr::mutate(count=1) %>%
  #mutate(depth_group = ntile(depth, 40))%>%
  dplyr::group_by(hour, depth_bin) %>%
  dplyr::mutate(sum_count=sum(count)) %>%
  dplyr::ungroup() %>%
  select(hour, depth_bin, depth, sum_count)

p <- df %>%
  ggplot(aes(x=hour, y=depth_bin, size=sum_count, fill=sum_count)) +
  geom_point(shape=21) +
  # flip y axis with categorical data
  scale_y_discrete(limits = rev)
p

# plot samples taken through time and depth:
# over full experiment
df <- meta %>%
  dplyr::mutate(count=1) %>%
  #mutate(depth_group = ntile(depth, 40))%>%
  dplyr::group_by(hour,day, depth_bin) %>%
  dplyr::mutate(sum_count=sum(count)) %>%
  dplyr::ungroup() %>%
  select(hour,day, depth_bin, depth, sum_count)

p <- df %>%
  ggplot(aes(x=hour, y=depth_bin,fill=sum_count)) +
  geom_point(shape=21) +
  facet_grid(day~.) +
  # flip y axis with categorical data
  scale_y_discrete(limits = rev)
p

# plot samples taken through time and depth:
# over full experiment





# DEIMOS data -------------------------
# import DEIMOS data file
file0 <-'/Users/kpitz/Downloads/measured_parameter_deimos0.csv'
file1 <- '/Users/kpitz/Downloads/measured_parameter_deimos1.csv'
file2 <- '/Users/kpitz/Downloads/measured_parameter_deimos2.csv'
file3 <- '/Users/kpitz/Downloads/measured_parameter_deimos3.csv'
deimos0 <- read_csv(file0)
deimos1 <- read_csv(file1)
deimos2 <- read_csv(file2)
deimos3 <- read_csv(file3)
deimos <- deimos1 %>%
  full_join(deimos2) %>%
  full_join(deimos3) %>%
  full_join(deimos0) %>%
  distinct(measurement__instantpoint__timevalue,measurement__depth, .keep_all = TRUE) %>%
  mutate(time = ymd_hms(measurement__instantpoint__timevalue, tz = "UTC")) %>%
  mutate(local_time = with_tz(time, "US/Pacific")) %>%
  mutate(hour = hour(local_time)) %>%
  mutate(day = day(local_time)) %>%
  mutate(depth_bin = case_when(measurement__depth <=25 ~ "00_0-25m",
                               measurement__depth >25 & measurement__depth <=75 ~ "01_25-75m",
                               #measurement__depth >50 & measurement__depth <=75 ~ "02_50-75m",
                               measurement__depth >75 & measurement__depth <=100 ~ "03_75-100m",
                               measurement__depth >100 & measurement__depth <=150 ~ "04_100-150m",
                               measurement__depth >150 & measurement__depth <=200 ~ "05_150-200m",
                               measurement__depth >200 & measurement__depth <=250 ~ "06_200-250m",
                               measurement__depth >250 & measurement__depth <=300 ~ "07_250-300m",
                               measurement__depth >300 & measurement__depth <=400 ~ "08_300-400m",
                               measurement__depth >400 & measurement__depth <=500 ~ "09_400-500m",
                               measurement__depth >400 & measurement__depth <=600 ~ "10_500-600m",
                               measurement__depth >600 & measurement__depth <=750 ~ "11_600-750m", TRUE ~ "unknown")) 



deimos %>%
  #unite(day_hour, day, hour, sep='/') %>%
  ggplot(aes(x = local_time, y = measurement__depth, color = datavalue)) +
  geom_point() +
  scale_color_viridis(discrete=FALSE) +
  theme_minimal() 

# add in sampling points? ESP only
deimos %>%
  #unite(day_hour, day, hour, sep='/') %>%
  ggplot(aes(x = local_time, y = measurement__depth, color = datavalue)) +
  geom_point() +
  geom_point(data=meta %>% filter(ESP=='ESP'), aes(x=time, y=depth),alpha=0.8, color='black', shape=1) +
  scale_color_viridis(discrete=FALSE) +
  scale_y_reverse()+
  theme_minimal() 

# add in sampling points? ALL ESP and CTD
deimos %>%
  #unite(day_hour, day, hour, sep='/') %>%
  ggplot(aes(x = local_time, y = measurement__depth, color = datavalue)) +
  geom_point() +
  geom_point(data=meta, aes(x=time, y=depth),alpha=0.8, color='black', shape=1) +
  scale_color_viridis(discrete=FALSE) +
  scale_y_reverse()+
  theme_minimal() 


# add in species data
steno <- potu.c %>% full_join(species_label) %>%
  filter(Genus=='Diaphus') %>%
  filter(ASV %in% c('ASV_7')) %>%
  full_join(meta %>% select(SampleID, local_time, depth_bin2, diel, depth),  by = c("SampleID")) 
  
  
p<- deimos %>%
  filter(local_time>min(steno$local_time)) %>%
  filter(local_time<max(steno$local_time)) %>%
  ggplot(aes(x = local_time, y = measurement__depth, color = datavalue)) +
  geom_point() +
  scale_color_viridis(discrete=FALSE)+
  geom_point(data=steno, aes(x=local_time, y=depth,size = per_tot), color='white', shape=21) +
  scale_y_reverse()
p

filename = paste(plot_directory, marker,'_deimos_Diaphus.png', sep='')
#print('Plot of top 20 Genus average by month:')
print(filename)
ggsave(filename,height = 8, width =20, units = 'in')

filename = paste(plot_directory, marker,'_deimos_Diaphus.svg', sep='')
#print('Plot of top 20 Genus average by month:')
print(filename)
ggsave(filename,height = 8, width =20, units = 'in')

# stenobrachius
steno <- potu.c %>% full_join(species_label) %>%
  filter(Genus=='Stenobrachius') %>%
  group_by(Genus, SampleID) %>%
  mutate(per_tot = sum(per_tot)) %>%
  ungroup() %>%
  distinct(SampleID, Genus, .keep_all = TRUE) %>%
  #filter(ASV %in% c('ASV_7')) %>%
  full_join(meta %>% select(SampleID, local_time, depth_bin2, diel, depth),  by = c("SampleID"))


p<- deimos %>%
  filter(local_time>min(steno$local_time)) %>%
  filter(local_time<max(steno$local_time)) %>%
  ggplot(aes(x = local_time, y = measurement__depth, color = datavalue)) +
  geom_point() +
  scale_color_viridis(discrete=FALSE)+
  geom_point(data=steno, aes(x=local_time, y=depth,size = per_tot), color='white', shape=21) +
  scale_y_reverse()
p

filename = paste(plot_directory, marker,'_deimos_Stenobrachius.png', sep='')
#print('Plot of top 20 Genus average by month:')
print(filename)
ggsave(filename,height = 8, width =20, units = 'in')

filename = paste(plot_directory, marker,'_deimos_Stenobrachius.svg', sep='')
#print('Plot of top 20 Genus average by month:')
print(filename)
ggsave(filename,height = 8, width =20, units = 'in')

# all meso
steno <- potu.c %>% full_join(species_label) %>%
  filter(Ecological_Category=='mesopelagic') %>%
  group_by(Ecological_Category, SampleID) %>%
  mutate(per_tot = sum(per_tot)) %>%
  ungroup() %>%
  distinct(SampleID, Ecological_Category, .keep_all = TRUE) %>%
  #filter(ASV %in% c('ASV_7')) %>%
  full_join(meta %>% select(SampleID, local_time, depth_bin2, diel, depth),  by = c("SampleID"))


p<- deimos %>%
  filter(local_time>min(steno$local_time)) %>%
  filter(local_time<max(steno$local_time)) %>%
  ggplot(aes(x = local_time, y = measurement__depth, color = datavalue)) +
  geom_point() +
  scale_color_viridis(discrete=FALSE)+
  geom_point(data=steno, aes(x=local_time, y=depth,size = per_tot), color='white', shape=21) +
  scale_y_reverse()
p

filename = paste(plot_directory, marker,'_deimos_mesopelagic.png', sep='')
#print('Plot of top 20 Genus average by month:')
print(filename)
ggsave(filename,height = 8, width =20, units = 'in')

filename = paste(plot_directory, marker,'_deimos_mesopelagic.svg', sep='')
#print('Plot of top 20 Genus average by month:')
print(filename)
ggsave(filename,height = 8, width =20, units = 'in')

# all cosmopolitan
steno <- potu.c %>% full_join(species_label) %>%
  filter(Ecological_Category=='cosmopolitan') %>%
  group_by(Ecological_Category, SampleID) %>%
  mutate(per_tot = sum(per_tot)) %>%
  ungroup() %>%
  distinct(SampleID, Ecological_Category, .keep_all = TRUE) %>%
  #filter(ASV %in% c('ASV_7')) %>%
  full_join(meta %>% select(SampleID, local_time, depth_bin2, diel, depth),  by = c("SampleID"))


p<- deimos %>%
  filter(local_time>min(steno$local_time)) %>%
  filter(local_time<max(steno$local_time)) %>%
  ggplot(aes(x = local_time, y = measurement__depth, color = datavalue)) +
  geom_point() +
  scale_color_viridis(discrete=FALSE)+
  geom_point(data=steno, aes(x=local_time, y=depth,size = per_tot), color='white', shape=21) +
  scale_y_reverse()
p

filename = paste(plot_directory, marker,'_deimos_cosmopolitan.png', sep='')
#print('Plot of top 20 Genus average by month:')
print(filename)
ggsave(filename,height = 8, width =20, units = 'in')

filename = paste(plot_directory, marker,'_deimos_cosmopolitan.svg', sep='')
#print('Plot of top 20 Genus average by month:')
print(filename)
ggsave(filename,height = 8, width =20, units = 'in')


# all epipelagic
steno <- potu.c %>% full_join(species_label) %>%
  filter(Ecological_Category=='epipelagic') %>%
  group_by(Ecological_Category, SampleID) %>%
  mutate(per_tot = sum(per_tot)) %>%
  ungroup() %>%
  distinct(SampleID, Ecological_Category, .keep_all = TRUE) %>%
  #filter(ASV %in% c('ASV_7')) %>%
  full_join(meta %>% select(SampleID, local_time, depth_bin2, diel, depth),  by = c("SampleID"))


p<- deimos %>%
  filter(local_time>min(steno$local_time)) %>%
  filter(local_time<max(steno$local_time)) %>%
  ggplot(aes(x = local_time, y = measurement__depth, color = datavalue)) +
  geom_point() +
  scale_color_viridis(discrete=FALSE)+
  geom_point(data=steno, aes(x=local_time, y=depth,size = per_tot), color='white', shape=21) +
  scale_y_reverse()
p

filename = paste(plot_directory, marker,'_deimos_epipelagic.png', sep='')
#print('Plot of top 20 Genus average by month:')
print(filename)
ggsave(filename,height = 8, width =20, units = 'in')

filename = paste(plot_directory, marker,'_deimos_epipelagic.svg', sep='')
#print('Plot of top 20 Genus average by month:')
print(filename)
ggsave(filename,height = 8, width =20, units = 'in')


# all benthopelagic
steno <- potu.c %>% full_join(species_label) %>%
  filter(Ecological_Category=='benthopelagic') %>%
  group_by(Ecological_Category, SampleID) %>%
  mutate(per_tot = sum(per_tot)) %>%
  ungroup() %>%
  distinct(SampleID, Ecological_Category, .keep_all = TRUE) %>%
  #filter(ASV %in% c('ASV_7')) %>%
  full_join(meta %>% select(SampleID, local_time, depth_bin2, diel, depth),  by = c("SampleID"))


p<- deimos %>%
  filter(local_time>min(steno$local_time)) %>%
  filter(local_time<max(steno$local_time)) %>%
  ggplot(aes(x = local_time, y = measurement__depth, color = datavalue)) +
  geom_point() +
  scale_color_viridis(discrete=FALSE)+
  geom_point(data=steno, aes(x=local_time, y=depth,size = per_tot), color='white', shape=21) +
  scale_y_reverse()
p

filename = paste(plot_directory, marker,'_deimos_benthopelagic.png', sep='')
#print('Plot of top 20 Genus average by month:')
print(filename)
ggsave(filename,height = 8, width =20, units = 'in')

filename = paste(plot_directory, marker,'_deimos_benthopelagic.svg', sep='')
#print('Plot of top 20 Genus average by month:')
print(filename)
ggsave(filename,height = 8, width =20, units = 'in')


# mean Deimos values --------------

# meta %>%
#   filter(ESP =='ESP') %>%
#   ggplot(aes(y=depth)) +
#   #geom_point(aes(x=start_GMT),alpha=0.8, color='black') +
#   geom_point(aes(x=time),alpha=0.8, color='black', shape=1) +
#   geom_segment(aes(x = start_local, xend = end_local, y = depth, yend = depth, color=SAMPLING_platform), 
#                linewidth = 1)+
#   scale_y_reverse()


# mean values?
deimos_hourly <- deimos %>%
  mutate(day_hour = floor_date(time, unit = "hour")) %>%
  group_by(day_hour, depth_bin) %>%
  mutate(mean_hourly_sv = mean(datavalue)) %>%
  ungroup() %>%
  distinct(day_hour, depth_bin, mean_hourly_sv)
  
deimos_hourly %>%
  #unite(day_hour, day, hour, sep='/') %>%
  #floor_date(dt, unit = "hour") %>%
  ggplot(aes(x = day_hour, y = depth_bin, color = mean_hourly_sv)) +
  geom_point() +
  scale_color_viridis(discrete=FALSE) +
  scale_y_discrete(limits=rev) +
  theme_minimal() 


deimos_hourly

# look at particular species with hourly mean Sv?
steno <- potu.c %>% full_join(species_label) %>%
  filter(Genus=='Stenobrachius') %>%
  group_by(Genus, SampleID) %>%
  mutate(per_tot = sum(per_tot)) %>%
  ungroup() %>%
  distinct(SampleID, Genus, .keep_all = TRUE) %>%
  #filter(ASV %in% c('ASV_7')) %>%
  full_join(meta %>% select(SampleID, local_time, depth_bin, diel, depth),  by = c("SampleID")) %>%
  mutate(day_hour = floor_date(local_time, unit = "hour")) %>%
  left_join(deimos_hourly) %>%
  #group_by(day_hour, depth_bin) %>%
  #mutate(mean_per_tot = mean(per_tot)) %>%
  #ungroup() %>%
  #distinct(day_hour, depth_bin, mean_hourly_sv)
  ggplot(aes(y=mean_hourly_sv, x=per_tot, color=day_hour)) +
  geom_point()

# look at particular species with hourly mean Sv?
steno <- potu.c %>% full_join(species_label) %>%
  filter(Ecological_Category=='mesopelagic') %>%
  group_by(SampleID) %>%
  mutate(per_tot = sum(per_tot)) %>%
  ungroup() %>%
  distinct(SampleID,  .keep_all = TRUE) %>%
  #filter(ASV %in% c('ASV_7')) %>%
  full_join(meta %>% select(SampleID, local_time, depth_bin, diel, depth),  by = c("SampleID")) %>%
  mutate(day_hour = floor_date(local_time, unit = "hour")) %>%
  left_join(deimos_hourly) %>%
  #group_by(day_hour, depth_bin) %>%
  #mutate(mean_per_tot = mean(per_tot)) %>%
  #ungroup() %>%
  #distinct(day_hour, depth_bin, mean_hourly_sv)
  filter(depth>=200) %>%
  filter(depth<=300) %>%
  ggplot(aes(y=mean_hourly_sv, x=per_tot, color=diel)) +
  geom_point()+
  stat_summary(fun.data= mean_cl_normal) + 
  geom_smooth(method='lm')

# look at diversity:
# number of ASVs
steno <- potu.c %>% full_join(species_label) %>%
  filter(reads>0) %>%
  #filter(Ecological_Category=='mesopelagic') %>%
  mutate(count=1) %>%
  group_by(SampleID) %>%
  mutate(per_tot = sum(count)) %>%
  ungroup() %>%
  distinct(SampleID,  .keep_all = TRUE) %>%
  #filter(ASV %in% c('ASV_7')) %>%
  full_join(meta %>% select(SampleID, local_time, depth_bin, diel, depth),  by = c("SampleID")) %>%
  mutate(day_hour = floor_date(local_time, unit = "hour")) %>%
  left_join(deimos_hourly) %>%
  #group_by(day_hour, depth_bin) %>%
  #mutate(mean_per_tot = mean(per_tot)) %>%
  #ungroup() %>%
  #distinct(day_hour, depth_bin, mean_hourly_sv)
  filter(depth>=100) %>%
  filter(depth<=400) %>%
  ggplot(aes(x=mean_hourly_sv, y=per_tot)) +
  geom_point() +
  #stat_summary(fun.data= mean_cl_normal) + 
  geom_smooth(method='lm')


# look at particular species with hourly mean Sv?
steno <- potu.c %>% full_join(species_label) %>%
  filter(Genus=='Stenobrachius') %>%
  group_by(Genus, SampleID) %>%
  mutate(per_tot = sum(per_tot)) %>%
  ungroup() %>%
  distinct(SampleID, Genus, .keep_all = TRUE) %>%
  #filter(ASV %in% c('ASV_7')) %>%
  full_join(meta %>% select(SampleID, local_time, depth_bin, diel, depth, hour),  by = c("SampleID")) %>%
  mutate(day_hour = floor_date(local_time, unit = "hour")) %>%
  left_join(deimos_hourly) %>%
  filter(depth>=100) %>%
  filter(depth<=150) %>%
  #group_by(day_hour, depth_bin) %>%
  #mutate(mean_per_tot = mean(per_tot)) %>%
  #ungroup() %>%
  #distinct(day_hour, depth_bin, mean_hourly_sv)
  #ggplot(aes(y=mean_hourly_sv, x=per_tot, color=diel)) +
  ggplot(aes(y=mean_hourly_sv, x=diel, color=diel)) +
  geom_point() +
  geom_boxplot()
#+geom_smooth()

