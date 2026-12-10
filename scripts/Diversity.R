## Diversity Plots
## kpitz
## 080426

# Set directory to save plots
plot_directory <- 'figures/diversity/'


# Load Libraries -----------------------------------------------------------------

library(phyloseq)
library(vegan)
library(tidyverse)
library(lubridate) #for date modifications
library(ggthemes) #plotting formats
library(magrittr)
library(RColorBrewer) #colors for plotting
library(ranacapa)  #for rarefaction curve

markers <- c("12S")
prefix = 'CN19S'
data_directory = "data/filtered_seq_data/"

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




# Functions ---------------------------------------------------------------

vegan_otu <- function(physeq) {
  OTU <- otu_table(physeq)
  if (taxa_are_rows(OTU)) {
    OTU <- t(OTU)
  }
  return(as(OTU, "matrix"))
}

# make_asv_tab <- function(data_directory, marker) {
#   print('ASV table')
#   file = paste(prefix,"_",marker,"_asv_filtered.csv", sep='')
#   filepath = paste(data_directory, file, sep='')
#   print(filepath)
#   df <- read_csv(filepath) %>%
#     rename_with(.cols = 1, ~"ASV")
#   return(df)
# }
# 
# make_taxa_tab <- function(data_directory, marker) {
#   print('taxa table')
#   file = paste(prefix,"_",marker,"_taxa_filtered.csv", sep='')
#   filepath = paste(data_directory, file, sep='')
#   print(filepath)
#   df <- read_csv(filepath) %>%
#     rename_with(.cols = 1, ~"ASV")
#   return(df)
# }
# 
# make_meta_tab <- function(data_directory, marker) {
#   print('metadata table')
#   file = paste(prefix,"_",marker,"_meta_filtered.csv", sep='')
#   filepath = paste(data_directory, file, sep='')
#   print(filepath)
#   df <- read_csv(filepath) %>% rename('SampleID' = 'sample_name') %>%
#     mutate(SAMPLING_station = str_replace(SAMPLING_station,"([mM].*1)", 'M1' )) %>%
#     mutate(SAMPLING_station = str_replace(SAMPLING_station,"([cC].*1)", 'C1' )) %>%
#     mutate(SAMPLING_station = str_replace(SAMPLING_station,"([mM].*2)", 'M2' ))  
#   return(df)
# }
# 
# make_compositional <- function(df) {
#   df %<>%
#     tidyr::pivot_longer( -ASV, names_to ='SampleID',values_to = 'reads' ) %>%
#     group_by(SampleID) %>%
#     mutate(per_tot = reads / sum(reads) *100) %>%
#     ungroup() %>%
#     arrange(-reads)
#   return(df)
# }
# 
# make_seasonal_vars <- function(df) {
#   df %<>%
#     mutate(DATE_TIME = as_datetime(date)) %>%
#     # extract date components
#     mutate(month =  month(DATE_TIME)) %>%
#     mutate(day =  day(DATE_TIME)) %>%
#     mutate(year =  year(DATE_TIME)) %>%
#     mutate(jday = yday(DATE_TIME)) %>%
#     mutate(month_2 = format.Date(DATE_TIME, "%m")) %>%  #two digit month
#     #change column data types
#     mutate(month_char = as.character(month)) %>%
#     mutate(year_char = as.character(year)) %>%
#     mutate(month_2 = as.character(month_2)) %>%
#     #year/month for labeling
#     unite(ym, year_char, month_2, sep='/', remove=FALSE) %>%
#     #create seasonal categories
#     # 12,1,2; 3,4,5; 6,7,8; 9,10,11
#     mutate(season = "Dec-Feb") %>% #create new column
#     mutate(season = case_when(month<=11 & month >=9  ~"Sep-Nov",
#                               TRUE ~ season)) %>%
#     mutate(season = case_when(month<=8 & month >=6  ~"June-Aug",
#                               TRUE ~ season)) %>%
#     mutate(season = case_when(month<=5 & month >=3  ~"March-May",
#                               TRUE ~ season)) %>%
#     #create "winters" so can group late fall and early spring of same winter
#     mutate(winter = "Not winter") %>% #create new column
#     mutate(year_before = year-1) %>%
#     mutate(year_before = as.character(year_before)) %>%
#     mutate(winter = case_when(month<=3  ~year_before,
#                               TRUE ~ winter)) %>%
#     mutate(winter = case_when(month>=11  ~year_char,
#                               TRUE ~ winter)) %>%
#     mutate(winter = as.character(winter)) %>%
#     #create year groups for climate change
#     mutate(year_group = "") %>% #create new column
#     mutate(year_group = case_when(year %in% c(2008,2009,2010,2012)  ~"2008-10,2012",
#                                   TRUE ~ year_group)) %>%
#     mutate(year_group = case_when(year %in% c(2011,2013,2014,2015,2016,2017,2018)  ~"2011,2013-18",
#                                   TRUE ~ year_group))
#   return(df)
# }


# Look at just 12S data -------------------------

asv_file = paste(data_directory,prefix,"_",marker,"_otu_Filtered.csv", sep='')
print(asv_file)
taxa_file = paste(data_directory,prefix,"_",marker,"_taxa_Filtered.csv", sep='')
print(taxa_file)
meta_file = paste(data_directory,prefix,"_",marker,"_meta_Filtered.csv", sep='')
print(meta_file)

phylo_obj <- merge_phyloseq(otu_table(as.matrix(read.csv(file = asv_file, row.names = 1,check.names = FALSE)),taxa_are_rows = TRUE),
                            tax_table(as.matrix(read.csv(file = taxa_file, row.names = 1))),
                            sample_data(read.csv(file = meta_file, row.names = 1)))
phylo_obj


#create vegan tables
vegan_matrix=vegan_otu(phylo_obj)
otu_tab=otu_table(phylo_obj)
tax_tab= tax_table(phylo_obj)
samp_dat <- sample_data(phylo_obj)

# Rarefy ------------------------------------------------------------------

print(min(sample_sums(phylo_obj)))
print(max(sample_sums(phylo_obj)))
print(mean(sample_sums(phylo_obj)))
print(phylo_obj)
# Remove samples with <500 reads (like DEICODE)
oBiom_r = prune_samples(sample_sums(phylo_obj)>=1000, phylo_obj)
#set random seed for reproducibility later
print(min(sample_sums(oBiom_r)))
oBiom_r = rarefy_even_depth(oBiom_r, sample.size = min(sample_sums(oBiom_r)), rngseed = 678, replace = FALSE, trimOTUs = TRUE, verbose = TRUE)
print(oBiom_r)

#create matrices
rvegan_matrix=vegan_otu(oBiom_r)
rotu_tab=otu_table(oBiom_r)
rtax_tab= tax_table(oBiom_r)
rsamp_dat <- sample_data(oBiom_r)

#save rarefied data
#save to csv file
file = paste(plot_directory,marker,'_Rarefied_asv_table.csv', sep="")
write.csv(rotu_tab, file)
file = paste(plot_directory,marker,'_Rarefied_taxa_table.csv', sep="")
write.csv(rtax_tab, file)
file = paste(plot_directory,marker,'_Rarefied_meta_table.csv', sep="")
write.csv(rsamp_dat, file)


# Accumulation Curves -----------------------------------------------------
# could separate by depth bins?

phylo_obj_100m <- subset_samples(phylo_obj,depth <=100)
phylo_obj_300m <- subset_samples(phylo_obj,depth <=300 & depth >100)
phylo_obj_700m <- subset_samples(phylo_obj,depth >300 & depth <=700)

# # need to split up phyloseq objects by station:
# unique(sample_data(phylo_obj)$SAMPLING_station)
# phylo_obj_C1 <- subset_samples(phylo_obj,SAMPLING_station %in% c("C1", "c1"))
# phylo_obj_M1 <- subset_samples(phylo_obj,SAMPLING_station %in% c("Mooring1",  "mooring1",  "MOORING1" ,   "M1"   ,     "Mooring 1" , "moring1"))
# phylo_obj_M2 <- subset_samples(phylo_obj,SAMPLING_station %in% c("Mooring2" , "mooring2" , "MOORING2" , "Mooring 2"))

### ASV level
# 100m
ASV.accum <- specaccum(t(otu_table(phylo_obj_100m)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_100m <- data.frame(samples,richness,sd)
# 300m
ASV.accum <- specaccum(t(otu_table(phylo_obj_300m)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_300m <- data.frame(samples,richness,sd)
# 700m
ASV.accum <- specaccum(t(otu_table(phylo_obj_700m)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_700m <- data.frame(samples,richness,sd)

# Plot all together:

gg_ASV.accum <- ggplot()+
  geom_line(data = ASV.accum.df_100m, aes(x = samples, y = richness, color = "100m"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_100m,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "100m",fill = "100m"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_300m, aes(x = samples, y = richness, color = "300m"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_300m,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "300m",fill = "300m"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_700m, aes(x = samples, y = richness, color = "700m"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_700m,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "700m",fill = "700m"),alpha = 0.3,  linetype = 3)+
  ggtitle(paste("ASV Accumulation Curve: ", marker,sep=""))+
  xlab("Samples")+
  ylab("ASVs")+
  labs(color = "depth_bin", fill = "depth_bin") +
  theme(panel.background = element_rect(fill="white"),
        panel.border = element_rect(colour = "black", fill=NA, size=1.6),
        axis.text = element_text(size=12),
        axis.title = element_text(size=13),
        #legend.position = "none",
        plot.title = element_text(size = 12))

gg_ASV.accum
filename = paste(plot_directory, marker,'_ASV_accumulation_curve_random_depth_bin.png',sep="")
ggsave(filename,gg_ASV.accum,width = 5, height = 5)


# try splitting out day/night:

phylo_obj_100m_N <- subset_samples(phylo_obj,depth <=100 & diel == 'night')
phylo_obj_100m_D <- subset_samples(phylo_obj,depth <=100 & diel == 'day')
phylo_obj_300m_N <- subset_samples(phylo_obj,depth <=300 & depth >100 & diel == 'night')
phylo_obj_300m_D <- subset_samples(phylo_obj,depth <=300 & depth >100 & diel == 'day')
phylo_obj_700m_N <- subset_samples(phylo_obj,depth >300 & depth <=700 & diel == 'night')
phylo_obj_700m_D <- subset_samples(phylo_obj,depth >300 & depth <=700 & diel == 'day')


# 100m
ASV.accum <- specaccum(t(otu_table(phylo_obj_100m_N)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_100m_N <- data.frame(samples,richness,sd)

ASV.accum <- specaccum(t(otu_table(phylo_obj_100m_D)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_100m_D <- data.frame(samples,richness,sd)


# 300m
ASV.accum <- specaccum(t(otu_table(phylo_obj_300m_N)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_300m_N <- data.frame(samples,richness,sd)

ASV.accum <- specaccum(t(otu_table(phylo_obj_300m_D)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_300m_D <- data.frame(samples,richness,sd)


# 700m
ASV.accum <- specaccum(t(otu_table(phylo_obj_700m_N)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_700m_N <- data.frame(samples,richness,sd)
ASV.accum <- specaccum(t(otu_table(phylo_obj_700m_D)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_700m_D <- data.frame(samples,richness,sd)

# Plot all together:

gg_ASV.accum <- ggplot()+
  geom_line(data = ASV.accum.df_100m_N, aes(x = samples, y = richness, color = "100m_N"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_100m_N,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "100m_N",fill = "100m_N"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_300m_N, aes(x = samples, y = richness, color = "300m_N"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_300m_N,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "300m_N",fill = "300m_N"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_700m_N, aes(x = samples, y = richness, color = "700m_N"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_700m_N,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "700m_N",fill = "700m_N"),alpha = 0.3,  linetype = 3)+
  ggtitle(paste("ASV Accumulation Curve: ", marker,sep=""))+
  xlab("Samples")+
  ylab("ASVs")+
  labs(color = "depth_bin", fill = "depth_bin") +
  theme(panel.background = element_rect(fill="white"),
        panel.border = element_rect(colour = "black", fill=NA, size=1.6),
        axis.text = element_text(size=12),
        axis.title = element_text(size=13),
        #legend.position = "none",
        plot.title = element_text(size = 12))

gg_ASV.accum
filename = paste(plot_directory, marker,'_ASV_accumulation_curve_random_depth_bin_N.png',sep="")
ggsave(filename,gg_ASV.accum,width = 5, height = 5)

gg_ASV.accum <- ggplot()+
  geom_line(data = ASV.accum.df_100m_D, aes(x = samples, y = richness, color = "100m_D"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_100m_D,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "100m_D",fill = "100m_D"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_300m_D, aes(x = samples, y = richness, color = "300m_D"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_300m_D,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "300m_D",fill = "300m_D"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_700m_D, aes(x = samples, y = richness, color = "700m_D"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_700m_D,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "700m_D",fill = "700m_D"),alpha = 0.3,  linetype = 3)+
  ggtitle(paste("ASV Accumulation Curve: ", marker,sep=""))+
  xlab("Samples")+
  ylab("ASVs")+
  labs(color = "depth_bin", fill = "depth_bin") +
  theme(panel.background = element_rect(fill="white"),
        panel.border = element_rect(colour = "black", fill=NA, size=1.6),
        axis.text = element_text(size=12),
        axis.title = element_text(size=13),
        #legend.position = "none",
        plot.title = element_text(size = 12))

gg_ASV.accum
filename = paste(plot_directory, marker,'_ASV_accumulation_curve_random_depth_bin_D.png',sep="")
ggsave(filename,gg_ASV.accum,width = 5, height = 5)


# together night and day:

gg_ASV.accum <- ggplot()+
  geom_line(data = ASV.accum.df_100m_D, aes(x = samples, y = richness, color = "100m_D"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_100m_D,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "100m_D",fill = "100m_D"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_300m_D, aes(x = samples, y = richness, color = "300m_D"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_300m_D,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "300m_D",fill = "300m_D"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_700m_D, aes(x = samples, y = richness, color = "700m_D"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_700m_D,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "700m_D",fill = "700m_D"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_100m_N, aes(x = samples, y = richness, color = "100m_N"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_100m_N,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "100m_N",fill = "100m_N"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_300m_N, aes(x = samples, y = richness, color = "300m_N"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_300m_N,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "300m_N",fill = "300m_N"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_700m_N, aes(x = samples, y = richness, color = "700m_N"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_700m_N,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "700m_N",fill = "700m_N"),alpha = 0.3,  linetype = 3)+
  ggtitle(paste("ASV Accumulation Curve: ", marker,sep=""))+
  xlab("Samples")+
  ylab("ASVs")+
  labs(color = "depth_bin", fill = "depth_bin") +
  theme(panel.background = element_rect(fill="white"),
        panel.border = element_rect(colour = "black", fill=NA, size=1.6),
        axis.text = element_text(size=12),
        axis.title = element_text(size=13),
        #legend.position = "none",
        plot.title = element_text(size = 12))

gg_ASV.accum
filename = paste(plot_directory, marker,'_ASV_accumulation_curve_random_depth_bin_D_N.png',sep="")
ggsave(filename,gg_ASV.accum,width = 5, height = 5)

### Species-level ------------------------

# Merge by species level
phylo_obj_100m_N_sp <- tax_glom(phylo_obj_100m_N,taxrank=rank_names(phylo_obj_100m_N)[7], NArm = FALSE)
phylo_obj_100m_D_sp <- tax_glom(phylo_obj_100m_D,taxrank=rank_names(phylo_obj_100m_D)[7], NArm = FALSE)
phylo_obj_300m_N_sp <- tax_glom(phylo_obj_300m_N,taxrank=rank_names(phylo_obj_300m_N)[7], NArm = FALSE)
phylo_obj_300m_D_sp <- tax_glom(phylo_obj_300m_D,taxrank=rank_names(phylo_obj_300m_D)[7], NArm = FALSE)
phylo_obj_700m_N_sp <- tax_glom(phylo_obj_700m_N,taxrank=rank_names(phylo_obj_700m_N)[7], NArm = FALSE)
phylo_obj_700m_D_sp <- tax_glom(phylo_obj_700m_D,taxrank=rank_names(phylo_obj_700m_D)[7], NArm = FALSE)


# 100m
ASV.accum <- specaccum(t(otu_table(phylo_obj_100m_N_sp)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_100m_N_sp <- data.frame(samples,richness,sd)

ASV.accum <- specaccum(t(otu_table(phylo_obj_100m_D_sp)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_100m_D_sp <- data.frame(samples,richness,sd)


# 300m
ASV.accum <- specaccum(t(otu_table(phylo_obj_300m_N_sp)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_300m_N_sp <- data.frame(samples,richness,sd)

ASV.accum <- specaccum(t(otu_table(phylo_obj_300m_D_sp)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_300m_D_sp <- data.frame(samples,richness,sd)


# 700m
ASV.accum <- specaccum(t(otu_table(phylo_obj_700m_N_sp)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_700m_N_sp <- data.frame(samples,richness,sd)
ASV.accum <- specaccum(t(otu_table(phylo_obj_700m_D_sp)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_700m_D_sp <- data.frame(samples,richness,sd)


# look all together:
gg_ASV.accum <- ggplot()+
  geom_line(data = ASV.accum.df_100m_D_sp, aes(x = samples, y = richness, color = "100m_D_sp"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_100m_D_sp,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "100m_D_sp",fill = "100m_D_sp"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_300m_D_sp, aes(x = samples, y = richness, color = "300m_D_sp"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_300m_D_sp,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "300m_D_sp",fill = "300m_D_sp"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_700m_D_sp, aes(x = samples, y = richness, color = "700m_D_sp"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_700m_D_sp,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "700m_D_sp",fill = "700m_D_sp"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_100m_N_sp, aes(x = samples, y = richness, color = "100m_N_sp"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_100m_N_sp,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "100m_N_sp",fill = "100m_N_sp"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_300m_N_sp, aes(x = samples, y = richness, color = "300m_N_sp"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_300m_N_sp,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "300m_N_sp",fill = "300m_N_sp"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_700m_N_sp, aes(x = samples, y = richness, color = "700m_N_sp"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_700m_N_sp,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "700m_N_sp",fill = "700m_N_sp"),alpha = 0.3,  linetype = 3)+
  ggtitle(paste("Species Accumulation Curve: ", marker,sep=""))+
  xlab("Samples")+
  ylab("ASVs")+
  labs(color = "depth_bin", fill = "depth_bin") +
  theme(panel.background = element_rect(fill="white"),
        panel.border = element_rect(colour = "black", fill=NA, size=1.6),
        axis.text = element_text(size=12),
        axis.title = element_text(size=13),
        #legend.position = "none",
        plot.title = element_text(size = 12))

gg_ASV.accum
filename = paste(plot_directory, marker,'_ASV_accumulation_curve_random_D_spepth_bin_D_N_sp.png',sep="")
ggsave(filename,gg_ASV.accum,width = 5, height = 5)


## by plate ----------------------------
# BT, CE
# JJ, RR

phylo_obj_100m_TD <- subset_samples(phylo_obj,depth <=100 & PlateID %in% c('JJ', 'RR'))
phylo_obj_100m_SF <- subset_samples(phylo_obj,depth <=100 & PlateID %in% c('BT', 'CE'))
phylo_obj_300m_TD <- subset_samples(phylo_obj,depth <=300 & depth >100 & PlateID %in% c('JJ', 'RR'))
phylo_obj_300m_SF <- subset_samples(phylo_obj,depth <=300 & depth >100 & PlateID %in% c('BT', 'CE'))

# 100m
ASV.accum <- specaccum(t(otu_table(phylo_obj_100m_TD)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_100m_TD <- data.frame(samples,richness,sd)

ASV.accum <- specaccum(t(otu_table(phylo_obj_100m_SF)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_100m_SF <- data.frame(samples,richness,sd)


# 300m
ASV.accum <- specaccum(t(otu_table(phylo_obj_300m_TD)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_300m_TD <- data.frame(samples,richness,sd)

ASV.accum <- specaccum(t(otu_table(phylo_obj_300m_SF)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_300m_SF <- data.frame(samples,richness,sd)


# look all together:
gg_ASV.accum <- ggplot()+
  geom_line(data = ASV.accum.df_100m_TD, aes(x = samples, y = richness, color = "100m_TD"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_100m_TD,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "100m_TD",fill = "100m_TD"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_300m_TD, aes(x = samples, y = richness, color = "300m_TD"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_300m_TD,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "300m_TD",fill = "300m_TD"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_100m_SF, aes(x = samples, y = richness, color = "100m_SF"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_100m_SF,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "100m_SF",fill = "100m_SF"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_300m_SF, aes(x = samples, y = richness, color = "300m_SF"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_300m_SF,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "300m_SF",fill = "300m_SF"),alpha = 0.3,  linetype = 3)+
  ggtitle(paste("ASV Accumulation Curve: ", marker,sep=""))+
  xlab("Samples")+
  ylab("ASVs")+
  labs(color = "depth_bin", fill = "depth_bin") +
  theme(panel.background = element_rect(fill="white"),
        panel.border = element_rect(colour = "black", fill=NA, size=1.6),
        axis.text = element_text(size=12),
        axis.title = element_text(size=13),
        #legend.position = "none",
        plot.title = element_text(size = 12))

gg_ASV.accum
filename = paste(plot_directory, marker,'_ASV_accumulation_curve_random_byplate.png',sep="")
ggsave(filename,gg_ASV.accum,width = 5, height = 5)


## by plate and species --------------
# Merge by species level
phylo_obj_100m_TD_sp <- tax_glom(phylo_obj_100m_TD,taxrank=rank_names(phylo_obj_100m_TD)[7], NArm = FALSE)
phylo_obj_100m_SF_sp <- tax_glom(phylo_obj_100m_SF,taxrank=rank_names(phylo_obj_100m_SF)[7], NArm = FALSE)
phylo_obj_300m_TD_sp <- tax_glom(phylo_obj_300m_TD,taxrank=rank_names(phylo_obj_300m_TD)[7], NArm = FALSE)
phylo_obj_300m_SF_sp <- tax_glom(phylo_obj_300m_SF,taxrank=rank_names(phylo_obj_300m_SF)[7], NArm = FALSE)

# 100m
ASV.accum <- specaccum(t(otu_table(phylo_obj_100m_TD_sp)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_100m_TD_sp <- data.frame(samples,richness,sd)

ASV.accum <- specaccum(t(otu_table(phylo_obj_100m_SF_sp)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_100m_SF_sp <- data.frame(samples,richness,sd)


# 300m
ASV.accum <- specaccum(t(otu_table(phylo_obj_300m_TD_sp)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_300m_TD_sp <- data.frame(samples,richness,sd)

ASV.accum <- specaccum(t(otu_table(phylo_obj_300m_SF_sp)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_300m_SF_sp <- data.frame(samples,richness,sd)

# plot 
# look all together:
gg_ASV.accum <- ggplot()+
  geom_line(data = ASV.accum.df_100m_TD_sp, aes(x = samples, y = richness, color = "100m_TD_sp"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_100m_TD_sp,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "100m_TD_sp",fill = "100m_TD_sp"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_300m_TD_sp, aes(x = samples, y = richness, color = "300m_TD_sp"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_300m_TD_sp,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "300m_TD_sp",fill = "300m_TD_sp"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_100m_SF_sp, aes(x = samples, y = richness, color = "100m_SF_sp"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_100m_SF_sp,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "100m_SF_sp",fill = "100m_SF_sp"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_300m_SF_sp, aes(x = samples, y = richness, color = "300m_SF_sp"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_300m_SF_sp,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "300m_SF_sp",fill = "300m_SF_sp"),alpha = 0.3,  linetype = 3)+
  ggtitle(paste("Species Accumulation Curve: ", marker,sep=""))+
  xlab("Samples")+
  ylab("Species")+
  labs(color = "depth_bin", fill = "depth_bin") +
  theme(panel.background = element_rect(fill="white"),
        panel.border = element_rect(colour = "black", fill=NA, size=1.6),
        axis.text = element_text(size=12),
        axis.title = element_text(size=13),
        #legend.position = "none",
        plot.title = element_text(size = 12))

gg_ASV.accum
filename = paste(plot_directory, marker,'_Species_accumulation_curve_random_byplate.png',sep="")
ggsave(filename,gg_ASV.accum,width = 5, height = 5)

## Look at only TD data -------------------

# first at ASV level, split out day and night

# try splitting out day/night:

phylo_obj_100m_N <- subset_samples(phylo_obj,depth <=100 & diel == 'night' & PlateID %in% c('JJ', 'RR'))
phylo_obj_100m_D <- subset_samples(phylo_obj,depth <=100 & diel == 'day' & PlateID %in% c('JJ', 'RR'))
phylo_obj_300m_N <- subset_samples(phylo_obj,depth <=300 & depth >100 & diel == 'night' & PlateID %in% c('JJ', 'RR'))
phylo_obj_300m_D <- subset_samples(phylo_obj,depth <=300 & depth >100 & diel == 'day' & PlateID %in% c('JJ', 'RR'))
phylo_obj_700m_N <- subset_samples(phylo_obj,depth >300 & depth <=700 & diel == 'night' & PlateID %in% c('JJ', 'RR'))
phylo_obj_700m_D <- subset_samples(phylo_obj,depth >300 & depth <=700 & diel == 'day' & PlateID %in% c('JJ', 'RR'))


# 100m
ASV.accum <- specaccum(t(otu_table(phylo_obj_100m_N)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_100m_N <- data.frame(samples,richness,sd)

ASV.accum <- specaccum(t(otu_table(phylo_obj_100m_D)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_100m_D <- data.frame(samples,richness,sd)


# 300m
ASV.accum <- specaccum(t(otu_table(phylo_obj_300m_N)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_300m_N <- data.frame(samples,richness,sd)

ASV.accum <- specaccum(t(otu_table(phylo_obj_300m_D)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_300m_D <- data.frame(samples,richness,sd)


# 700m
ASV.accum <- specaccum(t(otu_table(phylo_obj_700m_N)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_700m_N <- data.frame(samples,richness,sd)
ASV.accum <- specaccum(t(otu_table(phylo_obj_700m_D)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_700m_D <- data.frame(samples,richness,sd)

# Plot all together:

gg_ASV.accum <- ggplot()+
  geom_line(data = ASV.accum.df_100m_N, aes(x = samples, y = richness, color = "100m_N"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_100m_N,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "100m_N",fill = "100m_N"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_300m_N, aes(x = samples, y = richness, color = "300m_N"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_300m_N,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "300m_N",fill = "300m_N"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_700m_N, aes(x = samples, y = richness, color = "700m_N"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_700m_N,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "700m_N",fill = "700m_N"),alpha = 0.3,  linetype = 3)+
  ggtitle(paste("ASV Accumulation Curve: ", marker,sep=""))+
  xlab("Samples")+
  ylab("ASVs")+
  labs(color = "depth_bin", fill = "depth_bin") +
  theme(panel.background = element_rect(fill="white"),
        panel.border = element_rect(colour = "black", fill=NA, size=1.6),
        axis.text = element_text(size=12),
        axis.title = element_text(size=13),
        #legend.position = "none",
        plot.title = element_text(size = 12))

gg_ASV.accum
filename = paste(plot_directory, marker,'_ASV_accumulation_curve_random_depth_bin_N_TD.png',sep="")
ggsave(filename,gg_ASV.accum,width = 5, height = 5)

gg_ASV.accum <- ggplot()+
  geom_line(data = ASV.accum.df_100m_D, aes(x = samples, y = richness, color = "100m_D"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_100m_D,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "100m_D",fill = "100m_D"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_300m_D, aes(x = samples, y = richness, color = "300m_D"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_300m_D,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "300m_D",fill = "300m_D"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_700m_D, aes(x = samples, y = richness, color = "700m_D"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_700m_D,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "700m_D",fill = "700m_D"),alpha = 0.3,  linetype = 3)+
  ggtitle(paste("ASV Accumulation Curve: ", marker,sep=""))+
  xlab("Samples")+
  ylab("ASVs")+
  labs(color = "depth_bin", fill = "depth_bin") +
  theme(panel.background = element_rect(fill="white"),
        panel.border = element_rect(colour = "black", fill=NA, size=1.6),
        axis.text = element_text(size=12),
        axis.title = element_text(size=13),
        #legend.position = "none",
        plot.title = element_text(size = 12))

gg_ASV.accum
filename = paste(plot_directory, marker,'_ASV_accumulation_curve_random_depth_bin_D_TD.png',sep="")
ggsave(filename,gg_ASV.accum,width = 5, height = 5)


# together night and day:

gg_ASV.accum <- ggplot()+
  geom_line(data = ASV.accum.df_100m_D, aes(x = samples, y = richness, color = "100m_D"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_100m_D,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "100m_D",fill = "100m_D"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_300m_D, aes(x = samples, y = richness, color = "300m_D"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_300m_D,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "300m_D",fill = "300m_D"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_700m_D, aes(x = samples, y = richness, color = "700m_D"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_700m_D,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "700m_D",fill = "700m_D"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_100m_N, aes(x = samples, y = richness, color = "100m_N"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_100m_N,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "100m_N",fill = "100m_N"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_300m_N, aes(x = samples, y = richness, color = "300m_N"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_300m_N,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "300m_N",fill = "300m_N"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_700m_N, aes(x = samples, y = richness, color = "700m_N"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_700m_N,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "700m_N",fill = "700m_N"),alpha = 0.3,  linetype = 3)+
  ggtitle(paste("ASV Accumulation Curve: ", marker,sep=""))+
  xlab("Samples")+
  ylab("ASVs")+
  labs(color = "depth_bin", fill = "depth_bin") +
  theme(panel.background = element_rect(fill="white"),
        panel.border = element_rect(colour = "black", fill=NA, size=1.6),
        axis.text = element_text(size=12),
        axis.title = element_text(size=13),
        #legend.position = "none",
        plot.title = element_text(size = 12))

gg_ASV.accum
filename = paste(plot_directory, marker,'_ASV_accumulation_curve_random_depth_bin_D_N_TD.png',sep="")
ggsave(filename,gg_ASV.accum,width = 5, height = 5)


## Now by species, TD only -----------------

# Merge by species level
phylo_obj_100m_N_sp <- tax_glom(phylo_obj_100m_N,taxrank=rank_names(phylo_obj_100m_N)[7], NArm = FALSE)
phylo_obj_100m_D_sp <- tax_glom(phylo_obj_100m_D,taxrank=rank_names(phylo_obj_100m_D)[7], NArm = FALSE)
phylo_obj_300m_N_sp <- tax_glom(phylo_obj_300m_N,taxrank=rank_names(phylo_obj_300m_N)[7], NArm = FALSE)
phylo_obj_300m_D_sp <- tax_glom(phylo_obj_300m_D,taxrank=rank_names(phylo_obj_300m_D)[7], NArm = FALSE)
phylo_obj_700m_N_sp <- tax_glom(phylo_obj_700m_N,taxrank=rank_names(phylo_obj_700m_N)[7], NArm = FALSE)
phylo_obj_700m_D_sp <- tax_glom(phylo_obj_700m_D,taxrank=rank_names(phylo_obj_700m_D)[7], NArm = FALSE)


# 100m
ASV.accum <- specaccum(t(otu_table(phylo_obj_100m_N_sp)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_100m_N_sp <- data.frame(samples,richness,sd)

ASV.accum <- specaccum(t(otu_table(phylo_obj_100m_D_sp)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_100m_D_sp <- data.frame(samples,richness,sd)


# 300m
ASV.accum <- specaccum(t(otu_table(phylo_obj_300m_N_sp)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_300m_N_sp <- data.frame(samples,richness,sd)

ASV.accum <- specaccum(t(otu_table(phylo_obj_300m_D_sp)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_300m_D_sp <- data.frame(samples,richness,sd)


# 700m
ASV.accum <- specaccum(t(otu_table(phylo_obj_700m_N_sp)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_700m_N_sp <- data.frame(samples,richness,sd)
ASV.accum <- specaccum(t(otu_table(phylo_obj_700m_D_sp)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_700m_D_sp <- data.frame(samples,richness,sd)


# look all together:
gg_ASV.accum <- ggplot()+
  geom_line(data = ASV.accum.df_100m_D_sp, aes(x = samples, y = richness, color = "100m_D_sp"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_100m_D_sp,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "100m_D_sp",fill = "100m_D_sp"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_300m_D_sp, aes(x = samples, y = richness, color = "300m_D_sp"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_300m_D_sp,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "300m_D_sp",fill = "300m_D_sp"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_700m_D_sp, aes(x = samples, y = richness, color = "700m_D_sp"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_700m_D_sp,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "700m_D_sp",fill = "700m_D_sp"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_100m_N_sp, aes(x = samples, y = richness, color = "100m_N_sp"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_100m_N_sp,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "100m_N_sp",fill = "100m_N_sp"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_300m_N_sp, aes(x = samples, y = richness, color = "300m_N_sp"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_300m_N_sp,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "300m_N_sp",fill = "300m_N_sp"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_700m_N_sp, aes(x = samples, y = richness, color = "700m_N_sp"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_700m_N_sp,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "700m_N_sp",fill = "700m_N_sp"),alpha = 0.3,  linetype = 3)+
  ggtitle(paste("Species Accumulation Curve: ", marker,sep=""))+
  xlab("Samples")+
  ylab("ASVs")+
  labs(color = "depth_bin", fill = "depth_bin") +
  theme(panel.background = element_rect(fill="white"),
        panel.border = element_rect(colour = "black", fill=NA, size=1.6),
        axis.text = element_text(size=12),
        axis.title = element_text(size=13),
        #legend.position = "none",
        plot.title = element_text(size = 12))

gg_ASV.accum
filename = paste(plot_directory, marker,'_ASV_accumulation_curve_random_D_spepth_bin_D_N_sp_TD.png',sep="")
ggsave(filename,gg_ASV.accum,width = 5, height = 5)

## Now by genus, TD only -----------------

# Merge by genus level
phylo_obj_100m_N_sp <- tax_glom(phylo_obj_100m_N,taxrank=rank_names(phylo_obj_100m_N)[6], NArm = FALSE)
phylo_obj_100m_D_sp <- tax_glom(phylo_obj_100m_D,taxrank=rank_names(phylo_obj_100m_D)[6], NArm = FALSE)
phylo_obj_300m_N_sp <- tax_glom(phylo_obj_300m_N,taxrank=rank_names(phylo_obj_300m_N)[6], NArm = FALSE)
phylo_obj_300m_D_sp <- tax_glom(phylo_obj_300m_D,taxrank=rank_names(phylo_obj_300m_D)[6], NArm = FALSE)
phylo_obj_700m_N_sp <- tax_glom(phylo_obj_700m_N,taxrank=rank_names(phylo_obj_700m_N)[6], NArm = FALSE)
phylo_obj_700m_D_sp <- tax_glom(phylo_obj_700m_D,taxrank=rank_names(phylo_obj_700m_D)[6], NArm = FALSE)


# 100m
ASV.accum <- specaccum(t(otu_table(phylo_obj_100m_N_sp)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_100m_N_sp <- data.frame(samples,richness,sd)

ASV.accum <- specaccum(t(otu_table(phylo_obj_100m_D_sp)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_100m_D_sp <- data.frame(samples,richness,sd)


# 300m
ASV.accum <- specaccum(t(otu_table(phylo_obj_300m_N_sp)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_300m_N_sp <- data.frame(samples,richness,sd)

ASV.accum <- specaccum(t(otu_table(phylo_obj_300m_D_sp)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_300m_D_sp <- data.frame(samples,richness,sd)


# 700m
ASV.accum <- specaccum(t(otu_table(phylo_obj_700m_N_sp)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_700m_N_sp <- data.frame(samples,richness,sd)
ASV.accum <- specaccum(t(otu_table(phylo_obj_700m_D_sp)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_700m_D_sp <- data.frame(samples,richness,sd)


# look all together:
gg_ASV.accum <- ggplot()+
  geom_line(data = ASV.accum.df_100m_D_sp, aes(x = samples, y = richness, color = "100m_D_sp"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_100m_D_sp,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "100m_D_sp",fill = "100m_D_sp"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_300m_D_sp, aes(x = samples, y = richness, color = "300m_D_sp"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_300m_D_sp,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "300m_D_sp",fill = "300m_D_sp"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_700m_D_sp, aes(x = samples, y = richness, color = "700m_D_sp"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_700m_D_sp,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "700m_D_sp",fill = "700m_D_sp"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_100m_N_sp, aes(x = samples, y = richness, color = "100m_N_sp"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_100m_N_sp,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "100m_N_sp",fill = "100m_N_sp"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_300m_N_sp, aes(x = samples, y = richness, color = "300m_N_sp"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_300m_N_sp,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "300m_N_sp",fill = "300m_N_sp"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_700m_N_sp, aes(x = samples, y = richness, color = "700m_N_sp"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_700m_N_sp,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "700m_N_sp",fill = "700m_N_sp"),alpha = 0.3,  linetype = 3)+
  ggtitle(paste("Species Accumulation Curve: ", marker,sep=""))+
  xlab("Samples")+
  ylab("Genera")+
  labs(color = "depth_bin", fill = "depth_bin") +
  theme(panel.background = element_rect(fill="white"),
        panel.border = element_rect(colour = "black", fill=NA, size=1.6),
        axis.text = element_text(size=12),
        axis.title = element_text(size=13),
        #legend.position = "none",
        plot.title = element_text(size = 12))

gg_ASV.accum
filename = paste(plot_directory, marker,'_ASV_accumulation_curve_random_D_spepth_bin_D_N_genus_TD.png',sep="")
ggsave(filename,gg_ASV.accum,width = 5, height = 5)

## Look at only SF data -------------------

# first at ASV level, split out day and night

# try splitting out day/night:

phylo_obj_100m_N <- subset_samples(phylo_obj,depth <=100 & diel == 'night' & PlateID %in% c('CE', 'BT'))
phylo_obj_100m_D <- subset_samples(phylo_obj,depth <=100 & diel == 'day' & PlateID %in% c('CE', 'BT'))
phylo_obj_300m_N <- subset_samples(phylo_obj,depth <=300 & depth >100 & diel == 'night' & PlateID %in% c('CE', 'BT'))
phylo_obj_300m_D <- subset_samples(phylo_obj,depth <=300 & depth >100 & diel == 'day' & PlateID %in% c('CE', 'BT'))
# phylo_obj_700m_N <- subset_samples(phylo_obj,depth >300 & depth <=700 & diel == 'night' & PlateID %in% c('CE', 'BT'))
# phylo_obj_700m_D <- subset_samples(phylo_obj,depth >300 & depth <=700 & diel == 'day' & PlateID %in% c('CE', 'BT'))


# 100m
ASV.accum <- specaccum(t(otu_table(phylo_obj_100m_N)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_100m_N <- data.frame(samples,richness,sd)

ASV.accum <- specaccum(t(otu_table(phylo_obj_100m_D)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_100m_D <- data.frame(samples,richness,sd)


# 300m
ASV.accum <- specaccum(t(otu_table(phylo_obj_300m_N)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_300m_N <- data.frame(samples,richness,sd)

ASV.accum <- specaccum(t(otu_table(phylo_obj_300m_D)),method = "random",permutations = 20)
samples <- ASV.accum$sites
richness <- ASV.accum$richness
sd <- ASV.accum$sd
ASV.accum.df_300m_D <- data.frame(samples,richness,sd)


# Plot all together:


gg_ASV.accum <- ggplot()+
  geom_line(data = ASV.accum.df_100m_D, aes(x = samples, y = richness, color = "100m_D"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_100m_D,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "100m_D",fill = "100m_D"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_300m_D, aes(x = samples, y = richness, color = "300m_D"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_300m_D,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "300m_D",fill = "300m_D"),alpha = 0.3,  linetype = 3)+
  #geom_line(data = ASV.accum.df_700m_D, aes(x = samples, y = richness, color = "700m_D"), size = 0.6)+
  #geom_ribbon(data = ASV.accum.df_700m_D,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "700m_D",fill = "700m_D"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_100m_N, aes(x = samples, y = richness, color = "100m_N"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_100m_N,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "100m_N",fill = "100m_N"),alpha = 0.3,  linetype = 3)+
  geom_line(data = ASV.accum.df_300m_N, aes(x = samples, y = richness, color = "300m_N"), size = 0.6)+
  geom_ribbon(data = ASV.accum.df_300m_N,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "300m_N",fill = "300m_N"),alpha = 0.3,  linetype = 3)+
  #geom_line(data = ASV.accum.df_700m_N, aes(x = samples, y = richness, color = "700m_N"), size = 0.6)+
  #geom_ribbon(data = ASV.accum.df_700m_N,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "700m_N",fill = "700m_N"),alpha = 0.3,  linetype = 3)+
  ggtitle(paste("ASV Accumulation Curve: ", marker,sep=""))+
  xlab("Samples")+
  ylab("ASVs")+
  labs(color = "depth_bin", fill = "depth_bin") +
  theme(panel.background = element_rect(fill="white"),
        panel.border = element_rect(colour = "black", fill=NA, size=1.6),
        axis.text = element_text(size=12),
        axis.title = element_text(size=13),
        #legend.position = "none",
        plot.title = element_text(size = 12))

gg_ASV.accum
filename = paste(plot_directory, marker,'_ASV_accumulation_curve_random_depth_bin_D_N_SF.png',sep="")
ggsave(filename,gg_ASV.accum,width = 5, height = 5)



# Look at Diversity Metrics -----------------------
# oBiom_r
oBiom_r_100m <- subset_samples(oBiom_r,depth <=100 & PlateID %in% c('JJ','RR'))
#phylo_obj_100m_D <- subset_samples(oBiom_r,depth <=100 & diel == 'day')
oBiom_r_300m <- subset_samples(oBiom_r,depth <=300 & depth >100)
#phylo_obj_300m_D <- subset_samples(oBiom_r,depth <=300 & depth >100 & diel == 'day')


p_oBiom <- plot_richness(oBiom_r_100m,x="diel", measures=c("Shannon", "Chao1", "Simpson"), nrow=1, color='diel') +
  #facet_grid(.~diel)+
  theme(text = element_text(size=16), strip.text.x = element_text(size = 16), axis.text = element_text(size = rel(1), colour = "black")) +
  xlab("Plate") + 
  ggtitle(paste("Community alpha diversity: ",marker,sep=""))+theme_bw() +scale_fill_brewer(palette = "Spectral")

p_oBiom + geom_boxplot(data=p_oBiom$data, aes(x=diel, y=value), color='black', fill= 'grey',alpha=0.4) + 
  scale_fill_brewer(palette = "Spectral")
filename = paste(directory, prefix,'_',marker,'_diversity_month.png', sep='')
print(filename)
ggsave(filename, width = 35, height = 10, units = "cm", dpi=300)

sample_data(oBiom_r)$year_char <- sample_data(oBiom_r)$year
sample_data(oBiom_r)$year_char <- as.character(sample_data(oBiom_r)$year_char)

p_oBiom <- plot_richness(oBiom_r,x="year_char", measures=c("Shannon", "Chao1", "Simpson"), nrow=1, color='month') +
  theme(text = element_text(size=16), strip.text.x = element_text(size = 16), axis.text = element_text(size = rel(1), colour = "black")) +
  xlab("Year") + 
  ggtitle(paste("Community alpha diversity: ",marker,sep=""))+theme_bw() +scale_fill_brewer(palette = "Spectral")

p_oBiom + geom_boxplot(data=p_oBiom$data, aes(x=year_char, y=value, color=NULL), fill= 'grey',alpha=0.4) + scale_fill_brewer(palette = "Spectral")
filename = paste(directory, prefix,'_',marker,'_diversity_year.png', sep='')
print(filename)
ggsave(filename, width = 35, height = 10, units = "cm", dpi=300)












# Which species have most ASVs ---------------

# phyloseq only merges by one taxonomic level
# could get around this by creating new rank merging multiple levels

# only TD here:
df <- potu.c %>%
  left_join(tax.c) %>%
  left_join(meta %>% select(SampleID, depth, PlateID, diel, depth_bin2)) %>%
  filter(PlateID %in% c('JJ', 'RR')) %>%
  filter(diel %in% c('night', 'day')) %>%
  filter(reads >0) %>%
  mutate(count=1) %>%
  #group_by(Species, SampleID) %>%
  group_by(Genus, SampleID) %>%
  mutate(sum_count = sum(count)) %>%
  ungroup() %>%
  distinct(SampleID, Genus, sum_count, depth, PlateID, diel, depth_bin2)


p <- df %>%
  filter(depth <=100) %>%
  #filter(diel == 'night') %>%
  arrange(-sum_count) %>%
  #filter(Species == 'Engraulis mordax') %>%
  ggplot(aes(x=Genus, y=sum_count)) +
  #geom_point()
  geom_boxplot(aes(color=diel)) +
  #facet_grid(diel~.) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

p





# Start Loop over Markers -------------------------------------------------

# Loop over script for each maker
#pcs <- c("PC1", "PC2", "PC3")
#markers <- c("12S","COI","18S","12SnoCL", "COInoH")
#markers <- c("COInoH")
#markers <- c("COI")
markers <- c("12S")
#markers <- c("18S")

for (val in markers) {
  marker = sym(val)
  
# Import Data -------------------------------------------------------------
  #data_directory = "Data/Filtered_Seq_Data/"
  asv_file = paste(data_directory,prefix,"_",marker,"_asv_filtered.csv", sep='')
  print(asv_file)
  taxa_file = paste(data_directory,prefix,"_",marker,"_taxa_filtered.csv", sep='')
  print(taxa_file)
  meta_file = paste(data_directory,prefix,"_",marker,"_meta_filtered.csv", sep='')
  print(meta_file)
  phylo_obj <- merge_phyloseq(otu_table(as.matrix(read.csv(file = asv_file, row.names = 1,check.names = FALSE)),taxa_are_rows = TRUE),
                              tax_table(as.matrix(read.csv(file = taxa_file, row.names = 1))),
                              sample_data(read.csv(file = meta_file, row.names = 1)))
  phylo_obj

# Date Handling -----------------------------------------------------------
  sample_data(phylo_obj)$DATE_TIME <- as.Date(sample_data(phylo_obj)$SAMPLING_date_time , "%Y-%m-%d %H:%M:%S")
  sample_data(phylo_obj)$month <- format(sample_data(phylo_obj)$DATE_TIME , "%m")
  sample_data(phylo_obj)$Year <- format(sample_data(phylo_obj)$DATE_TIME , "%Y")
  sample_data(phylo_obj)$md <- format(sample_data(phylo_obj)$DATE_TIME , "%m/%d")
  #jDay
  sample_data(phylo_obj)$jday <- format(sample_data(phylo_obj)$DATE_TIME , "%j")
  sample_data(phylo_obj)$month_char <- sample_data(phylo_obj)$month
  sample_data(phylo_obj)$month <- as.integer(sample_data(phylo_obj)$month)
  #season
  sample_data(phylo_obj)$season[sample_data(phylo_obj)$month <=12] <- "Dec-Feb"
  sample_data(phylo_obj)$season[sample_data(phylo_obj)$month <=11] <-"Sep-Nov"
  sample_data(phylo_obj)$season[sample_data(phylo_obj)$month <=8] <- "June-Aug"
  sample_data(phylo_obj)$season[sample_data(phylo_obj)$month <=5] <- "April-May"
  sample_data(phylo_obj)$season[sample_data(phylo_obj)$month <=3] <- "Mar"
  sample_data(phylo_obj)$season[sample_data(phylo_obj)$month <=2] <- "Dec-Feb"
  sample_data(phylo_obj)$season[sample_data(phylo_obj)$month ==1] <- "Dec-Feb"
  sample_data(phylo_obj) <- transform(sample_data(phylo_obj), season = as.character(season))

# Create Tables -----------------------------------------------------------

  #create vegan tables
  vegan_matrix=vegan_otu(phylo_obj)
  otu_tab=otu_table(phylo_obj)
  tax_tab= tax_table(phylo_obj)
  samp_dat <- sample_data(phylo_obj)
  
# Rarefy ------------------------------------------------------------------

  print(min(sample_sums(phylo_obj)))
  print(max(sample_sums(phylo_obj)))
  print(mean(sample_sums(phylo_obj)))
  print(phylo_obj)
  # Remove samples with <500 reads (like DEICODE)
  oBiom_r = prune_samples(sample_sums(phylo_obj)>=500, phylo_obj)
  #set random seed for reproducibility later
  print(min(sample_sums(oBiom_r)))
  oBiom_r = rarefy_even_depth(oBiom_r, sample.size = min(sample_sums(oBiom_r)), rngseed = 678, replace = FALSE, trimOTUs = TRUE, verbose = TRUE)
  print(oBiom_r)
  
  #create matrices
  rvegan_matrix=vegan_otu(oBiom_r)
  rotu_tab=otu_table(oBiom_r)
  rtax_tab= tax_table(oBiom_r)
  rsamp_dat <- sample_data(oBiom_r)
  
  #save rarefied data
  #save to csv file
  file = paste(directory,marker,'_Rarefied_asv_table.csv', sep="")
  write.csv(rotu_tab, file)
  file = paste(directory,marker,'_Rarefied_taxa_table.csv', sep="")
  write.csv(rtax_tab, file)
  file = paste(directory,marker,'_Rarefied_meta_table.csv', sep="")
  write.csv(rsamp_dat, file)
  

# Accumulation Curves -----------------------------------------------------
  # want to group different stations on same plot
  
  # need to split up phyloseq objects by station:
  unique(sample_data(phylo_obj)$SAMPLING_station)
  phylo_obj_C1 <- subset_samples(phylo_obj,SAMPLING_station %in% c("C1", "c1"))
  phylo_obj_M1 <- subset_samples(phylo_obj,SAMPLING_station %in% c("Mooring1",  "mooring1",  "MOORING1" ,   "M1"   ,     "Mooring 1" , "moring1"))
  phylo_obj_M2 <- subset_samples(phylo_obj,SAMPLING_station %in% c("Mooring2" , "mooring2" , "MOORING2" , "Mooring 2"))
  
  ### ASV level
  # C1
  ASV.accum <- specaccum(t(otu_table(phylo_obj_C1)),method = "random",permutations = 20)
  samples <- ASV.accum$sites
  richness <- ASV.accum$richness
  sd <- ASV.accum$sd
  ASV.accum.df_C1 <- data.frame(samples,richness,sd)
  # M1
  ASV.accum <- specaccum(t(otu_table(phylo_obj_M1)),method = "random",permutations = 20)
  samples <- ASV.accum$sites
  richness <- ASV.accum$richness
  sd <- ASV.accum$sd
  ASV.accum.df_M1 <- data.frame(samples,richness,sd)
  # M2
  ASV.accum <- specaccum(t(otu_table(phylo_obj_M2)),method = "random",permutations = 20)
  samples <- ASV.accum$sites
  richness <- ASV.accum$richness
  sd <- ASV.accum$sd
  ASV.accum.df_M2 <- data.frame(samples,richness,sd)
  
  # Plot all together:
  
  gg_ASV.accum <- ggplot()+
    geom_line(data = ASV.accum.df_C1, aes(x = samples, y = richness, color = "C1"), size = 0.6)+
    geom_ribbon(data = ASV.accum.df_C1,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "C1",fill = "C1"),alpha = 0.3,  linetype = 3)+
    geom_line(data = ASV.accum.df_M1, aes(x = samples, y = richness, color = "M1"), size = 0.6)+
    geom_ribbon(data = ASV.accum.df_M1,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "M1",fill = "M1"),alpha = 0.3,  linetype = 3)+
    geom_line(data = ASV.accum.df_M2, aes(x = samples, y = richness, color = "M2"), size = 0.6)+
    geom_ribbon(data = ASV.accum.df_M2,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "M2",fill = "M2"),alpha = 0.3,  linetype = 3)+
    ggtitle(paste("ASV Accumulation Curve: ", marker,sep=""))+
    xlab("Samples")+
    ylab("ASVs")+
    labs(color = "Station", fill = "Station") +
    theme(panel.background = element_rect(fill="white"),
          panel.border = element_rect(colour = "black", fill=NA, size=1.6),
          axis.text = element_text(size=12),
          axis.title = element_text(size=13),
          #legend.position = "none",
          plot.title = element_text(size = 12))
  
  gg_ASV.accum
  filename = paste(directory, marker,'_ASV_accumulation_curve_random.png',sep="")
  ggsave(filename,gg_ASV.accum,width = 5, height = 5)

  ### Species-level

  # Merge by species level
  phylo_obj_sp_C1 <- tax_glom(phylo_obj_C1,taxrank=rank_names(phylo_obj_C1)[7], NArm = FALSE)
  ASV.accum <- specaccum(t(otu_table(phylo_obj_sp_C1)),method = "random",permutations = 20)
  samples <- ASV.accum$sites
  richness <- ASV.accum$richness
  sd <- ASV.accum$sd
  ASV.accum.df_C1 <- data.frame(samples,richness,sd)
  
  phylo_obj_sp_M1 <- tax_glom(phylo_obj_M1,taxrank=rank_names(phylo_obj_M1)[7], NArm = FALSE)
  ASV.accum <- specaccum(t(otu_table(phylo_obj_sp_M1)),method = "random",permutations = 20)
  samples <- ASV.accum$sites
  richness <- ASV.accum$richness
  sd <- ASV.accum$sd
  ASV.accum.df_M1 <- data.frame(samples,richness,sd)
  
  phylo_obj_sp_M2 <- tax_glom(phylo_obj_M2,taxrank=rank_names(phylo_obj_M2)[7], NArm = FALSE)
  ASV.accum <- specaccum(t(otu_table(phylo_obj_sp_M2)),method = "random",permutations = 20)
  samples <- ASV.accum$sites
  richness <- ASV.accum$richness
  sd <- ASV.accum$sd
  ASV.accum.df_M2 <- data.frame(samples,richness,sd)
  
  # Plot all together
  
  gg_ASV.accum <- ggplot(ASV.accum.df, aes(x = samples, y = richness))+
    geom_line(data = ASV.accum.df_C1, aes(x = samples, y = richness, color = "C1"), size = 0.6)+
    geom_ribbon(data = ASV.accum.df_C1,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "C1",fill = "C1"),alpha = 0.3,  linetype = 3)+
    geom_line(data = ASV.accum.df_M1, aes(x = samples, y = richness, color = "M1"), size = 0.6)+
    geom_ribbon(data = ASV.accum.df_M1,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "M1",fill = "M1"),alpha = 0.3,  linetype = 3)+
    geom_line(data = ASV.accum.df_M2, aes(x = samples, y = richness, color = "M2"), size = 0.6)+
    geom_ribbon(data = ASV.accum.df_M2,aes(x = samples, y = richness,ymin= richness - sd,ymax = richness + sd, color = "M2",fill = "M2"),alpha = 0.3,  linetype = 3)+
    ggtitle(paste("Species Accumulation Curve: ", marker,sep=""))+
    xlab("Samples")+
    ylab("Species")+
    labs(color = "Station", fill = "Station") +
    theme(panel.background = element_rect(fill="white"),
          panel.border = element_rect(colour = "black", fill=NA, size=1.6),
          axis.text = element_text(size=12),
          axis.title = element_text(size=13),
          #legend.position = "none",
          plot.title = element_text(size = 12))
  
  gg_ASV.accum
  filename = paste(directory, marker,'_Species_accumulation_curve_random.png',sep="")
  ggsave(filename,gg_ASV.accum,width = 5, height = 5)

  ### Genus-level

  # Merge 12S by genus level
  phylo_obj_sp <- tax_glom(phylo_obj,taxrank=rank_names(phylo_obj)[6], NArm = FALSE)
  ASV.accum <- specaccum(t(otu_table(phylo_obj_sp)),method = "random",permutations = 20)
  samples <- ASV.accum$sites
  richness <- ASV.accum$richness
  sd <- ASV.accum$sd
  ASV.accum.df <- data.frame(samples,richness,sd)
  
  gg_ASV.accum <- ggplot(ASV.accum.df, aes(x = samples, y = richness))+
    geom_line(aes(color = "red"), size = 0.6)+
    geom_ribbon(aes(ymin= ASV.accum$richness - ASV.accum$sd,ymax = ASV.accum$richness + ASV.accum$sd),alpha = 0.3, color = "firebrick3", linetype = 3, fill = "firebrick3")+
    ggtitle(paste("Genus Rarefaction Curve: ", marker,sep=""))+
    xlab("Samples")+
    ylab("Genera")+
    theme(panel.background = element_rect(fill="white"),
          panel.border = element_rect(colour = "black", fill=NA, size=1.6),
          axis.text = element_text(size=12),
          axis.title = element_text(size=13),
          legend.position = "none",
          plot.title = element_text(size = 12))
  
  gg_ASV.accum
  filename = paste(directory, marker,'_Genus_rarefaction_curve_random.png',sep="")
  ggsave(filename,gg_ASV.accum,width = 5, height = 5)
  
  ### Family-level
  
  # Merge by family level
  phylo_obj_sp <- tax_glom(phylo_obj,taxrank=rank_names(phylo_obj)[5], NArm = FALSE)
  ASV.accum <- specaccum(t(otu_table(phylo_obj_sp)),method = "random",permutations = 20)
  samples <- ASV.accum$sites
  richness <- ASV.accum$richness
  sd <- ASV.accum$sd
  ASV.accum.df <- data.frame(samples,richness,sd)
  
  gg_ASV.accum <- ggplot(ASV.accum.df, aes(x = samples, y = richness))+
    geom_line(aes(color = "red"), size = 0.6)+
    geom_ribbon(aes(ymin= ASV.accum$richness - ASV.accum$sd,ymax = ASV.accum$richness + ASV.accum$sd),alpha = 0.3, color = "firebrick3", linetype = 3, fill = "firebrick3")+
    ggtitle(paste("Family Rarefaction Curve: ", marker,sep=""))+
    xlab("Samples")+
    ylab("Families")+
    theme(panel.background = element_rect(fill="white"),
          panel.border = element_rect(colour = "black", fill=NA, size=1.6),
          axis.text = element_text(size=12),
          axis.title = element_text(size=13),
          legend.position = "none",
          plot.title = element_text(size = 12))
  
  gg_ASV.accum
  filename = paste(directory, marker,'_Family_rarefaction_curve_random.png',sep="")
  ggsave(filename,gg_ASV.accum,width = 5, height = 5)
  
  

  #ranacapa rarefaction curves
  p <- ggrare(phylo_obj, step = 1000, label = "year", color = "libraryID",
              plot = TRUE, parallel = FALSE, se = FALSE)
  p
  filename = paste(directory, prefix, '_',marker,'_Ranacapa_rarefaction_curve_libraryID.png', sep='')
  print(filename)
  ggsave(filename,height = 6, width =10, units = 'in')

# Diversity Plots ---------------------------------------------------------

  p_oBiom <- plot_richness(oBiom_r,x="month_char", measures=c("Shannon", "Chao1", "Simpson"), nrow=1, color='year') +
    theme(text = element_text(size=16), strip.text.x = element_text(size = 16), axis.text = element_text(size = rel(1), colour = "black")) +
    xlab("Month") + 
    ggtitle(paste("Community alpha diversity: ",marker,sep=""))+theme_bw() +scale_fill_brewer(palette = "Spectral")
  
  p_oBiom + geom_boxplot(data=p_oBiom$data, aes(x=month_char, y=value), color='black', fill= 'grey',alpha=0.4) + scale_fill_brewer(palette = "Spectral")
  filename = paste(directory, prefix,'_',marker,'_diversity_month.png', sep='')
  print(filename)
  ggsave(filename, width = 35, height = 10, units = "cm", dpi=300)
  
  sample_data(oBiom_r)$year_char <- sample_data(oBiom_r)$year
  sample_data(oBiom_r)$year_char <- as.character(sample_data(oBiom_r)$year_char)
  
  p_oBiom <- plot_richness(oBiom_r,x="year_char", measures=c("Shannon", "Chao1", "Simpson"), nrow=1, color='month') +
    theme(text = element_text(size=16), strip.text.x = element_text(size = 16), axis.text = element_text(size = rel(1), colour = "black")) +
    xlab("Year") + 
    ggtitle(paste("Community alpha diversity: ",marker,sep=""))+theme_bw() +scale_fill_brewer(palette = "Spectral")
  
  p_oBiom + geom_boxplot(data=p_oBiom$data, aes(x=year_char, y=value, color=NULL), fill= 'grey',alpha=0.4) + scale_fill_brewer(palette = "Spectral")
  filename = paste(directory, prefix,'_',marker,'_diversity_year.png', sep='')
  print(filename)
  ggsave(filename, width = 35, height = 10, units = "cm", dpi=300)
  
  

  

# Total ASVs --------------------------------------------------------------
  #library(UpSetR)
  
  #use rarefied datasets?
  
  #make tibble of lists of ASVs present in every year (IDs).
  #test <- 
  
  
  # 
  # # example of list input (list of named vectors)
  # listInput <- list(one = c(1, 2, 3, 5, 7, 8, 11, 12, 13), two = c(1, 2, 4, 5, 
  #                                                                  10), three = c(1, 5, 6, 7, 8, 9, 10, 12, 13))
  # upset(fromList(listInput), order.by = "freq")
  # 
  # # Plot
  # upset(fromExpression(input), 
  #       nintersects = 40, 
  #       nsets = 6, 
  #       order.by = "freq", 
  #       decreasing = T, 
  #       mb.ratio = c(0.6, 0.4),
  #       number.angles = 0, 
  #       text.scale = 1.1, 
  #       point.size = 2.8, 
  #       line.size = 1
  # )
  # 
  # 
  
# Test Diversity Significance ---------------------------------------------
  samp.c <- as.data.frame(samp_dat)
  samp.c$SampleID <-rownames(samp.c)
  
  
  diversity_measures = c("Chao1", "Shannon")
  metadata_measures = c("month_char", "Year", "season")
  
  rich = estimate_richness(oBiom_r, measures = diversity_measures)
  rich$SampleID <- row.names(rich)
  
  test <- as_tibble(rich) %>%
    mutate_at("SampleID", str_replace, "^X", "") %>%
    left_join(samp.c) %>%
    mutate(season = "Dec-Feb") %>% #create new column
    mutate(season = case_when(month<=11 & month >=9  ~"Sep-Nov",
                              TRUE ~ season)) %>%
    mutate(season = case_when(month<=8 & month >=6  ~"June-Aug",
                              TRUE ~ season)) %>%
    mutate(season = case_when(month<=5 & month >=3  ~"March-May",
                              TRUE ~ season))
    
    
    #left_join(samp.c)
  
  #plot season ASV richness grouped by year
  test$season
  test %>% ggplot(aes(y= Chao1, x=year_char, fill=year_char)) +geom_boxplot()+geom_point()+
    facet_wrap(~factor(season, levels=c('Dec-Feb','March-May','June-Aug','Sep-Nov')))
  
  test %>% ggplot(aes(y= Chao1, x=month_char, fill=season)) +geom_boxplot()+geom_point()
  
  test %>% ggplot(aes(y= Chao1, x=season, fill=year_char)) +geom_boxplot()+geom_point()
  
  
  
  
  
  for (y in diversity_measures) {
    div_var = sym(y)
    print(div_var)
    for (z in metadata_measures) {
      meta_var = sym(z)
      print(meta_var)
      #run test
      wilcox.observed <- pairwise.wilcox.test(rich$div_var, 
                                              sample_data(oBiom_r)$meta_var, 
                                              p.adjust.method = "BH")
      tab.observed <- wilcox.observed$p.value %>%
        as.data.frame() %>%
        tibble::rownames_to_column(var = "group1") %>%
        gather(key="group2", value="p.adj", -group1) %>%
        na.omit()
      
      filename = paste(directory, prefix,'_',marker,'_',div_var, '_', meta_var,'_wilcox.csv', sep='')
      print(filename)
      write.csv(tab.observed, filename)
  
    } #end metadata variable loop
  } #end diversity variable loop
  
  dist = phyloseq::distance(oBiom_r, method="bray")
  metadata <- data.frame(sample_data(oBiom_r))
  test.adonis <- adonis(dist ~ Year+season+month, data = metadata)
  test.adonis <- as.data.frame(test.adonis$aov.tab)
  test.adonis
  
  } #END for loop over markers
  
# Load Specific Data set -----------------------------------------

# Rarefied Data

# Choose Marker
marker = 'COI'
#make tibbles
asv_file = paste(directory,marker,'_Rarefied_asv_table.csv', sep="")
rotu_tab <- read_csv(asv_file) %>% rename_with(.cols = 1, ~"ASV")
taxa_file = paste(directory,marker,'_Rarefied_taxa_table.csv', sep="")
rtax_tab <- read_csv(taxa_file) %>% rename_with(.cols = 1, ~"ASV")
meta_file = paste(directory,marker,'_Rarefied_meta_table.csv', sep="")
rsamp_dat <- read_csv(meta_file) %>% rename_with(.cols = 1, ~"SampleID")

# Biom_r
oBiom_r <- merge_phyloseq(otu_table(as.matrix(read.csv(file = asv_file, row.names = 1,check.names = FALSE)),taxa_are_rows = TRUE),
                           tax_table(as.matrix(read.csv(file = taxa_file, row.names = 1))),
                           sample_data(read.csv(file = meta_file, row.names = 1)))

#create vegan matrix
rvegan_matrix=vegan_otu(oBiom_r)


# Number of ASVs through time ---------------------------------------------

#functions for going from phyloseq object to tibble:

phylo_to_tOTU <- function(physeq_obj) {
  df <- otu_table(physeq_obj)
  df <- t(df)
  df <- as(df, "matrix")
  dft <- as_tibble(df)
  dft$SampleID <- rownames(df)
  dft <- dft %>% pivot_longer(values_to='reads', names_to="ASV",!SampleID )
  return(dft)
}

phylo_to_tTAXA <- function(physeq_obj) {
  df <- tax_table(physeq_obj)
  df= tax_table(oBiom_r)
  df <- as(df, "matrix")
  dft <- as_tibble(df)
  dft$ASV <- rownames(df)
  return(dft)
}

phylo_to_tMETA <- function(physeq_obj) {
  df= sample_data(oBiom_r)
  df <- as(df, "matrix")
  dft <- as_tibble(df)
  dft$SampleID <- rownames(df)
  return(dft)
}

# observed tag sequences in rarefied data:
group_phylo = subset_taxa(oBiom_r, Class=="Hexanauplia")


gTaxa = phylo_to_tTAXA(group_phylo)
gASV = phylo_to_tOTU(group_phylo)
gMeta = phylo_to_tMETA(group_phylo)

#rarefied data - number of tags per year on avg?
library(lubridate)
p <- gASV %>% 
  left_join(gTaxa) %>%
  #filter(Genus != 'Pseudocalanus') %>%
  left_join(gMeta %>% select(year,month, SampleID, DATE_TIME)) %>%
  mutate(count = case_when(reads>0 ~ 1, TRUE ~ 0) ) %>%
  filter(reads>0) %>%
  mutate(Pseudocalanus = case_when(Genus=='Pseudocalanus' ~ count, TRUE ~ 0) ) %>%
  mutate(Other = case_when(Genus!='Pseudocalanus' ~ count, TRUE ~ 0) ) %>%
  group_by(SampleID) %>%
  mutate(count = sum(count)) %>%
  mutate(Pseudocalanus = sum(Pseudocalanus)) %>%
  mutate(Other = sum(Other)) %>%
  ungroup() %>%
  distinct(SampleID, .keep_all=TRUE) %>%
  select(DATE_TIME, Pseudocalanus, Other, count) %>%
  # group_by(DATE_TIME) %>%
  # mutate(count = mean(count)) %>%
  # ungroup() %>%
  # distinct(DATE_TIME, .keep_all=TRUE) %>%
  mutate(DATE_TIME  = as.Date(DATE_TIME)) %>%
  ggplot(aes(x=DATE_TIME)) +
  geom_point(aes(y=count, color="Total"))+
  geom_line(aes(y=Other, color="Other")) +
  geom_line(aes(y=Pseudocalanus, color='Pseudocalanus')) +
  scale_colour_manual(values=c("orange","blue","grey")) +
  labs(x= 'Date', y='Number of ASVs', color='Copepod Group') +
  ggtitle(paste("Copepod ASV Richness: ",marker,sep="")) +
  theme_bw()

filename = paste(directory, 'C1_',marker,'_Copepod_ASV_richness2.png', sep='')
print(filename)
ggsave(filename, width = 5, height = 5, units = "in", dpi=300)
p


# Anchovy ASVs through time --------------------------------------------

# Rarefied Data

# Choose Marker
marker = '12S'
#make tibbles
asv_file = paste(directory,marker,'_Rarefied_asv_table.csv', sep="")
rotu_tab <- read_csv(asv_file) %>% rename_with(.cols = 1, ~"ASV")
taxa_file = paste(directory,marker,'_Rarefied_taxa_table.csv', sep="")
rtax_tab <- read_csv(taxa_file) %>% rename_with(.cols = 1, ~"ASV")
meta_file = paste(directory,marker,'_Rarefied_meta_table.csv', sep="")
rsamp_dat <- read_csv(meta_file) %>% rename_with(.cols = 1, ~"SampleID")

# Biom_r
oBiom_r <- merge_phyloseq(otu_table(as.matrix(read.csv(file = asv_file, row.names = 1,check.names = FALSE)),taxa_are_rows = TRUE),
                          tax_table(as.matrix(read.csv(file = taxa_file, row.names = 1))),
                          sample_data(read.csv(file = meta_file, row.names = 1)))

#create vegan matrix
rvegan_matrix=vegan_otu(oBiom_r)

# observed tag sequences in rarefied data:
group_phylo = subset_taxa(oBiom_r, Class=="Actinopteri")


gTaxa = phylo_to_tTAXA(group_phylo)
gASV = phylo_to_tOTU(group_phylo)
gMeta = phylo_to_tMETA(group_phylo)

#rarefied data - number of tags per year on avg?

p <- gASV %>% 
  left_join(gTaxa) %>%
  left_join(gMeta %>% select(year,month, SampleID, DATE_TIME)) %>%
  mutate(count = case_when(reads>0 ~ 1, TRUE ~ 0) ) %>%
  filter(reads>0) %>%
  mutate(Engraulis = case_when(Genus=='Engraulis' ~ count, TRUE ~ 0) ) %>%
  mutate(Other = case_when(Genus!='Engraulis' ~ count, TRUE ~ 0) ) %>%
  group_by(SampleID) %>%
  mutate(count = sum(count)) %>%
  mutate(Engraulis = sum(Engraulis)) %>%
  mutate(Other = sum(Other)) %>%
  ungroup() %>%
  distinct(SampleID, .keep_all=TRUE) %>%
  select(DATE_TIME, Engraulis, Other, count) %>%
  # group_by(DATE_TIME) %>%
  # mutate(count = mean(count)) %>%
  # ungroup() %>%
  # distinct(DATE_TIME, .keep_all=TRUE) %>%
  mutate(DATE_TIME  = as.Date(DATE_TIME)) %>%
  ggplot(aes(x=DATE_TIME)) +
  geom_point(aes(y=count, color="Total"))+
  geom_line(aes(y=Other, color="Other")) +
  geom_line(aes(y=Engraulis, color='Engraulis')) +
  scale_colour_manual(values=c("blue","orange","grey")) +
  labs(x= 'Date', y='Number of ASVs', color='Fish Group') +
  ggtitle(paste("Fish ASV Richness: ",marker,sep="")) +
  theme_bw()

filename = paste(directory, 'C1_',marker,'_Anchovy_ASV_richness2.png', sep='')
print(filename)
ggsave(filename, width = 5, height = 5, units = "in", dpi=300)
p


# Diatom richness ---------------------------------------------------------

# Rarefied Data

# Choose Marker
marker = '18S'
#make tibbles
asv_file = paste(directory,marker,'_Rarefied_asv_table.csv', sep="")
rotu_tab <- read_csv(asv_file) %>% rename_with(.cols = 1, ~"ASV")
taxa_file = paste(directory,marker,'_Rarefied_taxa_table.csv', sep="")
rtax_tab <- read_csv(taxa_file) %>% rename_with(.cols = 1, ~"ASV")
meta_file = paste(directory,marker,'_Rarefied_meta_table.csv', sep="")
rsamp_dat <- read_csv(meta_file) %>% rename_with(.cols = 1, ~"SampleID")

# Biom_r
oBiom_r <- merge_phyloseq(otu_table(as.matrix(read.csv(file = asv_file, row.names = 1,check.names = FALSE)),taxa_are_rows = TRUE),
                          tax_table(as.matrix(read.csv(file = taxa_file, row.names = 1))),
                          sample_data(read.csv(file = meta_file, row.names = 1)))

#create vegan matrix
rvegan_matrix=vegan_otu(oBiom_r)

# observed tag sequences in rarefied data:
group_phylo = subset_taxa(oBiom_r, Phylum=="Bacillariophyta")


gTaxa = phylo_to_tTAXA(group_phylo)
gASV = phylo_to_tOTU(group_phylo)
gMeta = phylo_to_tMETA(group_phylo)

#rarefied data - number of tags per year on avg?

p <- gASV %>% 
  left_join(gTaxa) %>%
  left_join(gMeta %>% select(year,month, SampleID, DATE_TIME)) %>%
  mutate(count = case_when(reads>0 ~ 1, TRUE ~ 0) ) %>%
  filter(reads>0) %>%
  mutate(Pseudonitzschia = case_when(Genus=='Pseudo-nitzschia' ~ count, TRUE ~ 0) ) %>%
  mutate(Other = case_when(Genus!='Pseudo-nitzschia' ~ count, TRUE ~ 0) ) %>%
  group_by(SampleID) %>%
  mutate(count = sum(count)) %>%
  mutate(Pseudonitzschia = sum(Pseudonitzschia)) %>%
  mutate(Other = sum(Other)) %>%
  ungroup() %>%
  distinct(SampleID, .keep_all=TRUE) %>%
  select(DATE_TIME, Pseudonitzschia, Other, count) %>%
  # group_by(DATE_TIME) %>%
  # mutate(count = mean(count)) %>%
  # ungroup() %>%
  # distinct(DATE_TIME, .keep_all=TRUE) %>%
  mutate(DATE_TIME  = as.Date(DATE_TIME)) %>%
  ggplot(aes(x=DATE_TIME)) +
  geom_point(aes(y=count, color="Total"))+
  geom_line(aes(y=Other, color="Other")) +
  geom_line(aes(y=Pseudonitzschia, color='Pseudo-nitzschia')) +
  scale_colour_manual(values=c("blue","orange","grey")) +
  labs(x= 'Date', y='Number of ASVs', color='Diatom Group') +
  ggtitle(paste("Diatom ASV Richness: ",marker,sep="")) +
  theme_bw()

filename = paste(directory, 'C1_',marker,'_Pseudo_ASV_richness2.png', sep='')
print(filename)
ggsave(filename, width = 5, height = 5, units = "in", dpi=300)
p


# Diatom v Dino Richness --------------------------------------------------
# Rarefied Data

# Choose Marker
marker = '18S'
#make tibbles
asv_file = paste(directory,marker,'_Rarefied_asv_table.csv', sep="")
rotu_tab <- read_csv(asv_file) %>% rename_with(.cols = 1, ~"ASV")
taxa_file = paste(directory,marker,'_Rarefied_taxa_table.csv', sep="")
rtax_tab <- read_csv(taxa_file) %>% rename_with(.cols = 1, ~"ASV")
meta_file = paste(directory,marker,'_Rarefied_meta_table.csv', sep="")
rsamp_dat <- read_csv(meta_file) %>% rename_with(.cols = 1, ~"SampleID")

# Biom_r
oBiom_r <- merge_phyloseq(otu_table(as.matrix(read.csv(file = asv_file, row.names = 1,check.names = FALSE)),taxa_are_rows = TRUE),
                          tax_table(as.matrix(read.csv(file = taxa_file, row.names = 1))),
                          sample_data(read.csv(file = meta_file, row.names = 1)))

#create vegan matrix
rvegan_matrix=vegan_otu(oBiom_r)

# observed tag sequences in rarefied data:
#group_phylo = subset_taxa(oBiom_r, Kingdom=="Eukaryota")
group_phylo = subset_taxa(oBiom_r, Phylum=='Bacillariophyta' | Class=='Dinophyceae')


gTaxa = phylo_to_tTAXA(group_phylo)
gASV = phylo_to_tOTU(group_phylo)
gMeta = phylo_to_tMETA(group_phylo)

#rarefied data - number of tags per year on avg?

p <- gASV %>% 
  left_join(gTaxa) %>%
  left_join(gMeta %>% select(year,month, SampleID, DATE_TIME)) %>%
  mutate(count = case_when(reads>0 ~ 1, TRUE ~ 0) ) %>%
  filter(reads>0) %>%
  mutate(Dinoflagellate = case_when(Class=='Dinophyceae' ~ count, TRUE ~ 0) ) %>%
  mutate(Diatom = case_when(Phylum=='Bacillariophyta' ~ count, TRUE ~ 0) ) %>%
  group_by(SampleID) %>%
  mutate(count = sum(count)) %>%
  mutate(Dinoflagellate = sum(Dinoflagellate)) %>%
  mutate(Diatom = sum(Diatom)) %>%
  ungroup() %>%
  distinct(SampleID, .keep_all=TRUE) %>%
  select(DATE_TIME, Dinoflagellate, Diatom, count) %>%
  # group_by(DATE_TIME) %>%
  # mutate(count = mean(count)) %>%
  # ungroup() %>%
  # distinct(DATE_TIME, .keep_all=TRUE) %>%
  mutate(DATE_TIME  = as.Date(DATE_TIME)) %>%
  ggplot(aes(x=DATE_TIME)) +
  geom_point(aes(y=count, color="Total"))+
  geom_line(aes(y=Diatom, color="Diatom")) +
  geom_line(aes(y=Dinoflagellate, color='Dinoflagellate')) +
  scale_colour_manual(values=c("blue","orange","grey")) +
  labs(x= 'Date', y='Number of ASVs', color='Group') +
  ggtitle(paste("ASV Richness: ",marker,sep="")) +
  theme_bw()

filename = paste(directory, 'C1_',marker,'_Dino_Diatom_ASV_richness2.png', sep='')
print(filename)
ggsave(filename, width = 5, height = 5, units = "in", dpi=300)
p


# Specific Dino ASVs ------------------------------------------------------

p <- gASV %>% 
  left_join(gTaxa) %>%
  left_join(gMeta %>% select(year,month, SampleID, DATE_TIME)) %>%
  mutate(count = case_when(reads>0 ~ 1, TRUE ~ 0) ) %>%
  filter(reads>0) %>%
  mutate(Dinoflagellate = case_when(Class=='Dinophyceae' ~ count, TRUE ~ 0) ) %>%
  mutate(Diatom = case_when(Order=='Peridiniales' ~ count, TRUE ~ 0) ) %>%
  group_by(SampleID) %>%
  mutate(count = sum(count)) %>%
  mutate(Dinoflagellate = sum(Dinoflagellate)) %>%
  mutate(Diatom = sum(Diatom)) %>%
  ungroup() %>%
  distinct(SampleID, .keep_all=TRUE) %>%
  select(DATE_TIME, Dinoflagellate, Diatom, count) %>%
  # group_by(DATE_TIME) %>%
  # mutate(count = mean(count)) %>%
  # ungroup() %>%
  # distinct(DATE_TIME, .keep_all=TRUE) %>%
  mutate(DATE_TIME  = as.Date(DATE_TIME)) %>%
  ggplot(aes(x=DATE_TIME)) +
  geom_point(aes(y=count, color="Total"))+
  geom_line(aes(y=Diatom, color="Peridiniales")) +
  geom_line(aes(y=Dinoflagellate, color='Dinoflagellate')) +
  scale_colour_manual(values=c("blue","orange","grey")) +
  labs(x= 'Date', y='Number of ASVs', color='Group') +
  ggtitle(paste("ASV Richness: ",marker,sep="")) +
  theme_bw()

filename = paste(directory, 'C1_',marker,'_Dino_Peridiniales_ASV_richness2.png', sep='')
print(filename)
ggsave(filename, width = 5, height = 5, units = "in", dpi=300)
p

# Dino ASVs by Order

p <- gASV %>% 
  left_join(gTaxa) %>%
  left_join(gMeta %>% select(year,month, SampleID, DATE_TIME)) %>%
  mutate(count = case_when(reads>0 ~ 1, TRUE ~ 0) ) %>%
  filter(reads>0) %>%
  filter(Class == 'Dinophyceae') %>%
  group_by(SampleID, Order) %>%
  mutate(count = sum(count)) %>%
  ungroup() %>%
  distinct(SampleID,Order, .keep_all=TRUE) %>%
  select(DATE_TIME,count, Order) %>%
  group_by(DATE_TIME, Order) %>%
  mutate(count = mean(count)) %>%
  ungroup() %>%
  distinct(DATE_TIME,Order, .keep_all=TRUE) %>%
  mutate(DATE_TIME  = as.Date(DATE_TIME)) %>%
  ggplot(aes(x=DATE_TIME, y=count)) +
  geom_bar(stat = "identity", aes(fill = Order), width=30)+
  scale_fill_tableau(palette = "Tableau 20", type = c("regular"), direction = 1)+
  #labs(x= 'Date', y='Number of ASVs', color='Group') +
  ggtitle(paste("ASV Richness: ",marker,sep="")) +
  theme_bw()

filename = paste(directory, 'C1_',marker,'_Dino_Order_bar_ASV_richness2.png', sep='')
print(filename)
ggsave(filename, width = 5, height = 5, units = "in", dpi=300)
p


p <- gASV %>% 
  left_join(gTaxa) %>%
  left_join(gMeta %>% select(year,month, SampleID, DATE_TIME)) %>%
  mutate(count = case_when(reads>0 ~ 1, TRUE ~ 0) ) %>%
  filter(reads>0) %>%
  filter(Class == 'Dinophyceae') %>%
  group_by(SampleID, Order) %>%
  mutate(count = sum(count)) %>%
  ungroup() %>%
  distinct(SampleID,Order, .keep_all=TRUE) %>%
  select(DATE_TIME,count, Order) %>%
  group_by(DATE_TIME, Order) %>%
  mutate(count = mean(count)) %>%
  ungroup() %>%
  distinct(DATE_TIME,Order, .keep_all=TRUE) %>%
  mutate(DATE_TIME  = as.Date(DATE_TIME)) %>%
  ggplot(aes(x=DATE_TIME, y=count)) +
  geom_area(stat = "identity", aes(fill = Order))+
  scale_fill_tableau(palette = "Tableau 20", type = c("regular"), direction = 1)+
  #labs(x= 'Date', y='Number of ASVs', color='Group') +
  ggtitle(paste("ASV Richness: ",marker,sep="")) +
  theme_bw()

filename = paste(directory, 'C1_',marker,'_Dino_Order_bar_ASV_richness_area.png', sep='')
print(filename)
ggsave(filename, width = 5, height = 5, units = "in", dpi=300)
p


# Dino ASV richness Anomaly -----------------------------------------------


group_phylo = subset_taxa(oBiom_r,Class=='Dinophyceae')


gTaxa = phylo_to_tTAXA(group_phylo)
gASV = phylo_to_tOTU(group_phylo)
gMeta = phylo_to_tMETA(group_phylo)

p <- gASV %>% 
  left_join(gTaxa) %>%
  left_join(gMeta %>% select(year,month, SampleID, DATE_TIME)) %>%
  mutate(count = case_when(reads>0 ~ 1, TRUE ~ 0) ) %>%
  filter(reads>0) %>%
  mutate(Dinoflagellate = case_when(Class=='Dinophyceae' ~ count, TRUE ~ 0) ) %>%
  mutate(Diatom = case_when(Order=='Syndiniales' ~ count, TRUE ~ 0) ) %>%
  group_by(SampleID) %>%
  mutate(count = sum(count)) %>%
  mutate(Dinoflagellate = sum(Dinoflagellate)) %>%
  mutate(Diatom = sum(Diatom)) %>%
  ungroup() %>%
  distinct(SampleID, .keep_all=TRUE) %>%
  select(DATE_TIME, Dinoflagellate, Diatom, count) %>%
  # group_by(DATE_TIME) %>%
  # mutate(count = mean(count)) %>%
  # ungroup() %>%
  # distinct(DATE_TIME, .keep_all=TRUE) %>%
  mutate(DATE_TIME  = as.Date(DATE_TIME)) %>%
  mutate(jday = yday(DATE_TIME)) %>%
  mutate(year = year(DATE_TIME)) %>%
  select(Dinoflagellate, Diatom, jday, count) %>%
  ggplot(aes(x=jday)) +
  geom_point(aes(y=count, color="Total"))+
  geom_line(aes(y=Diatom, color="Syndiniales")) +
  geom_line(aes(y=Dinoflagellate, color='Dinoflagellate')) +
  geom_smooth(aes(y=Dinoflagellate, color='Dinoflagellate')) +
  geom_smooth(aes(y=Diatom, color="Syndiniales")) +
  scale_colour_manual(values=c("blue","orange","grey")) +
  labs(x= 'Date', y='Number of ASVs', color='Group') +
  ggtitle(paste("ASV Richness: ",marker,sep="")) +
  theme_bw()

filename = paste(directory, 'C1_',marker,'_Dino_Syndiniales_ASV_richness_jday.png', sep='')
print(filename)
ggsave(filename, width = 5, height = 5, units = "in", dpi=300)
p

# no syndiniales

group_phylo = subset_taxa(oBiom_r,Class=='Dinophyceae' & Order != 'Syndiniales')


gTaxa = phylo_to_tTAXA(group_phylo)
gASV = phylo_to_tOTU(group_phylo)
gMeta = phylo_to_tMETA(group_phylo)

#most abundant orders
p <- gASV %>% 
  left_join(gTaxa) %>%
  left_join(gMeta %>% select(year,month, SampleID, DATE_TIME)) %>%
  mutate(count = case_when(reads>0 ~ 1, TRUE ~ 0) ) %>%
  filter(reads>0) %>%
  group_by(Order) %>%
  mutate(count = sum(count)) %>%
  ungroup() %>%
  distinct(Order, count, .keep_all=TRUE) %>%
  arrange(count, ascending=FALSE)
p  
  
p <- gASV %>% 
  left_join(gTaxa) %>%
  left_join(gMeta %>% select(year,month, SampleID, DATE_TIME)) %>%
  mutate(count = case_when(reads>0 ~ 1, TRUE ~ 0) ) %>%
  filter(reads>0) %>%
  mutate(Dinoflagellate = case_when(Class=='Dinophyceae' ~ count, TRUE ~ 0) ) %>%
  mutate(Diatom = case_when(Order=='unassigned' ~ count, TRUE ~ 0) ) %>%
  group_by(SampleID) %>%
  mutate(count = sum(count)) %>%
  mutate(Dinoflagellate = sum(Dinoflagellate)) %>%
  mutate(Diatom = sum(Diatom)) %>%
  ungroup() %>%
  distinct(SampleID, .keep_all=TRUE) %>%
  select(DATE_TIME, Dinoflagellate, Diatom, count) %>%
  # group_by(DATE_TIME) %>%
  # mutate(count = mean(count)) %>%
  # ungroup() %>%
  # distinct(DATE_TIME, .keep_all=TRUE) %>%
  mutate(DATE_TIME  = as.Date(DATE_TIME)) %>%
  mutate(jday = yday(DATE_TIME)) %>%
  mutate(year = year(DATE_TIME)) %>%
  select(Dinoflagellate, Diatom, jday, count) %>%
  ggplot(aes(x=jday)) +
  geom_point(aes(y=count, color="Total"))+
  geom_line(aes(y=Diatom, color="unassigned")) +
  geom_line(aes(y=Dinoflagellate, color='Dinoflagellate')) +
  geom_smooth(aes(y=Dinoflagellate, color='Dinoflagellate')) +
  geom_smooth(aes(y=Diatom, color="unassigned")) +
  scale_colour_manual(values=c("blue","orange","grey")) +
  labs(x= 'Date', y='Number of ASVs', color='Group') +
  ggtitle(paste("ASV Richness: ",marker,sep="")) +
  theme_bw()

filename = paste(directory, 'C1_',marker,'_Dino_NOSyndiniales_ASV_richness_jday_unassigned.png', sep='')
print(filename)
ggsave(filename, width = 5, height = 5, units = "in", dpi=300)
p

p <- gASV %>% 
  left_join(gTaxa) %>%
  left_join(gMeta %>% select(year,month, SampleID, DATE_TIME)) %>%
  mutate(count = case_when(reads>0 ~ 1, TRUE ~ 0) ) %>%
  filter(reads>0) %>%
  group_by(SampleID, Order) %>%
  mutate(Order_sum = sum(count)) %>%
  ungroup() %>%
  #distinct(SampleID,Order, .keep_all=TRUE) %>%
  group_by(SampleID, Class) %>%
  mutate(Class_sum = sum(count)) %>%
  ungroup() %>%
  distinct(SampleID,Order, .keep_all=TRUE) %>%
  mutate(DATE_TIME  = as.Date(DATE_TIME)) %>%
  mutate(jday = yday(DATE_TIME)) %>%
  mutate(year = year(DATE_TIME)) %>%
  mutate(month = month(DATE_TIME)) %>%
  group_by(Order, jday) %>%
  mutate(Order_sum = mean(Order_sum)) %>%
  ungroup() %>%
  distinct(Order, jday, .keep_all = TRUE) %>%
  mutate(month = as.character(month)) %>%
  #select(Dinoflagellate, Diatom, jday, count) %>%
  ggplot() +
  geom_point(aes(x=jday,y=Order_sum, color=Order))+
  geom_line(aes(x=jday,y=Order_sum, color=Order), size = 2, alpha=0.7) +
  #geom_boxplot(aes(x=month, y=Order_sum), alpha=0.7) +
  #geom_line(aes(y=Dinoflagellate, color='Dinoflagellate')) +
  #geom_smooth(aes(y=Class_sum, color="Total")) +
  #geom_smooth(aes(y=Order_sum, color=Order), alpha=0.7) +
  #scale_colour_manual(values=c("blue","orange","grey")) +
  scale_colour_tableau(palette = "Tableau 20", type = c("regular"), direction = 1)+
  labs(x= 'Date', y='Number of ASVs', color='Group') +
  ggtitle(paste("ASV Richness: ",marker,sep="")) +
  theme_bw()

filename = paste(directory, 'C1_',marker,'_Dino_NOSyndiniales_ASV_richness_jday_byOrder.png', sep='')
print(filename)
ggsave(filename, width = 5, height = 5, units = "in", dpi=300)
p

#barplot

p <- gASV %>% 
  left_join(gTaxa) %>%
  left_join(gMeta %>% select(year,month, SampleID, DATE_TIME)) %>%
  mutate(count = case_when(reads>0 ~ 1, TRUE ~ 0) ) %>%
  filter(reads>0) %>%
  group_by(SampleID, Order) %>%
  mutate(Order_sum = sum(count)) %>%
  ungroup() %>%
  #distinct(SampleID,Order, .keep_all=TRUE) %>%
  group_by(SampleID, Class) %>%
  mutate(Class_sum = sum(count)) %>%
  ungroup() %>%
  distinct(SampleID,Order, .keep_all=TRUE) %>%
  mutate(DATE_TIME  = as.Date(DATE_TIME)) %>%
  mutate(jday = yday(DATE_TIME)) %>%
  mutate(year = year(DATE_TIME)) %>%
  mutate(month = month(DATE_TIME)) %>%
  group_by(Order, month) %>%
  mutate(Order_sum = mean(Order_sum)) %>%
  ungroup() %>%
  distinct(Order, month, .keep_all = TRUE) %>%
  #mutate(month = as.character(month)) %>%
  #select(Dinoflagellate, Diatom, jday, count) %>%
  ggplot() +
  geom_bar(stat = "identity", aes(fill = Order, x=month, y=Order_sum), width=0.3)+
  #geom_point(aes(x=jday,y=Order_sum, color=Order))+
  #geom_line(aes(x=jday,y=Order_sum, color=Order), size = 2, alpha=0.7) +
  #geom_boxplot(aes(x=month, y=Order_sum), alpha=0.7) +
  #geom_line(aes(y=Dinoflagellate, color='Dinoflagellate')) +
  #geom_smooth(aes(y=Class_sum, color="Total")) +
  #geom_smooth(aes(y=Order_sum, color=Order), alpha=0.7) +
  #scale_colour_manual(values=c("blue","orange","grey")) +
  scale_fill_tableau(palette = "Tableau 20", type = c("regular"), direction = 1)+
  labs(x= 'Date', y='Number of ASVs', color='Group') +
  ggtitle(paste("ASV Richness: ",marker,sep="")) +
  theme_bw()

filename = paste(directory, 'C1_',marker,'_Dino_NOSyndiniales_ASV_richness_jday_byOrder_month.png', sep='')
print(filename)
ggsave(filename, width = 5, height = 5, units = "in", dpi=300)
p

# Diversity by Group ------------------------------------------------------

# observed tag sequences in rarefied data:
group_phylo = subset_taxa(oBiom_r, Class=="Hexanauplia")


# Copepods for COI
group_phylo = subset_taxa(oBiom_r, Class=="Hexanauplia")
glom_phylo = tax_glom(group_phylo,taxrank=rank_names(group_phylo)[7], NArm = FALSE )

p_oBiom <- plot_richness(glom_phylo,x="month_char", measures=c("Shannon", "Chao1", "Simpson"), nrow=1, color='year') +
  theme(text = element_text(size=16), strip.text.x = element_text(size = 16), axis.text = element_text(size = rel(1), colour = "black")) +
  xlab("Month") + 
  ggtitle(paste("Community alpha diversity: ",marker,sep=""))+theme_bw() +scale_fill_brewer(palette = "Spectral")

p_oBiom + geom_boxplot(data=p_oBiom$data, aes(x=month_char, y=value), color='black', fill= 'grey',alpha=0.4) + scale_fill_brewer(palette = "Spectral")
filename = paste(directory, 'C1_',marker,'_diversity_month_copepod.png', sep='')
print(filename)
ggsave(filename, width = 35, height = 10, units = "cm", dpi=300)

sample_data(glom_phylo)$year_char <- sample_data(glom_phylo)$year
sample_data(glom_phylo)$year_char <- as.character(sample_data(glom_phylo)$year_char)

p_oBiom <- plot_richness(glom_phylo,x="year_char", measures=c("Shannon", "Chao1", "Simpson"), nrow=1, color='month') +
  theme(text = element_text(size=16), strip.text.x = element_text(size = 16), axis.text = element_text(size = rel(1), colour = "black")) +
  xlab("Year") + 
  ggtitle(paste("Community alpha diversity: ",marker,sep=""))+theme_bw() +scale_fill_brewer(palette = "Spectral")

p_oBiom + geom_boxplot(data=p_oBiom$data, aes(x=year_char, y=value, color=NULL), fill= 'grey',alpha=0.4) + scale_fill_brewer(palette = "Spectral")
filename = paste(directory, 'C1_',marker,'_diversity_year_copepod.png', sep='')
print(filename)
ggsave(filename, width = 35, height = 10, units = "cm", dpi=300)


# Number of reads from Rarefied data, then Chao1 Richness, shannon ect.

rvegan_matrix=vegan_otu(oBiom_r)
rotu_tab=otu_table(oBiom_r)
rtax_tab= tax_table(oBiom_r)
rsamp_dat <- sample_data(oBiom_r)

taxa_tib <- as_tibble(rtax_tab)

test <- as_tibble(rvegan_matrix)
test$SampleID <- rownames(rvegan_matrix)
test <- test %>% pivot_longer(values_to='reads', names_to="ASV",!SampleID )

#functions for going from phyloseq object to tibble:

phylo_to_tOTU <- function(physeq_obj) {
  df <- otu_table(physeq_obj)
  df <- t(df)
  df <- as(df, "matrix")
  dft <- as_tibble(df)
  dft$SampleID <- rownames(df)
  dft <- dft %>% pivot_longer(values_to='reads', names_to="ASV",!SampleID )
  return(dft)
}

phylo_to_tTAXA <- function(physeq_obj) {
  df <- tax_table(physeq_obj)
  df= tax_table(oBiom_r)
  df <- as(df, "matrix")
  dft <- as_tibble(df)
  dft$ASV <- rownames(df)
  return(dft)
}

phylo_to_tMETA <- function(physeq_obj) {
  df= sample_data(oBiom_r)
  df <- as(df, "matrix")
  dft <- as_tibble(df)
  dft$SampleID <- rownames(df)
  return(dft)
}

# observed tag sequences in rarefied data:
group_phylo = subset_taxa(oBiom_r, Class=="Hexanauplia")


gTaxa = phylo_to_tTAXA(group_phylo)
gASV = phylo_to_tOTU(group_phylo)
gMeta = phylo_to_tMETA(group_phylo)

#rarefied data - number of tags per year on avg?
library(lubridate)
p <- gASV %>% 
  left_join(gTaxa) %>%
  #filter(Genus != 'Pseudocalanus') %>%
  left_join(gMeta %>% select(year,month, SampleID, DATE_TIME)) %>%
  mutate(count = case_when(reads>0 ~ 1, TRUE ~ 0) ) %>%
  filter(reads>0) %>%
  mutate(Pseudocalanus = case_when(Genus=='Pseudocalanus' ~ count, TRUE ~ 0) ) %>%
  mutate(Other = case_when(Genus!='Pseudocalanus' ~ count, TRUE ~ 0) ) %>%
  group_by(SampleID) %>%
  mutate(count = sum(count)) %>%
  mutate(Pseudocalanus = sum(Pseudocalanus)) %>%
  mutate(Other = sum(Other)) %>%
  ungroup() %>%
  distinct(SampleID, .keep_all=TRUE) %>%
  select(DATE_TIME, Pseudocalanus, Other, count) %>%
  # group_by(DATE_TIME) %>%
  # mutate(count = mean(count)) %>%
  # ungroup() %>%
  # distinct(DATE_TIME, .keep_all=TRUE) %>%
  mutate(DATE_TIME  = as.Date(DATE_TIME)) %>%
  ggplot(aes(x=DATE_TIME)) +
  geom_point(aes(y=count, color="Total"))+
  geom_line(aes(y=Other, color="Other")) +
  geom_line(aes(y=Pseudocalanus, color='Pseudocalanus')) +
  scale_colour_manual(values=c("orange","blue","grey")) +
  labs(x= 'Date', y='Number of ASVs', color='Copepod Group') +
  ggtitle(paste("Copepod ASV Richness: ",marker,sep="")) +
  theme_bw()

filename = paste(directory, 'C1_',marker,'_Copepod_ASV_richness.png', sep='')
print(filename)
ggsave(filename, width = 5, height = 5, units = "in", dpi=300)
p

#by Jday
p <- gASV %>% 
  left_join(gTaxa) %>%
  #filter(Genus != 'Pseudocalanus') %>%
  left_join(gMeta %>% select(year,month, SampleID, DATE_TIME)) %>%
  mutate(count = case_when(reads>0 ~ 1, TRUE ~ 0) ) %>%
  filter(reads>0) %>%
  mutate(Pseudocalanus = case_when(Genus=='Pseudocalanus' ~ count, TRUE ~ 0) ) %>%
  mutate(Other = case_when(Genus!='Pseudocalanus' ~ count, TRUE ~ 0) ) %>%
  group_by(SampleID) %>%
  mutate(count = sum(count)) %>%
  mutate(Pseudocalanus = sum(Pseudocalanus)) %>%
  mutate(Other = sum(Other)) %>%
  ungroup() %>%
  distinct(SampleID, .keep_all=TRUE) %>%
  select(DATE_TIME, Pseudocalanus, Other, count) %>%
  # group_by(DATE_TIME) %>%
  # mutate(count = mean(count)) %>%
  # ungroup() %>%
  # distinct(DATE_TIME, .keep_all=TRUE) %>%
  mutate(DATE_TIME  = as.Date(DATE_TIME)) %>%
  mutate(jday = yday(DATE_TIME)) %>%
  mutate(year = year(DATE_TIME)) %>%
  ggplot(aes(x=jday)) +
  geom_line(aes(x=jday, y=count, color=as.factor(year))) +
  #stat_smooth(aes(y=count),formula = y~poly(x,2),method = "lm")+
  geom_point(aes(x=jday, y=count, color=as.factor(year)))+
  #geom_line(aes(y=Other, color="Other")) +
  #geom_line(aes(y=Pseudocalanus, color='Pseudocalanus')) +
  #scale_colour_manual(values=c("orange","blue","grey")) +
  labs(x= 'Date', y='Number of ASVs', color='Year') +
  scale_color_brewer(palette="Spectral") +
  ggtitle(paste("Copepod ASV Richness: ",marker,sep="")) +
  theme_bw()

filename = paste(directory, 'C1_',marker,'_Copepod_ASV_richness_byjday.png', sep='')
print(filename)
ggsave(filename, width = 5, height = 5, units = "in", dpi=300)
p

#proportion of reads - just reads b/c rarefied.

# #OTU table long format with percent total reads
# potu.c <- gASV %>%
#   group_by(SampleID) %>%
#   mutate(per_tot = reads / sum(reads) *100) %>%
#   arrange(-reads)
# head(potu.c)

p <- gASV %>% 
  left_join(gTaxa) %>%
  left_join(gMeta %>% select(year,month, SampleID, DATE_TIME)) %>%
  filter(reads>0) %>%
  #mutate(count = case_when(reads>0 ~ 1, TRUE ~ 0) ) %>%
  mutate(Pseudocalanus = case_when(Genus=='Pseudocalanus' ~ reads, TRUE ~ 0) ) %>%
  mutate(Other = case_when(Genus!='Pseudocalanus' ~ reads, TRUE ~ 0) ) %>%
  group_by(SampleID) %>%
  mutate(sum_reads = sum(reads)) %>%
  mutate(Pseudocalanus = sum(Pseudocalanus)) %>%
  mutate(Other = sum(Other)) %>%
  ungroup() %>%
  distinct(SampleID, .keep_all=TRUE) %>%
  select(DATE_TIME, Pseudocalanus, Other, sum_reads) %>%
  # group_by(DATE_TIME) %>%
  # mutate(count = mean(count)) %>%
  # ungroup() %>%
  # distinct(DATE_TIME, .keep_all=TRUE) %>%
  mutate(DATE_TIME  = as.Date(DATE_TIME)) %>%
  mutate(jday = yday(DATE_TIME)) %>%
  mutate(year = year(DATE_TIME)) %>%
  ggplot(aes(x=jday)) +
  geom_line(aes(x=jday, y=sum_reads, color=as.factor(year))) +
  #stat_smooth(aes(y=count),formula = y~poly(x,2),method = "lm")+
  geom_point(aes(x=jday, y=sum_reads, color=as.factor(year)))+
  #geom_line(aes(y=Other, color="Other")) +
  #geom_line(aes(y=Pseudocalanus, color='Pseudocalanus')) +
  #scale_colour_manual(values=c("orange","blue","grey")) +
  labs(x= 'Date', y='ProportionCopepod', color='Year') +
  scale_color_brewer(palette="Spectral") +
  ggtitle(paste("Copepod Proportion: ",marker,sep="")) +
  theme_bw()

filename = paste(directory, 'C1_',marker,'_Copepod_proportion_byjday.png', sep='')
print(filename)
ggsave(filename, width = 5, height = 5, units = "in", dpi=300)
p


p <- gASV %>% 
  left_join(gTaxa) %>%
  #filter(Genus != 'Pseudocalanus') %>%
  left_join(gMeta %>% select(year,month, SampleID, DATE_TIME)) %>%
  #mutate(count = case_when(reads>0 ~ 1, TRUE ~ 0) ) %>%
  filter(reads>0) %>%
  mutate(Pseudocalanus = case_when(Genus=='Pseudocalanus' ~ reads, TRUE ~ 0) ) %>%
  mutate(Other = case_when(Genus!='Pseudocalanus' ~ reads, TRUE ~ 0) ) %>%
  group_by(SampleID) %>%
  mutate(reads = sum(reads)) %>%
  mutate(Pseudocalanus = sum(Pseudocalanus)) %>%
  mutate(Other = sum(Other)) %>%
  ungroup() %>%
  distinct(SampleID, .keep_all=TRUE) %>%
  select(DATE_TIME, Pseudocalanus, Other, reads) %>%
  # group_by(DATE_TIME) %>%
  # mutate(count = mean(count)) %>%
  # ungroup() %>%
  # distinct(DATE_TIME, .keep_all=TRUE) %>%
  mutate(DATE_TIME  = as.Date(DATE_TIME)) %>%
  ggplot(aes(x=DATE_TIME)) +
  geom_point(aes(y=reads, color="Total"))+
  geom_line(aes(y=Other, color="Other")) +
  geom_line(aes(y=Pseudocalanus, color='Pseudocalanus')) +
  scale_colour_manual(values=c("orange","blue","grey")) +
  labs(x= 'Date', y='Number of Rarefied Reads', color='Copepod Group') +
  ggtitle(paste("Copepod Proportion Reads: ",marker,sep="")) +
  theme_bw()

filename = paste(directory, 'C1_',marker,'_Copepod_proportion_split.png', sep='')
print(filename)
ggsave(filename, width = 5, height = 5, units = "in", dpi=300)
p


# Look at total unique taxa + total reads:
# C1 12S - want to look at touchdown v classic
gTaxa = phylo_to_tTAXA(phylo_obj)
gASV = phylo_to_tOTU(phylo_obj)
gMeta = phylo_to_tMETA(phylo_obj)
library(scales)
textcol <- "grey40"
df <- gASV %>%
  full_join(gTaxa) %>%
  filter(reads>0) %>%  #just checking no 0 rows
  group_by(SampleID, Kingdom, Phylum, Class, Order, Family,Genus, Species) %>%
  mutate(sum_reads = sum(reads)) %>%
  #mutate(sum_per_tot = sum(per_tot)) %>%
  ungroup() %>%
  distinct(SampleID, Kingdom, Phylum, Class, Order, Family,Genus, Species, .keep_all=TRUE) %>%
  select(-ASV, -reads) %>%
  mutate(count=1) %>%
  group_by(SampleID) %>%
  mutate(sum_count = sum(count)) %>%
  mutate(tot_reads = sum(sum_reads)) %>%
  ungroup() %>%
  distinct(SampleID, .keep_all=TRUE) %>%
  select(SampleID, sum_count, tot_reads) %>%
  full_join(gMeta %>% select(SampleID,PCR_settings))

p <- df %>%
  #mutate(Dive = str_extract(sample_name, '(D\\d\\d\\d\\d)')) %>%
  #arrange(Dive) %>%
  ggplot(aes(x=tot_reads, y=sum_count, color=PCR_settings)) +
  geom_point()+
  labs(x="Total Reads",y="Total unique Taxa")+
  theme_minimal() +
  theme(
    #legend
    legend.position="right",legend.direction="vertical",
    legend.text=element_text(colour=textcol,size=7,face="bold"),
    legend.key.height=grid::unit(0.3,"cm"),
    legend.key.width=grid::unit(0.3,"cm"),
    legend.title=element_text(colour=textcol,size=7,face="bold"),
    axis.text.x=element_text(size=8,colour=textcol, angle=45),
    axis.text.y=element_text(size=7,colour=textcol),
    plot.background=element_blank(),
    panel.border=element_blank(),
    plot.margin=margin(0.1,0.1,0.1,0.1,"cm"),
    plot.title=element_blank())
p + scale_x_continuous(labels = comma)
filename = paste(directory, 'Scatter_totreads_totTaxa_byPCRsettings.png', sep='')
filename
ggsave(filename,height = 5, width =8, units = 'in')

