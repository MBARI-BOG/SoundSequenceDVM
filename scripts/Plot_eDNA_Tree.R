# Create tree with eDNA data
# written by kpitz
# 051326

# Want figure showing groups detected in different ecological groups
# or depth bins

# Paths to save data and figures ----

#locations to store files:
#data files
results_directory <- 'data/Tree/'
#figures
plot_dir <- 'figures/TOL/'


# load libraries -----

library(tidyverse)
library(magrittr)


# Import Data -------------------------------------------------------------

marker = '12S'
data_directory = "./data/filtered_seq_data/"

#ASV table
print('ASV table')
file = paste("CN19S_",marker,"_otu_Filtered.csv", sep='')
#file = paste("CN19S_",marker,"_Dada2_otu_merged.csv", sep='')
filepath = paste(data_directory, file, sep='')
print(filepath)
otu.c <- read_csv(filepath) %>% rename('ASV' = 1)

#taxa table
print('taxa table')
file = paste("CN19S_",marker,"_taxa_Filtered.csv", sep='')
#file = paste("CN19S_",marker,"_Dada2_taxa_merged.csv", sep='')
filepath = paste(data_directory, file, sep='')
print(filepath)
tax.c <- read_csv(filepath) %>% rename('ASV' = 1)

#metadata table
print('metadata table')
#file = "A2W_12S_meta_Filtered.csv"
file = paste("CN19S_",marker,"_meta_Filtered.csv", sep='')
#file = paste("CN19S_",marker,"_Dada2_meta_merged.csv", sep='')
filepath = paste(data_directory, file, sep='')
print(filepath)
samp.c <- read_csv(filepath) %>% dplyr::rename('SampleID' = 'sample_name')


#OTU table long format with percent total reads
potu.c <- otu.c %>%
  tidyr::pivot_longer( -ASV, names_to ='SampleID',values_to = 'reads' ) %>%
  group_by(SampleID) %>%
  mutate(per_tot = reads / sum(reads) *100) %>%
  ungroup() %>%
  arrange(-reads)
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
  mutate(time = ymd_hms(local_time)) %>%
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


# GENUS Level Tree -------------------------------------------------------
library(taxize)
library(ggtree)
library(treeio)

df <- species_label %>%
  #filter(Class %in% c('Chondrichthyes', 'Actinopteri')) %>%
  #distinct(Phylum, Class, Order, Family, Genus, Species, .keep_all = TRUE) %>%
  mutate(eDNA = 1) %>%
  # full_join(Tow_tax_tab %>%
  #             filter(Class %in% c('Chondrichthyes', 'Actinopteri')) %>%
  #             mutate(tow=1) %>%
  #             distinct(Phylum, Class, Order, Family, Genus, Species, .keep_all = TRUE) ) %>%
  # select(-ASV, -Kingdom, -sci_name) %>%
  # mutate(Genus = replace_na(Genus, '')) %>%
  #filter(Genus %in% c('g_', 'unassigned', 'unknown', 'no_hit', '')==FALSE) %>%
  #filter(Species %in% c('g_', 'unassigned', 'unknown', 'no_hit', '')==FALSE) %>%
  group_by(Species) %>%
  #mutate(sum_tow = sum(tow, na.rm=TRUE)) %>%
  mutate(sum_eDNA = sum(eDNA, na.rm=TRUE)) %>%
  ungroup() %>%
  distinct(Species, .keep_all=TRUE) %>%
  select(Species,sum_eDNA, Ecological_Category, total_reads)

#set API key: (specific to Katie Pitz, get your own at with NCBI)
Sys.setenv(ENTREZ_KEY = "7d3a0d26b624e19be5490c25b19522c2ba08")
spnames <- df$Species
out <- classification(spnames, db = "ncbi", verbose = FALSE)

out <- out[!is.na(out)]
tr <- class2tree(out)
plot(tr, no.margin = TRUE)

# Now want to plot in ggtree with eDNA, Tow detected information.
# Need to merge with previous tibble

tree_tax_tab <- tibble(names = names(out), out) %>% 
  unnest(cols = c(out)) %>% 
  filter(rank %in% c("phylum","class","order","family","genus", "species")) %>% 
  select(-id) %>% 
  spread(rank, name) %>% 
  rename(Phylum = phylum, Class = class, Order = order, Family = family, Genus = genus, Species=species) %>%
  select(sci_name = names, Phylum, Class, Order, Family, Genus, Species)

tibtree <- as_tibble(tr$phylo) 
tibtree %<>% mutate(Species = label)
tib_tree <- left_join(tibtree, df, by= "Species")
tib_tree %<>% select(-Species) #remove duplicate Genus column now that things are merged.

# some mismatches might be causeing issues?



#make one column for shape:
# tib_tree %<>%
#   left_join(sp_desig %>% select(Genus, Ecological_Category, total_reads),join_by(label == Genus)) #%>%
  # mutate(detect = case_when(#sum_tow>0 & sum_eDNA ==0 ~'RREAS',
  #                           sum_eDNA>0 & sum_tow ==0~ 'eDNA',
  #                           (sum_tow>0 & sum_eDNA>0) ~ 'Both')) %>%
  # select(-sum_tow, -sum_eDNA)

new.tree<-as.treedata(tib_tree) #treeio

new.tree %>% ggtree(layout="fan", open.angle=90) + geom_tiplab(size=2, hjust=-0.3) +
  geom_tippoint(aes(color=Ecological_Category), size=2) +
  scale_color_brewer(palette = "Set1") +
  theme(legend.position=c(.75, .25),
        plot.margin = margin(2, 2, 2, 2, "cm") ) 

filename = paste(plot_dir, 'Tree_eDNA_Ecological_Categories_all.png', sep='')
filename
ggsave(filename,height = 8, width =8, units = 'in')

# same plot in svg:
new.tree %>% ggtree(layout="fan", open.angle=90) + geom_tiplab(size=2, hjust=-0.3) +
  geom_tippoint(aes(color=Ecological_Category), size=2) +
  scale_color_brewer(palette = "Set1") +
  theme(legend.position=c(.75, .25),
        plot.margin = margin(2, 2, 2, 2, "cm") ) 

filename = paste(plot_dir, 'Tree_eDNA_Ecological_Categories_all.svg', sep='')
filename
ggsave(filename,height = 8, width =8, units = 'in')


# Tree with just species included in analysis -----------------------------

df <- species_label %>%
  filter(Ecological_Category %in% c('epipelagic', 'mesopelagic', 'cosmopolitan', 'benthopelagic')) %>%
  #distinct(Phylum, Class, Order, Family, Genus, Species, .keep_all = TRUE) %>%
  mutate(eDNA = 1) %>%
  # full_join(Tow_tax_tab %>%
  #             filter(Class %in% c('Chondrichthyes', 'Actinopteri')) %>%
  #             mutate(tow=1) %>%
  #             distinct(Phylum, Class, Order, Family, Genus, Species, .keep_all = TRUE) ) %>%
  # select(-ASV, -Kingdom, -sci_name) %>%
  # mutate(Genus = replace_na(Genus, '')) %>%
  #filter(Genus %in% c('g_', 'unassigned', 'unknown', 'no_hit', '')==FALSE) %>%
  #filter(Species %in% c('g_', 'unassigned', 'unknown', 'no_hit', '')==FALSE) %>%
  group_by(Species) %>%
  #mutate(sum_tow = sum(tow, na.rm=TRUE)) %>%
  mutate(sum_eDNA = sum(eDNA, na.rm=TRUE)) %>%
  ungroup() %>%
  distinct(Species, .keep_all=TRUE) %>%
  select(Species,sum_eDNA, Ecological_Category, total_reads)

#set API key: (specific to Katie Pitz, get your own at with NCBI)
Sys.setenv(ENTREZ_KEY = "7d3a0d26b624e19be5490c25b19522c2ba08")
spnames <- df$Species
out <- classification(spnames, db = "ncbi", verbose = FALSE)

out <- out[!is.na(out)]
tr <- class2tree(out)
plot(tr, no.margin = TRUE)

# Now want to plot in ggtree with eDNA, Tow detected information.
# Need to merge with previous tibble

tree_tax_tab <- tibble(names = names(out), out) %>% 
  unnest(cols = c(out)) %>% 
  filter(rank %in% c("phylum","class","order","family","genus", "species")) %>% 
  select(-id) %>% 
  spread(rank, name) %>% 
  rename(Phylum = phylum, Class = class, Order = order, Family = family, Genus = genus, Species=species) %>%
  select(sci_name = names, Phylum, Class, Order, Family, Genus, Species)

tibtree <- as_tibble(tr$phylo) 
tibtree %<>% mutate(label = str_replace(label, 'Sardinops melanosticta','Sardinops melanostictus')) %>%
  mutate(Species = label)
  
tib_tree <- left_join(tibtree, df, by= "Species")
tib_tree %<>% select(-Species) #remove duplicate Genus column now that things are merged.

# some mismatches might be causeing issues?



#make one column for shape:
# tib_tree %<>%
#   left_join(sp_desig %>% select(Genus, Ecological_Category, total_reads),join_by(label == Genus)) #%>%
# mutate(detect = case_when(#sum_tow>0 & sum_eDNA ==0 ~'RREAS',
#                           sum_eDNA>0 & sum_tow ==0~ 'eDNA',
#                           (sum_tow>0 & sum_eDNA>0) ~ 'Both')) %>%
# select(-sum_tow, -sum_eDNA)

new.tree<-as.treedata(tib_tree) #treeio

new.tree %>% ggtree(layout="fan", open.angle=90) + geom_tiplab(size=2, hjust=-0.3) +
  geom_tippoint(aes(color=Ecological_Category), size=2) +
  scale_color_brewer(palette = "Set1") +
  theme(legend.position=c(.75, .25),
        plot.margin = margin(2, 2, 2, 2, "cm") ) 

filename = paste(plot_dir, 'Tree_eDNA_Ecological_Categories_selected.png', sep='')
filename
ggsave(filename,height = 6, width =6, units = 'in')

# same plot in svg:
new.tree %>% ggtree(layout="fan", open.angle=90) + geom_tiplab(size=2, hjust=-0.3) +
  geom_tippoint(aes(color=Ecological_Category), size=2) +
  scale_color_brewer(palette = "Set1") +
  theme(legend.position=c(.75, .25),
        plot.margin = margin(2, 2, 2, 2, "cm") ) 

filename = paste(plot_dir, 'Tree_eDNA_Ecological_Categories_selected.svg', sep='')
filename
ggsave(filename,height = 6, width =6, units = 'in')


# Tree at Order level --------------------------------

df <- species_label %>%
  filter(Ecological_Category %in% c('epipelagic', 'mesopelagic', 'cosmopolitan', 'benthopelagic')) %>%
  distinct(Phylum, Class, Order, Family, Genus, Species, .keep_all = TRUE) %>%
  mutate(count=1) %>%
  group_by(Order,Ecological_Category) %>%
  mutate(count= sum(count)) %>%
  ungroup() %>%
  distinct(Order,Ecological_Category, count) %>%
  pivot_wider(values_from = count, names_from = Ecological_Category, values_fill = 0)

  
#set API key: (specific to Katie Pitz, get your own at with NCBI)
Sys.setenv(ENTREZ_KEY = "7d3a0d26b624e19be5490c25b19522c2ba08")
spnames <- df$Order
out <- classification(spnames, db = "ncbi", verbose = FALSE)

out <- out[!is.na(out)]
tr <- class2tree(out)
plot(tr, no.margin = TRUE)

# Need to merge with previous tibble

tree_tax_tab <- tibble(names = names(out), out) %>% 
  unnest(cols = c(out)) %>% 
  filter(rank %in% c("phylum","class","order")) %>% 
  select(-id) %>% 
  spread(rank, name) %>% 
  rename(Phylum = phylum, Class = class, Order = order) %>%
  select(sci_name = names, Phylum, Class, Order)

tibtree <- as_tibble(tr$phylo) 
tibtree %<>% mutate(label = str_replace(label, 'Sardinops melanosticta','Sardinops melanostictus')) %>%
  mutate(Order = label)

tib_tree <- left_join(tibtree, df, by= "Order")
tib_tree %<>% select(-Order) #remove duplicate Genus column now that things are merged.


new.tree<-as.treedata(tib_tree) #treeio

library(ggtreeExtra)

dd <- new.tree %>% as_tibble(new.tree) %>%
  select(-parent, -branch.length, -node) %>%
  pivot_longer(cols=!label,
               names_to='Ecological_Category', 
               values_to = "count")



new.tree %>% ggtree(layout="fan", open.angle=180) + geom_tiplab(size=2, hjust=-1) +
  geom_fruit(data=dd,
             geom = geom_bar,
             mapping=aes(y=label, x=count, fill=Ecological_Category),
             pwidth=0.3, 
             orientation="y", 
             stat="identity",
             axis.params = list(
               axis = "x", # Controls the axis of the bars (radial-to-tip direction)
               text.size = 3,
               line.color = "black",
               vjust = 1.5
             )
  ) +
  #geom_tippoint(aes(color=epipelagic), size=2) +
  scale_color_brewer(palette = "Set1") +
  scale_fill_brewer(palette = "Set1") +
  theme(legend.position=c(.9, .25),
        plot.margin = margin(2, 2, 2, 2, "cm") ) 

filename = paste(plot_dir, 'Tree_eDNA_Ecological_Categories_selected_Order.png', sep='')
filename
ggsave(filename,height = 6, width =6, units = 'in')

# same plot in svg:
new.tree %>% ggtree(layout="fan", open.angle=180) + geom_tiplab(size=2,
                                                                hjust = 0) +
  geom_fruit(data=dd,
             geom = geom_bar,
             mapping=aes(y=label, x=count, fill=Ecological_Category),
             pwidth=0.3, 
             orientation="y", 
             stat="identity",
             axis.params = list(
               axis = "x", # Controls the axis of the bars (radial-to-tip direction)
               text.size = 3,
               line.color = "black",
               vjust = 1.5
             )
  ) +
  #geom_tippoint(aes(color=epipelagic), size=2) +
  scale_color_brewer(palette = "Set1") +
  scale_fill_brewer(palette = "Set1") +
  theme(legend.position=c(.9, .25),
        plot.margin = margin(2, 2, 2, 2, "cm") ) 
filename = paste(plot_dir, 'Tree_eDNA_Ecological_Categories_selected_Order.svg', sep='')
filename
ggsave(filename,height = 6, width =6, units = 'in')


