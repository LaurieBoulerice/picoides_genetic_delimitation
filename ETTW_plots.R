library(dplyr)
library(sf)
library(scatterpie)
library(rnaturalearth)
library(rnaturalearthdata)
library(stringr)

world <- ne_countries(scale = "medium", returnclass = "sf") #for map plotting

##################
#metadata
##########

woodpecker_metadata<-read.csv('/media/ssd/Raw_data/Picoides/Nuclear_data_02_2025/woodpeckers_metadata.csv',
                              sep=',')

#subset to only keep BBWO
tridactylus_metadata<-woodpecker_metadata[woodpecker_metadata$Species=='Picoides tridactylus',]

#make it a spatial object
p_tridactylus_sf<-st_as_sf(tridactylus_metadata,coords=c('longitude','latitude'),crs=4269)

###population as morphological subspecies
p_tridactylus_sf <- p_tridactylus_sf %>%
  mutate(
    subspecies = case_when(
      State_Province %in% c("Kamchatka", "Chukotskiy Avtonomnyy Okrug","Magadanskaya Oblast'") ~ "albidior",
      State_Province %in% c("Avtonomnaya Respublika Yakutiya", "Irkutskaya Oblast'","Krasnoyarskiy Kray","Tyumenskaya Oblast'") ~ "crissoleucus",
      State_Province %in% c( "Sakhalinskaya Oblast'","Khabarovskiy Kray","Vologdaskaya Oblast'" )~ "tridactylus",
      TRUE ~ NA_character_
    )
  )

meta <- tridactylus_metadata[, c("strpID", "State_Province","latitude","longitude")]

#see our samples with subspecies range map
#######this was done with the code from picoides range map.R

#these shapefiles were created in arcgis following birds of the world description of subspecies range
tridactylus_subsp<-st_read('/media/ssd/picoides_genetic_delimitation/Data/Raw/picoides_range/Tridactylus_subsp/P_tridactylus_subsp.shp')

Subspecies<-c('alpinus','albidior','tridactylus','funebris','crissoleucus')
tridactylus_subsp$subspecies<-Subspecies
tridactylus_subsp<-tridactylus_subsp[,-(1:18)]

alpinus_sf <- tridactylus_subsp[tridactylus_subsp$subspecies == "alpinus", ]
crissoleucus_sf <- tridactylus_subsp[tridactylus_subsp$subspecies == "crissoleucus", ]
tridactylus_sf <- tridactylus_subsp[tridactylus_subsp$subspecies == "tridactylus", ]
albidior_sf <- tridactylus_subsp[tridactylus_subsp$subspecies == "albidior", ]
funebris_sf <- tridactylus_subsp[tridactylus_subsp$subspecies == "funebris", ]

mapview(albidior_sf, col.regions = "#ffff33", alpha = 0.6, layer.name = "Albidior (blue)") +
  mapview(crissoleucus_sf, col.regions = "#e31a1c", alpha = 0.4, layer.name = "Crissoleucus (red)") +
  mapview(alpinus_sf, col.regions = "#1f78b4", alpha = 0.4, layer.name = "Alpinus (yellow)") +
  mapview(tridactylus_sf, col.regions = "#ff7f00", alpha = 0.4, layer.name = "Tridactylus (orange)") +
  mapview(funebris_sf, col.regions = "#fb9a99", alpha = 0.4, layer.name = "Funebris (pink)")+
  mapview(p_tridactylus_sf, col.regions='black') 

########
#PCA
######

cov <- as.matrix(read.table("/media/ssd/Bioinformatics/p_tridactylus_10/downstream_analyses/PCAngsd/PCAngsd_all.cov", 
                            header = F))

bamlist <- readLines("/media/ssd/popglen_workflow/results/datasets/p_tridactylus_10_2026/bamlists/p_tridactylus_10_2026.dataset-ref_all.bamlist")

samples <- basename(bamlist)
samples <- sub("\\.dataset.*", "", samples)   # removes suffix after ID

cov_names <- as.matrix(read.table(
  "/media/ssd/Bioinformatics/p_tridactylus_10/downstream_analyses/PCAngsd/PCAngsd_all.cov",
  header = FALSE
))

meta_pca <- meta[match(samples, meta$strpID), ]


pca_nuDNA <- eigen(cov_names)

eigenvectors <- pca_nuDNA$vectors


##look at PC variance explained

pca_eigenval_sum = sum(pca_nuDNA$values) #sum of eigenvalues
varPC1 <- (pca_nuDNA$values[1]/pca_eigenval_sum)*100 #Variance explained by PC1
varPC2 <- (pca_nuDNA$values[2]/pca_eigenval_sum)*100 #Variance explained by PC2
varPC3 <- (pca_nuDNA$values[3]/pca_eigenval_sum)*100 #Variance explained by PC3
varPC4 <- (pca_nuDNA$values[4]/pca_eigenval_sum)*100 #Variance explained by PC4


########################################
#By subspecies geographical range
########################################

subgroups_pca_subspecies<- p_tridactylus_sf$subspecies[ #natch to follow the same order 
  match(samples, p_tridactylus_sf$strpID)
]


pca_vectors_subspecies <- as_tibble(
  cbind(
    sample = samples,
    pop = subgroups_pca_subspecies,
    data.frame(eigenvectors)
  )
)

pop_colors_pca_subspecies <- c(
  "albidior" = "#ffff33", 
  "crissoleucus" = "#e31a1c",
  "tridactylus" = "#ff7f00"
)

ggplot(pca_vectors_subspecies, aes(X1, X2, color = pop)) +
  geom_point(size = 3) +
  xlab("PC1 (8.77%)") +
  ylab("PC2 (3.56%)")+
  scale_color_manual(values = pop_colors_pca_subspecies) +
  theme_grey()


########################################
#By state and province 
########################################

subgroups_pca_state<- p_tridactylus_sf$State_Province[ #natch to follow the same order 
  match(samples, p_tridactylus_sf$strpID)
]


pca_vectors_state <- as_tibble(
  cbind(
    sample = samples,
    pop = subgroups_pca_state,
    data.frame(eigenvectors)
  )
)


pop_colors_pca_state <- c(   "Tyumenskaya Oblast'" = "#377eb8",
                             "Vologdaskaya Oblast'"            = "#4daf4a",
                             "Avtonomnaya Respublika Yakutiya"           = "#e41a1c",
                             "Magadanskaya Oblast'"       = "#984ea3",
                             "Irkutskaya Oblast'"           = "#ff7f00",
                             "Khabarovskiy Kray"         = "#b2df8a",
                             "Sakhalinskaya Oblast'"          = "#a6cee3",
                             "Kamchatka"       = "#fb9a99",
                             "Krasnoyarskiy Kray"           = "#fdbf6f",
                             "Chukotskiy Avtonomnyy Okrug" = "#ffff33"
)



ggplot(pca_vectors_state, aes(X1, X2, color = pop)) +
  geom_point(size = 3) +
  xlab("PC1 (8.77%)") +
  ylab("PC2 (3.56%)")+
  scale_color_manual(values = pop_colors_pca_state) +
  theme_grey()
geom_text(aes(label = sample), vjust = -0.7, size = 3)


################################
#PCA WITHOUT PROBLEMATIC SAMPLES
################################

meta_noMisaligned <- meta[!meta$strpID %in% c("UWBM56806", "UWBM56807"), ]

cov <- as.matrix(read.table("/media/ssd/Bioinformatics/p_tridactylus_10/downstream_analyses/PCAngsd/PCAngsd_NoMisaligned.cov", 
                            header = F))

bamlist_noMisaligned <- readLines("/media/ssd/Bioinformatics/p_tridactylus_10/bamlist/NoMisaligned/p_tridactylus_NoMisaligned.bamlist")

samples_noMisaligned <- basename(bamlist_noMisaligned)
samples_noMisaligned <- sub("\\.dataset.*", "", samples_noMisaligned)   # removes suffix after ID

cov_names <- as.matrix(read.table(
  "/media/ssd/Bioinformatics/p_tridactylus_10/downstream_analyses/PCAngsd/PCAngsd_NoMisaligned.cov",
  header = FALSE
))

meta_pca <- meta[match(samples_noMisaligned, meta_noMisaligned$strpID), ]


pca_nuDNA <- eigen(cov_names)

eigenvectors <- pca_nuDNA$vectors


##look at PC variance explained

pca_eigenval_sum = sum(pca_nuDNA$values) #sum of eigenvalues
varPC1 <- (pca_nuDNA$values[1]/pca_eigenval_sum)*100 #Variance explained by PC1
varPC2 <- (pca_nuDNA$values[2]/pca_eigenval_sum)*100 #Variance explained by PC2
varPC3 <- (pca_nuDNA$values[3]/pca_eigenval_sum)*100 #Variance explained by PC3
varPC4 <- (pca_nuDNA$values[4]/pca_eigenval_sum)*100 #Variance explained by PC4



########################################
#By state and province 
########################################

subgroups_pca_state<- meta_noMisaligned$State_Province[ #natch to follow the same order 
  match(samples_noMisaligned, meta_noMisaligned$strpID)
]


pca_vectors_state <- as_tibble(
  cbind(
    sample = samples_noMisaligned,
    pop = subgroups_pca_state,
    data.frame(eigenvectors)
  )
)


pop_colors_pca_state <- c(   "Tyumenskaya Oblast'" = "#377eb8",
                             "Vologdaskaya Oblast'"            = "#4daf4a",
                             "Avtonomnaya Respublika Yakutiya"           = "#e41a1c",
                             "Magadanskaya Oblast'"       = "#984ea3",
                             "Irkutskaya Oblast'"           = "#ff7f00",
                             "Khabarovskiy Kray"         = "#b2df8a",
                             "Sakhalinskaya Oblast'"          = "#a6cee3",
                             "Kamchatka"       = "#fb9a99",
                             "Krasnoyarskiy Kray"           = "#fdbf6f",
                             "Chukotskiy Avtonomnyy Okrug" = "#ffff33"
)


ggplot(pca_vectors_state, aes(X1, X2, color = pop)) +
  geom_point(size = 3) +
  xlab("PC1 (8.77%)") +
  ylab("PC2 (3.56%)")+
  scale_color_manual(values = pop_colors_pca_state) +
  theme_grey()+
geom_text(aes(label = sample), vjust = -0.7, size = 3)

################
#NGSamdix
###############
#remove misaligned samples from sf
p_tridactylus_sf_noMisaligned <- p_tridactylus_sf[!p_tridactylus_sf$strpID %in% c("UWBM56806", "UWBM56807"), ]

#order according to geogrpahy

subgroups_ngsadmix_state<- meta_noMisaligned$State_Province[ #natch to follow the same order 
  match(samples_noMisaligned, meta_noMisaligned$strpID)
]


#I also want to order samples within states and provinces by latitude and longitude 
longitudes_ngsadmix <- meta_noMisaligned$longitude[
  match(samples_noMisaligned, p_tridactylus_sf_noMisaligned$strpID)
]

latitudes_ngsadmix <- meta$latitude[
  match(samples_noMisaligned, p_tridactylus_sf_noMisaligned$strpID)
]

# Order from west to east
pop_levels <- c(
  "Vologdaskaya Oblast'", "Tyumenskaya Oblast'", "Krasnoyarskiy Kray", "Irkutskaya Oblast'",
  "Avtonomnaya Respublika Yakutiya", "Khabarovskiy Kray", "Sakhalinskaya Oblast'", "Magadanskaya Oblast'",
  "Kamchatka", "Chukotskiy Avtonomnyy Okrug"
)

pop_colors_ngsadmix <- c(   "Tyumenskaya Oblast'" = "#377eb8",
                             "Vologdaskaya Oblast'"            = "#4daf4a",
                             "Avtonomnaya Respublika Yakutiya"           = "#e41a1c",
                             "Magadanskaya Oblast'"       = "#984ea3",
                             "Irkutskaya Oblast'"           = "#ff7f00",
                             "Khabarovskiy Kray"         = "#b2df8a",
                             "Sakhalinskaya Oblast'"          = "#a6cee3",
                             "Kamchatka"       = "#fb9a99",
                             "Krasnoyarskiy Kray"           = "#fdbf6f",
                             "Chukotskiy Avtonomnyy Okrug" = "#ffff33"
)

pop_group <- factor(
  subgroups_ngsadmix_state,
  levels = pop_levels
)

ord <- order(
  pop_group,
  ifelse(
    subgroups_ngsadmix_state %in% c(
      "Irkutskaya Oblast'", "Sakhalinskaya Oblast'", "Magadanskaya Oblast'"
    ),
    latitudes_ngsadmix,
    ifelse(
      subgroups_ngsadmix_state %in% c(
        "Tyumenskaya Oblast'", "Vologdaskaya Oblast'", "Avtonomnaya Respublika Yakutiya","Khabarovskiy Kray","Kamchatka",
        "Krasnoyarskiy Kray","Chukotskiy Avtonomnyy Okrug"
      ),
      longitudes_ngsadmix,
      0
    )
  )
)
#####
#K=2
#####
#Load NGSadmix data 

ngsADMIX_files <- list.files(
  path = "/media/ssd/Bioinformatics/p_tridactylus_10/downstream_analyses/NGSadmix/NoMisaligned_samples/",
  pattern = "qopt",
  full.names = TRUE
)

k2_files <- ngsADMIX_files[grepl("k2", ngsADMIX_files)]

data_k2 <- read.table(k2_files[1])


#reorder both

data_k2 <- data_k2[ord, ]
pop_group <- pop_group[ord]

###plot
par(mar = c(10, 4, 2, 1))  # bottom margin bigger
bp <- barplot(
  t(data_k2),
  col = c("grey30", "grey60"),
  border = NA,
  space = 0,
  xaxt = "n",
  ylab = "Admixture proportion"
)
separators <- tapply(bp, pop_group, range)
separators <- sapply(separators, function(x) x[2])
separators <- separators[-length(separators)]

abline(v = separators + 0.5, col = "white", lwd = 1)

rect(
  xleft = bp - 0.5,
  xright = bp + 0.5,
  ybottom = -0.06,
  ytop = 0,
  col = pop_colors_ngsadmix[as.character(pop_group)],
  border = NA,
  xpd = TRUE
)
group_centers <- tapply(bp, pop_group, mean)

axis(
  1,
  at = group_centers,
  labels = pop_levels,
  tick = FALSE,
  las = 2,
  cex.axis = 0.8,
  line = 1   # fix overlap
)


#####
#K=3
#####

#Load NGSadmix data 

ngsADMIX_files <- list.files(
  path = "/media/ssd/Bioinformatics/p_tridactylus_10/downstream_analyses/NGSadmix/NoMisaligned_samples/",
  pattern = "qopt",
  full.names = TRUE
)

k3_files <- ngsADMIX_files[grepl("k3", ngsADMIX_files)]

data_k3 <- read.table(k3_files[1])


#reorder both

data_k3 <- data_k3[ord, ]
pop_group <- pop_group[ord]

###plot
par(mar = c(10, 4, 2, 1))  # bottom margin bigger
bp <- barplot(
  t(data_k3),
  col = c("grey30", "grey60","grey90"),
  border = NA,
  space = 0,
  xaxt = "n",
  ylab = "Admixture proportion"
)
separators <- tapply(bp, pop_group, range)
separators <- sapply(separators, function(x) x[2])
separators <- separators[-length(separators)]

abline(v = separators + 0.5, col = "white", lwd = 1)

rect(
  xleft = bp - 0.5,
  xright = bp + 0.5,
  ybottom = -0.06,
  ytop = 0,
  col = pop_colors_ngsadmix[as.character(pop_group)],
  border = NA,
  xpd = TRUE
)
group_centers <- tapply(bp, pop_group, mean)

axis(
  1,
  at = group_centers,
  labels = pop_levels,
  tick = FALSE,
  las = 2,
  cex.axis = 0.8,
  line = 1   # fix overlap
)

#####################################
#######map of pie charts of admixture 
#####################################

ngsADMIX_files <- list.files(
  path = "/media/ssd/Bioinformatics/p_tridactylus_10/downstream_analyses/NGSadmix/NoMisaligned_samples/",
  pattern = "qopt",
  full.names = TRUE
)

k3_files <- ngsADMIX_files[grepl("k3", ngsADMIX_files)]

data_k3 <- read.table(k3_files[1])

# Give the two ancestry components names
colnames(data_k3) <- c("K1", "K2","K3")
meta_map_k3 <- meta_noMisaligned[match(samples_noMisaligned, meta_noMisaligned$strpID), ]

# Add sample IDs in the ORIGINAL NGSadmix order
ngsadmix_map_k3 <- data.frame(
  sample = samples_noMisaligned,
  K1 = data_k3$K1,
  K2 = data_k3$K2,
  K3 = data_k3$K3,
  State_Province = meta_map_k3$State_Province,
  longitude=meta_map_k3$longitude,
  latitude=meta_map_k3$latitude
)

ggplot() +
  geom_sf(
    data = world,
    fill = "grey100",
    color = "grey50",
    linewidth = 0.3
  ) +
  geom_scatterpie(
    aes(
      x = longitude,
      y = latitude
    ),
    data = ngsadmix_map_k3,
    cols = c("K1", "K2","K3"),
    pie_scale = 0.35,
    color = NA
  ) +
  scale_fill_manual(
    values = c(
      "K1" = "grey30",
      "K2" = "grey60",
      "K3" = "grey80"
    ),
    name = "Admixture proportion"
  ) +
  coord_sf(
    xlim = c(30, 190),
    ylim = c(47, 70),
    expand = FALSE
  ) +
  theme_minimal()


################################
##evaluating the ngsadmix model 
################################

###############
#Evanno method
###############

#get data


data_all<-list.files("/media/ssd/Bioinformatics/p_tridactylus_10/downstream_analyses/NGSadmix/NoMisaligned_samples/", pattern = ".log", full.names = T)

bigData_all<-lapply(1:180, FUN = function(i) readLines(data_all[i]))
foundset<-sapply(1:180, FUN= function(x) bigData_all[[x]][which(str_sub(bigData_all[[x]], 1, 1) == 'b')])



as.numeric( sub("\\D*(\\d+).*", "\\1", foundset) )

logs<-data.frame(K = rep(1:9, each=20))

#add to it our likelihood values

logs$like<-as.vector(as.numeric( sub("\\D*(\\d+).*", "\\1", foundset) ))

#calculate
#Evanno method can't identify the best number of K if it's K=1, so it has its limitations. 

library(dplyr)


summary_df <- logs %>%
  group_by(K) %>%
  summarise(
    mean_ll = mean(like),
    sd_ll = sd(like),
    .groups = "drop"
  ) %>%
  arrange(K)

summary_df$deltaK <- NA_real_
for (k in 2:(nrow(summary_df)-1)) {
  L_second <- summary_df$mean_ll[k + 1] -
    2 * summary_df$mean_ll[k] +
    summary_df$mean_ll[k - 1]
  
  summary_df$deltaK[k] <- abs(L_second) / summary_df$sd_ll[k]
} #gives the same result as clumpak! 




