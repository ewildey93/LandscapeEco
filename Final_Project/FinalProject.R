library(dplyr)
library(tigris)
library(sf)
library(stringr)
library(lme4)
library(performance)
library(tidyr)
library(terra)
library(landscapemetrics)
library(purrr)
library(car)
library(ggplot2)
library(fastDummies)
library(emmeans)

# Enable caching so you don't re-download the shapefile every session
options(tigris_use_cache = TRUE)


speciestraits <- read.csv("./Final_Project/Scale_Of_Effect_Data/species_traits.csv")
regionalhiprob <- read.csv("./Final_Project/Scale_Of_Effect_Data/Regional_NA_Birds_Functional_SoE_hiprob.csv")
regional <- read.csv("./Final_Project/Scale_Of_Effect_Data/Regional_NA_Birds_SoE.csv")




sppregions <- regional%>%group_by(species)%>%summarise(nregions=n())%>%filter(nregions>1)%>%arrange(desc(nregions))
sppmanyregions <- sppregions%>%filter(nregions >= 12)
#ecological specialization index
regionsandtraits <- regionalhiprob%>%group_by(species)%>%mutate(nregions=n())%>%filter(nregions>1)%>%
  left_join(., speciestraits[,c("common_name", "order" ,"family", "habitat","nesting_habitat", "foraging_habitat", "ecological_specialization_index")], by=join_by("species"=="common_name"))
regionsandtraits <- regional%>%group_by(species)%>%mutate(nregions=n())%>%
  left_join(., speciestraits[,c("common_name", "order" ,"family", "habitat","nesting_habitat", "foraging_habitat", "ecological_specialization_index")], by=join_by("species"=="common_name"))
unique(regionsandtraits$species)
table(regionsandtraits$family)

# Sittidae <- regionsandtraits%>%filter(family=="Sittidae")
# Parulidae <- regionsandtraits%>%filter(family=="Parulidae")
sppmanyregions2 <- regionsandtraits%>%filter(species %in% sppmanyregions$species)
hist(sppmanyregions2$ecological_specialization_index)

#read in bird conservation regions
bcrs <- list.files(path = "./Final_Project/Scale_Of_Effect_Data/SoE_BCR_shapefiles", pattern = "\\.shp$",
           full.names = TRUE)

# 2. Read all shapefiles into a list
bcrs_list <- lapply(bcrs, st_read, quiet = TRUE)

# 3. Name the list elements after the filenames (without .shp)
names(bcrs_list) <- tools::file_path_sans_ext(basename(bcrs))
# Download all US states (cb = TRUE gives simplified cartographic boundaries; 
# use resolution = "500k", "5m", or "20m")
us_states <- states(cb = TRUE, resolution = "20m")








#make a long table with each SOE in the same column (foraging, nesting and habitat) 
sppmanyregionslong <- sppmanyregions2%>%
  pivot_longer(., cols=starts_with("mscale"), names_to = "habitattype", names_prefix = "mscale_", values_to = "SOE")%>%
  drop_na()%>%group_by(bcr)%>%add_count()%>%filter(n>10)%>%select(-n)%>%ungroup()%>%group_by(species)%>%
  add_count()%>%filter(n>10)%>%dplyr::select(-n)
#Precip, net primary productivity, temperature, global human modification, protected areas?, cropland?
#get only BCRs from the dataset
bcrstudyarea <- bcrs_list[tolower(gsub(x=names(bcrs_list), pattern = " |/|-|_", replacement="")) %in% unique(sppmanyregionslong$bcr)]
BCRs <- do.call(rbind, bcrstudyarea)%>%mutate(BCR=tolower(gsub(x = bcr_lb_, pattern = " |/|-", replacement="")))
BCRs$bcr_lbl <- as.integer(BCRs$bcr_lbl)
BCRs2 <- BCRs%>%select(bcr_lbl, bcr_lb_, globald, BCR)

#read in environmental variables from GEE
env.covs <- read.csv("./Final_Project/BCR_zonal_stats.csv")%>%select(-contains(c("name", "SHAPE", ".geo", "system", "beta")))
#and landcover .shps
lcBCRfiles <- list.files("C:/Users/eliwi/Documents/GeoSpatial", pattern = "clipped_BCR", full.names = T)
lcBCRlist <- sprc(lapply(lcBCRfiles, function (x) rast(x)))
lcBCR <- merge(lcBCRlist)
plot(lcBCR)
coltab(lcBCR)
lcUrban <- classify(lcBCR, matrix(c(17, 1), ncol = 2), others = 0)

# 2. Ensure both layers share the exact same projected CRS (in meters)
polys <- st_transform(BCRs, crs(lcBCR))

# 3. Verify the raster is valid (integer classes, projected CRS)
# Check CRS (must be projected, e.g., UTM or Albers, NOT longlat/degrees)
crs(lcBCR, describe = TRUE)

# Check data type (should be INT, not FLT/float)
datatype(lcBCR)

# 4. Calculate Aggregation Index at the landscape level for each polygon

ai_results <- map_dfr(seq_len(nrow(polys)), function(i) {
  single_poly <- polys[i, ]
  r_sub <- crop(lcBCR, vect(single_poly))
  
  res <- sample_lsm(landscape = r_sub, y = single_poly, what = "lsm_l_ai", plot_id=)
  res$plot_id <- i
  
  gc() # Clear memory after each polygon
  return(res)
})

ai_urban <- map_dfr(seq_len(nrow(polys)), function(i) {
  single_poly <- polys[i, ]
  r_sub <- crop(lcUrban, vect(single_poly))
  res <- sample_lsm(landscape = r_sub, y = single_poly, what = "lsm_l_ai", plot_id=)
  res$plot_id <- i
  
  gc() # Clear memory after each polygon
  return(res)
})

# 5. (Optional) Join the results back to your original polygon attributes
ai_results <- ai_results%>%rename("aggregationidx"="value")
ai_urban <- ai_urban%>%rename("aiurban"="value")

polys_with_ai <- polys %>%
  mutate(plot_id = row_number()) %>%
  left_join(ai_results[,c("aggregationidx", "plot_id")], by = "plot_id")%>%
  left_join(ai_urban[,c("aiurban", "plot_id")], by= "plot_id")

BCRS.envcovs <- left_join(polys_with_ai, env.covs)
BCRS.envcovs2 <- BCRS.envcovs%>%select("bcr_lbl", "BCR", "aggregationidx", "aiurban", ends_with(c("_mean", "_stdDev")))%>%
  st_drop_geometry()%>%group_by(bcr_lbl, BCR)%>%
  summarise(across(.cols = everything(), .fns = ~mean(.x, na.rm=TRUE), .names = "{.col}"))
#join environmental covariates to species data
modelingDF <- left_join(sppmanyregionslong, BCRS.envcovs2, by=join_by("bcr"=="BCR"))
table(is.na(modelingDF$precip_bio12_stdDev))
#remove GEE band name from column name
colnames(modelingDF)[15:26] <- gsub(x = colnames(modelingDF)[15:26], pattern = "_[^_]*_", replacement = "")
modelingDF <- modelingDF%>%mutate(across(.cols = contains(c("aggregation", "aiurba","mean", "stdDev")), ~scale(.x), .names = "{.col}_sc"))
modelingDF$synanthrope <- ifelse(modelingDF$habitat == "Human Modified", 1, 0)
saveRDS(modelingDF, "./Final_Project/modelingDF.rds")
modelingDF <- readRDS("./Final_Project/modelingDF.rds")

#split dataset into urban adapted vs urban avoiders
urbanbirds <- modelingDF%>%filter(habitat == "Human Modified")
nonurbanbirds <- modelingDF%>%filter(habitat != "Human Modified")


nobsBCR <- modelingDF%>%ungroup()%>%add_count(bcr, name = "nobs")%>%distinct(bcr, nobs)
BCRS.envcovs <- BCRS.envcovs%>%left_join(., nobsBCR, by=join_by(BCR == bcr))
##############################################################################################################
####                                        plotting env. variables                                       ####
##############################################################################################################


colnames(BCRS.envcovs)


plot(BCRS.envcovs["GHM_gHM_mean"], main=NULL, reset = FALSE)
legend("bottom", title= "GHM Index")
plot(st_geometry(st_transform(us_states, crs=st_crs(BCRS.envcovs))),  lwd = 1.5, add=TRUE)
lower48 <- us_states%>%filter(!(NAME %in% c("Alaska", "Hawaii", "Puerto Rico")))%>%st_transform(., crs=st_crs(BCRS.envcovs))

ggplot() +
  geom_sf(data=BCRS.envcovs, aes(fill=nobs.y)) +
  geom_sf(data=lower48, fill=NA, lwd=0.5) +
  scale_fill_distiller(type = "div", palette = "Greens", direction = 1) +
  theme_void() +
theme(legend.position = "bottom") +
  labs(fill="# of obs.", title = "Bird Conservation Regions") +
  theme(legend.key.width = unit(4, "cm"),
        legend.title = element_text(size = 16, face = "bold"),
        plot.title = element_text(hjust = 0.5, size = 30))



ggsave(filename = "./Final_Project/BCRs.tiff",
       device = "tiff", # tiff or pdf for saving publication-quality figures
       width = 14, # define the width of the plot in your units of choice
       height = 12, # define the height of the plot in your units of choice
       units = "in", # define your units of choice ("in" stands for inches)
       bg="white",
       dpi = 400) # you can control exactly how many dots per inches your plot has, which comes in



ggplot() +
  geom_sf(data=BCRS.envcovs, aes(fill=GHM_gHM_mean)) +
  geom_sf(data=lower48, fill=NA, lwd=0.5) +
  scale_fill_distiller(type = "div", palette = "Spectral") +
  theme_void() +
  theme(legend.position = "bottom") +
  labs(fill="GHM", title = "Global Human Modification") +
  theme(legend.key.width = unit(4, "cm"),
        plot.title = element_text(hjust = 0.5, size = 30))

ggsave(filename = "./Final_Project/GHM.tiff",
       device = "tiff", # tiff or pdf for saving publication-quality figures
       width = 14, # define the width of the plot in your units of choice
       height = 12, # define the height of the plot in your units of choice
       units = "in", # define your units of choice ("in" stands for inches)
       bg="white",
       dpi = 400) # you can control exactly how many dots per inches your plot has, which comes in

ggplot() +
  geom_sf(data=BCRS.envcovs, aes(fill=NPP_Npp_mean)) +
  geom_sf(data=lower48, fill=NA, lwd=0.5) +
  scale_fill_distiller(type = "div", palette = "Spectral") +
  theme_void() +
  theme(legend.position = "bottom") +
  labs(fill="NPP", title = "Net Primary Productivity") +
  theme(legend.key.width = unit(4, "cm"),
        plot.title = element_text(hjust = 0.5, size = 30))

ggsave(filename = "./Final_Project/NPP.tiff",
       device = "tiff", # tiff or pdf for saving publication-quality figures
       width = 14, # define the width of the plot in your units of choice
       height = 12, # define the height of the plot in your units of choice
       units = "in", # define your units of choice ("in" stands for inches)
       bg="white",
       dpi = 400) # you can control exactly how many dots per inches your plot has, which comes in
ggplot() +
  geom_sf(data=BCRS.envcovs, aes(fill=maxtemp_bio05_mean)) +
  geom_sf(data=lower48, fill=NA, lwd=0.5) +
  scale_fill_distiller(type = "div", palette = "Spectral") +
  theme_void() +
  theme(legend.position = "bottom") +
  labs(fill="Temp", title = "Maximum Temperature") +
  theme(legend.key.width = unit(4, "cm"),
        plot.title = element_text(hjust = 0.5, size = 30))

ggsave(filename = "./Final_Project/maxtemp.tiff",
       device = "tiff", # tiff or pdf for saving publication-quality figures
       width = 14, # define the width of the plot in your units of choice
       height = 12, # define the height of the plot in your units of choice
       units = "in", # define your units of choice ("in" stands for inches)
       bg="white",
       dpi = 400) # you can control exactly how many dots per inches your plot has, which comes in
ggplot() +
  geom_sf(data=BCRS.envcovs, aes(fill=meantemp_bio01_mean)) +
  geom_sf(data=lower48, fill=NA, lwd=0.5) +
  scale_fill_distiller(type = "div", palette = "Spectral") +
  theme_void() +
  theme(legend.position = "bottom") +
  labs(fill="Temp", title = "Mean Temperature") +
  theme(legend.key.width = unit(4, "cm"),
        plot.title = element_text(hjust = 0.5, size = 30))

ggsave(filename = "./Final_Project/meantemp.tiff",
       device = "tiff", # tiff or pdf for saving publication-quality figures
       width = 14, # define the width of the plot in your units of choice
       height = 12, # define the height of the plot in your units of choice
       units = "in", # define your units of choice ("in" stands for inches)
       bg="white",
       dpi = 400) # you can control exactly how many dots per inches your plot has, which comes in
ggplot() +
  geom_sf(data=BCRS.envcovs, aes(fill=mintemp_bio06_mean)) +
  geom_sf(data=lower48, fill=NA, lwd=0.5) +
  scale_fill_distiller(type = "div", palette = "Spectral") +
  theme_void() +
  theme(legend.position = "bottom") +
  labs(fill="Temp", title = "Minimum Temperature") +
  theme(legend.key.width = unit(4, "cm"),
        plot.title = element_text(hjust = 0.5, size = 30))

ggsave(filename = "./Final_Project/mintemp.tiff",
       device = "tiff", # tiff or pdf for saving publication-quality figures
       width = 14, # define the width of the plot in your units of choice
       height = 12, # define the height of the plot in your units of choice
       units = "in", # define your units of choice ("in" stands for inches)
       bg="white",
       dpi = 400) # you can control exactly how many dots per inches your plot has, which comes in
ggplot() +
  geom_sf(data=BCRS.envcovs, aes(fill=precip_bio12_mean)) +
  geom_sf(data=lower48, fill=NA, lwd=0.5) +
  scale_fill_distiller(type = "div", palette = "Spectral") +
  theme_void() +
  theme(legend.position = "bottom") +
  labs(fill="Precipitation", title = "Precipitation") +
  theme(legend.key.width = unit(4, "cm"),
        plot.title = element_text(hjust = 0.5, size = 30))

ggsave(filename = "./Final_Project/precip.tiff",
       device = "tiff", # tiff or pdf for saving publication-quality figures
       width = 14, # define the width of the plot in your units of choice
       height = 12, # define the height of the plot in your units of choice
       units = "in", # define your units of choice ("in" stands for inches)
       bg="white",
       dpi = 400) # you can control exactly how many dots per inches your plot has, which comes in

ggplot() +
  geom_sf(data=BCRS.envcovs, aes(fill=aggregationidx)) +
  geom_sf(data=lower48, fill=NA, lwd=0.5) +
  scale_fill_distiller(type = "div", palette = "Spectral") +
  theme_void() +
  theme(legend.position = "bottom") +
  labs(fill="Agg Idx", title = "Aggregation Index") +
  theme(legend.key.width = unit(4, "cm"),
        plot.title = element_text(hjust = 0.5, size = 30))

ggsave(filename = "./Final_Project/AI.tiff",
       device = "tiff", # tiff or pdf for saving publication-quality figures
       width = 14, # define the width of the plot in your units of choice
       height = 12, # define the height of the plot in your units of choice
       units = "in", # define your units of choice ("in" stands for inches)
       bg="white",
       dpi = 400) # you can control exactly how many dots per inches your plot has, which comes in

ggplot() +
  geom_sf(data=BCRS.envcovs, aes(fill=aiurban)) +
  geom_sf(data=lower48, fill=NA, lwd=0.5) +
  scale_fill_distiller(type = "div", palette = "Spectral") +
  theme_void() +
  theme(legend.position = "bottom") +
  labs(fill="Agg Idx", title = "Urban Aggregation Index") +
  theme(legend.key.width = unit(4, "cm"),
        plot.title = element_text(hjust = 0.5, size = 30))

ggsave(filename = "./Final_Project/UrbanAI.tiff",
       device = "tiff", # tiff or pdf for saving publication-quality figures
       width = 14, # define the width of the plot in your units of choice
       height = 12, # define the height of the plot in your units of choice
       units = "in", # define your units of choice ("in" stands for inches)
       bg="white",
       dpi = 400) # you can control exactly how many dots per inches your plot has, which comes in


##############################################################################################################
####                                     Modeling                                                         ####
##############################################################################################################
#its weird because even though its continuous positive i dont think the values are really that continuous
m0 <- glmer(SOE ~ 0 + bcr + (1|family), data =modelingDF, family = Gamma(link = "log"))
m1 <- glmer(SOE ~ 0 +  habitattype + ecological_specialization_index + (1|family) + (1|family:species), data = modelingDF, family = Gamma(link = "log"))
bcr.model <- glmer(SOE ~ 0 + bcr + habitattype + ecological_specialization_index + (1|family) + (1|family:species), data = modelingDF, family = Gamma(link = "log"))
anova(m1, bcr.model, test = "Chisq")

# Estimated marginal means (group intercepts at average covariate values)
emm <- emmeans(bcr.model, ~ bcr)

# Pairwise differences with Tukey p-value adjustment (on the link scale)
pairs(emm)

# Optional: View group intercepts back-transformed to the response scale (e.g., probabilities)
summary(emm, type = "response")



GHM.model <- glmer(SOE ~ 0 + habitattype +  GHMmean_sc *synanthrope + 
               (1|family) + (1|family:species), 
            data = modelingDF, family = Gamma(link = "log"),
            control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))
GHM.urban <- glmer(SOE ~ 0 + habitattype + ecological_specialization_index + GHMmean_sc + 
                     (1|family) + (1|family:species), 
                   data = urbanbirds, family = Gamma(link = "log"))
GHM.nonurban <- glmer(SOE ~ 0 + habitattype + ecological_specialization_index + GHMmean_sc + 
                        (1|family) + (1|family:species), 
                      data = nonurbanbirds, family = Gamma(link = "log"))
  
NPP.model <- glmer(SOE ~ 0 + habitattype + ecological_specialization_index + NPPmean_sc + 
                                  (1|family) + (1|family:species), 
                                data = modelingDF, family = Gamma(link = "log"))
mintemp.model <- glmer(SOE ~ 0 + habitattype + ecological_specialization_index + mintempmean_sc + 
                     (1|family) + (1|family:species), 
                   data = modelingDF, family = Gamma(link = "log"))
meantemp.model <- glmer(SOE ~ 0 + habitattype + ecological_specialization_index + meantempmean_sc + 
                     (1|family) + (1|family:species), 
                   data = modelingDF, family = Gamma(link = "log"))
maxtemp.model <- glmer(SOE ~ 0 + habitattype + ecological_specialization_index + maxtempmean_sc + 
                     (1|family) + (1|family:species), 
                   data = modelingDF, family = Gamma(link = "log"))
precip.model <- glmer(SOE ~ 0 + habitattype + ecological_specialization_index + precipmean_sc + 
                        (1|family) + (1|family:species), 
                      data = modelingDF, family = Gamma(link = "log"))
ai.model <- glmer(SOE ~ 0 + habitattype + ecological_specialization_index + aggregationidx_sc + 
                    (1|family) + (1|family:species), 
                  data = modelingDF, family = Gamma(link = "log"))

all.model <- glmer(SOE ~ 0 + habitattype + ecological_specialization_index + 
                     GHMmean_sc * synanthrope + 
                      mintempmean_sc + 
                      aggregationidx_sc +
                     (1|family) + (1|family:species), 
                   data = modelingDF, family = Gamma(link = "log"),
                   control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))



summary(bcr.model)
summary(GHM.model)
check_collinearity(GHM.model)
allFit(GHM.model)
summary(GHM.urban)
summary(GHM.nonurban)
summary(NPP.model)
summary(mintemp.model)
summary(meantemp.model)
summary(maxtemp.model)
summary(precip.model)
summary(ai.model)
summary(aiurban.model)
summary(all.model)


ranefs.familyspp <- data.frame(ranef(m1)[[1]]) #individual's deviation from the population-level (fixed-effect) coefficient
hist(ranefs.familyspp[,1], main = colnames(ranefs.familyspp)[1], breaks = 30)

ranefs.spp <- data.frame(ranef(m1)[[2]]) #individual's deviation from the population-level (fixed-effect) coefficient
hist(ranefs.spp[,1], main = colnames(ranefs.spp)[1], breaks = 30)



fixef(bcr.model)[1:26]
ranef(m1)
gsub(x = names(fixef(bcr.model))[1:26], pattern = "bcr", replacement = "")
fixedef <- data.frame(BCR=gsub(x = names(fixef(bcr.model))[1:26], pattern = "bcr", replacement = ""), beta=exp(fixef(bcr.model))[1:26])
bcrstudyarea <- left_join(BCRs, fixedef)
bcrstudyarea$BCR[which(is.na(bcrstudyarea$beta))]
plot(bcrstudyarea["beta"], reset = FALSE)
plot(st_geometry(st_transform(us_states, crs=st_crs(bcrstudyarea))),  lwd = 2.5, add=TRUE)

ggplot() +
  geom_sf(data=bcrstudyarea, aes(fill=beta)) +
  geom_sf(data=lower48, fill=NA, lwd=0.5) +
  scale_fill_distiller(type = "div", palette = "Spectral") +
  theme_void() +
  theme(legend.position = "bottom") +
  labs(fill=expression(beta)) +
  theme(legend.key.width = unit(4, "cm"),
        legend.title = element_text(size = 24, face = "bold"),
        plot.title = element_text(hjust = 0.5, size = 30))

ggsave(filename = "./Final_Project/BCRresults.tiff",
       device = "tiff", # tiff or pdf for saving publication-quality figures
       width = 14, # define the width of the plot in your units of choice
       height = 12, # define the height of the plot in your units of choice
       units = "in", # define your units of choice ("in" stands for inches)
       bg="white",
       dpi = 400) # you can control exactly how many dots per inches your plot has, which comes in


st_write(bcrstudyarea, "./bcrstudyarea.shp")

###############################################################################################################
###                                   Model Performance                                                    ####
###############################################################################################################
sppmanyregionslong$resids <- residuals(m1)
mse <- mean(residuals(m1, type = "response")^2)
mse

model_performance(m0)
model_performance(bcr.model)
model_performance(GHM.model)
model_performance(mintemp.model)
model_performance(ai.model)
model_performance(bcr.model)$RMSE
model_performance(all.model)
r2(m1)
check_convergence(m1)
check_overdispersion(m1)
check_zeroinflation(m1)
check_singularity(m1)
RMSEs <- sapply(list(bcr.model, GHM.model, mintemp.model, ai.model, all.model), function(x) model_performance(x)$RMSE)
names(RMSEs) <- c("Bird\nConservation\nRegion", "Global\nHuman\nModification", "Minimum\nTemperature", "Aggregation\nIndex", "Global")



#########################################################################################################
####                                       by species                                               #####
#########################################################################################################
spplist <- unique(modelingDF$species)

mintemp.sppmodels <- lapply(spplist, function (sp) { spdf <- modelingDF%>%filter(species == sp) 
glm(SOE ~ 0 + habitattype +  mintempmean_sc , 
      data = spdf, family = Gamma(link = "log"))})
names(mintemp.sppmodels) <- spplist

betasmintemp <- sapply(mintemp.sppmodels, function (m) coef(m)[4])
hist(betasmintemp)
mean(betasmintemp, na.rm=T)



#########################################################################################################
####                                      ghm                                                   #####
#########################################################################################################
modelingDF <- left_join(regionsandtraits, BCRS.envcovs2, by=join_by("bcr"=="BCR"))
table(is.na(modelingDF$precip_bio12_stdDev))
#remove GEE band name from column name
colnames(modelingDF)[53:64] <- gsub(x = colnames(modelingDF)[53:64], pattern = "_[^_]*_", replacement = "")
modelingDF <- modelingDF%>%mutate(across(.cols = contains(c("aggregation", "aiurba","mean", "stdDev")), ~scale(.x), .names = "{.col}_sc"))
modelingDF$synanthrope <- ifelse(modelingDF$habitat == "Human Modified", 1, 0)

ghm.model <- glm(selected_developed_low_intensity ~  GHMmean_sc * synanthrope, 
                       data = modelingDF, family = Gamma(link = "log"))
summary(ghm.model)

library(marginaleffects)
plotdf <- plot_predictions(GHM.model, condition = c("GHMmean_sc", "synanthrope"), re.form = NA, draw=FALSE)
ggplot(plotdf, aes(x=GHMmean_sc, y=estimate, color=synanthrope, group=synanthrope)) + geom_line(lwd=2) +
  geom_ribbon(aes(ymin=conf.low, ymax=conf.high, fill=synanthrope), alpha=0.7, lwd=2) +
  scale_fill_brewer(palette="Set2", 
                    labels = c(
                      "1" = "Yes",
                      "0" = "No"
                    )) +
  scale_color_brewer(palette="Set2",
                     labels = c(
                       "1" = "Yes",
                       "0" = "No"
                     )) +
  labs(y="SoE",
       color="Urban Adapted",
       fill="Urban Adapted",
       x= "Global Human Modification") +
  theme(
    panel.background = element_blank(),
    axis.line = element_line(color = "black"), # Optional: adds black axis lines back
    axis.title = element_text(size = 28, face = "bold"),
    axis.text = element_text(size = 22),
    legend.title = element_text(size = 28, face = "bold"),
    legend.text = element_text(size = 22),
    # Size of the colored boxes/symbols in the legend
    legend.key.size = unit(2, "cm") 
  ) + 
  guides(fill = guide_legend(reverse = TRUE),
         color = guide_legend(reverse = TRUE))

ggsave(filename = "./Final_Project/GHMplot.tiff",
       device = "tiff", # tiff or pdf for saving publication-quality figures
       width = 14, # define the width of the plot in your units of choice
       height = 12, # define the height of the plot in your units of choice
       units = "in", # define your units of choice ("in" stands for inches)
       bg="white",
       dpi = 400) # you can control exactly how many dots per inches your plot has, which comes in


mintempplotdf <- plot_predictions(mintemp.model, condition = c("mintempmean_sc"), re.form = NA, draw=FALSE)
mintempplotdf$temperature <- mintempplotdf$mintempmean_sc * sd(modelingDF$mintempmean) + mean(modelingDF$mintempmean)
ggplot(mintempplotdf, aes(x=temperature, y=estimate), color="#66C2A5") + geom_line(lwd=2) +
  geom_ribbon(aes(ymin=conf.low, ymax=conf.high), fill="#66C2A5", alpha=0.7, lwd=2) +
  labs(y="SoE",
       x= "Minimum Temperature(\u00B0C)") +
  theme(
    panel.background = element_blank(),
    axis.line = element_line(color = "black"), # Optional: adds black axis lines back
    axis.title = element_text(size = 28, face = "bold"),
    axis.text = element_text(size = 22)
  )

ggsave(filename = "./Final_Project/mintempplot.tiff",
       device = "tiff", # tiff or pdf for saving publication-quality figures
       width = 14, # define the width of the plot in your units of choice
       height = 12, # define the height of the plot in your units of choice
       units = "in", # define your units of choice ("in" stands for inches)
       bg="white",
       dpi = 400) # you can control exactly how many dots per inches your plot has, which comes in

aiplotdf <- plot_predictions(ai.model, condition = c("aggregationidx_sc"), re.form = NA, draw=FALSE)

ggplot(aiplotdf, aes(x=aggregationidx_sc, y=estimate), color="#FC8D62") + geom_line(lwd=2) +
  geom_ribbon(aes(ymin=conf.low, ymax=conf.high), fill="#FC8D62", alpha=0.7, lwd=2) +
  labs(y="SoE",
       x= "Aggregation Index") +
  theme(
    panel.background = element_blank(),
    axis.line = element_line(color = "black"), # Optional: adds black axis lines back
    axis.title = element_text(size = 28, face = "bold"),
    axis.text = element_text(size = 22)
  )

ggsave(filename = "./Final_Project/aiplot.tiff",
       device = "tiff", # tiff or pdf for saving publication-quality figures
       width = 14, # define the width of the plot in your units of choice
       height = 12, # define the height of the plot in your units of choice
       units = "in", # define your units of choice ("in" stands for inches)
       bg="white",
       dpi = 400) # you can control exactly how many dots per inches your plot has, which comes in






######################################################scrap##############################################
# Check sample sizes across BCR and habitat combinations
table(sppmanyregionslong$bcr, sppmanyregionslong$habitattype)



# Check how many species you have and observations per species
table(sppmanyregionslong$species)


tolower(gsub(x = bcrs_list[["Sierra Madre Occidental"]][["bcr_lb_"]], pattern = " |/|-", replacement=""))
test <- lapply(bcrs_list, function(x) x[tolower(gsub(x=unique(x$bcr_lb_), pattern = " |/|-", replacement="")) %in% unique(sppmanyregionslong$bcr)])
st_crs(bcrstudyarea[[]])
test2 <- bcrs_list[tolower(gsub(x=names(bcrs_list), pattern = " |/|-|_", replacement="")) %in% unique(sppmanyregionslong$bcr)]

#dispersal data
table(is.na(speciestraits$natal_dispersal_median))
table(is.na(speciestraits$natal_dispersal_maximum))
table(is.na(speciestraits$natal_dispersal_distance))

dispersaldata <- speciestraits%>%filter(!is.na(natal_dispersal_distance)|!is.na(natal_dispersal_median)|!is.na(natal_dispersal_maximum))%>%
  select(common_name, family, natal_dispersal_median, natal_dispersal_maximum, natal_dispersal_distance)

#Filter Sittidae and Parulidae to eastern US to see which birds have multiple regions in the eastern US
SittidaeEast <- Sittidae%>%filter(bcr %in% unique(bcreast$BCR))
table(SittidaeEast$bcr)
ParulidaeEast <- Parulidae%>%filter(bcr %in% unique(bcreast$BCR))%>%
  pivot_longer(., cols=starts_with("mscale"), names_to = "habitattype", names_prefix = "mscale_", values_to = "SOE")%>%drop_na()
table(ParulidaeEast$bcr)

rangewidehiprob <- read.csv("./Final_Project/Scale_Of_Effect_Data/Rangewide_NA_Birds_Functional_SoE_hiprob.csv")
rangewide <- read.csv("./Final_Project/Scale_Of_Effect_Data/Rangewide_NA_Birds_SoE.csv")

regional <- read.csv("./Final_Project/Scale_Of_Effect_Data/Regional_NA_Birds_SoE.csv")
regionallong <- regional%>%pivot_longer(., cols=starts_with(c("selected_", "probability_")), names_to = c(".value", "landcover"), names_pattern = "^([^_]+)_(.*)$")
hist(regionallong$selected)

unique(gsub(x = colnames(regional)[3:42], pattern="^[^_]+_", replacement = ""))

# Dissolve state borders into a single outer boundary polygon
eastern_outline <- st_union(eastern_us_custom)


r_sub <- crop(lcBCR, vect(polys[1, ]))
ncell(r_sub)

PasseriformesEast <- regionsandtraits%>%filter(bcr %in% unique(bcreast$BCR) & order == "Passeriformes")%>%
  pivot_longer(., cols=starts_with("mscale"), names_to = "habitattype", names_prefix = "mscale_", values_to = "SOE")%>%drop_na()



plotdf <- plot_predictions(GHM.model, condition = c("GHMmean_sc", "synanthrope"), re.form = NA, draw=FALSE)
range(plotdf$GHMmean_sc)


ggplot(modelingDF, aes(x=as.factor(synanthrope), y=ecological_specialization_index)) + geom_boxplot()
