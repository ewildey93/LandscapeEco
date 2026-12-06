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
library(MASS)
library(car)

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
unique(regionsandtraits$species)
table(regionsandtraits$family)

# Sittidae <- regionsandtraits%>%filter(family=="Sittidae")
# Parulidae <- regionsandtraits%>%filter(family=="Parulidae")
sppmanyregions2 <- regionsandtraits%>%filter(species %in% sppmanyregions$species)
table(sppmanyregions2$primary_lifestyle)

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
  add_count()%>%filter(n>10)%>%select(-n)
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

# 5. (Optional) Join the results back to your original polygon attributes
polys_with_ai <- polys %>%
  mutate(plot_id = row_number()) %>%
  left_join(ai_results, by = "plot_id")

BCRS.envcovs <- left_join(polys_with_ai, env.covs)
BCRS.envcovs2 <- BCRS.envcovs%>%select("bcr_lbl", "BCR", "metric", "value", ends_with(c("_mean", "_stdDev")))%>%
  st_drop_geometry()%>%rename("aggregationidx"="value")%>%group_by(bcr_lbl, BCR)%>%select(-metric)%>%
  summarise(across(.cols = everything(), .fns = ~mean(.x, na.rm=TRUE), .names = "{.col}"))
#join environmental covariates to species data
modelingDF <- left_join(sppmanyregionslong, BCRS.envcovs2, by=join_by("bcr"=="BCR"))
table(is.na(modelingDF$precip_bio12_stdDev))
colnames(modelingDF)[14:25] <- gsub(x = colnames(modelingDF)[14:25], pattern = "_[^_]*_", replacement = "")
modelingDF <- modelingDF%>%mutate(across(.cols = contains(c("mean", "stdDev")), ~scale(.x), .names = "{.col}_sc"))
##############################################################################################################
####                                     Modeling                                                         ####
##############################################################################################################
#its weird because even though its continuous positive i dont think the values are really that continuous
m0 <- glmer(SOE ~ 0 + bcr + (1|family), data =modelingDF, family = Gamma(link = "log"))
m1 <- glmer(SOE ~ 0 + bcr + habitattype +  (1|family) + (1|family:species), data = modelingDF, family = Gamma(link = "log"))
m2 <- glmer(SOE ~ 0 + bcr + habitattype + ecological_specialization_index + (1|family) + (1|family:species), data = modelingDF, family = Gamma(link = "log"))
m3 <- glmer(SOE ~ 0 + bcr + habitattype + ecological_specialization_index + GHMmean_sc + 
              NPPmean_sc + maxtempmean_sc + meantempmean_sc + mintempmean_sc+ 
              precipmean_sc+ (1|family) + (1|family:species), 
            data = modelingDF, family = Gamma(link = "log"))

null_model <- glmer(SOE ~ 0 + habitattype + ecological_specialization_index + (1|family) + (1|family:species), data =modelingDF, family = Gamma(link = "log"))
full_model <- glmer(SOE ~ 0 + bcr + habitattype + ecological_specialization_index + GHMmean_sc + 
                      NPPmean_sc + maxtempmean_sc + meantempmean_sc + mintempmean_sc+ precipmean_sc+ 
                      meantempstdDev_sc + GHMstdDev_sc + NPPstdDev_sc + maxtempstdDev_sc + mintempstdDev_sc +
                      precipstdDev_sc + (1|family) + (1|family:species), 
                    data = modelingDF, family = Gamma(link = "log"))


# try adding each variable in the full model, one by one, to the null model
addterm(null_model, full_model, sorted=TRUE, test="Chisq")

# NOTE: the order of variables below is an EXAMPLE. At each step, add whichever
# variable is ranked best by YOUR addterm() output.

# if there is a variable with support, add it to the next model
m1 <- glmer(SOE ~ 0 + bcr + habitattype + ecological_specialization_index +  (1|family) + (1|family:species), 
            data =modelingDF, family = Gamma(link = "log"), control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))
# check summary, look at the sign and significance of the new variable
summary(m1)

# now check to see if any new terms provide more empirical support
addterm(m1, full_model, test="Chisq", sorted=TRUE)
m2 <- glmer(SOE ~ 0 + bcr + habitattype + ecological_specialization_index + mintempstdDev_sc + (1|family) + (1|family:species), 
            data =modelingDF, family = Gamma(link = "log"), control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))

# check vifs with new term. Don't want VIFs > 4...
# If it is correlated, take it out and move on to the next most important variable in the addterm() result
vif(glm(SOE ~  bcr + habitattype + ecological_specialization_index + mintempstdDev_sc, data =modelingDF, family = Gamma(link = "log")))

# have any signs flipped from the previous model? Are they similar? Still significant?
summary(m2)

addterm(m2, full_model, test="Chisq", sorted=TRUE)

m3 <- glmer(SOE ~ 0 + bcr + habitattype + ecological_specialization_index + mintempstdDev_sc +
              maxtempmean_sc +
            + (1|family) + (1|family:species), 
            data =modelingDF, family = Gamma(link = "log"), control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))
vif(glm(SOE ~  bcr + habitattype + ecological_specialization_index + mintempstdDev_sc + maxtempmean_sc, data =modelingDF, family = Gamma(link = "log")))
summary(m3)

addterm(m3, full_model, test="Chisq", sorted=TRUE)



summary(m1)
summary(m2)
summary(m3)
isSingular(m1)
allFit(m1)

ranefs.familyspp <- data.frame(ranef(m1)[[1]]) #individual's deviation from the population-level (fixed-effect) coefficient
hist(ranefs.familyspp[,1], main = colnames(ranefs.familyspp)[1], breaks = 30)

ranefs.spp <- data.frame(ranef(m1)[[2]]) #individual's deviation from the population-level (fixed-effect) coefficient
hist(ranefs.spp[,1], main = colnames(ranefs.spp)[1], breaks = 30)



fixef(m1)
ranef(m1)
gsub(x = names(fixef(m1))[1:26], pattern = "bcr", replacement = "")
fixedef <- data.frame(BCR=gsub(x = names(fixef(m1))[1:26], pattern = "bcr", replacement = ""), beta=exp(fixef(m1))[1:26])
bcrstudyarea <- left_join(BCRs, fixedef)
bcrstudyarea$BCR[which(is.na(bcrstudyarea$beta))]
plot(bcrstudyarea["beta"], reset = FALSE)
plot(st_geometry(st_transform(us_states, crs=st_crs(bcrstudyarea))),  lwd = 2.5, add=TRUE)

st_write(bcrstudyarea, "./bcrstudyarea.shp")

###############################################################################################################
###                                   Model Performance                                                    ####
###############################################################################################################
sppmanyregionslong$resids <- residuals(m1)
mse <- mean(residuals(m1, type = "response")^2)
mse

model_performance(m0)
model_performance(m1)
model_performance(m2)
r2(m1)
check_convergence(m1)
check_overdispersion(m1)
check_zeroinflation(m1)
check_singularity(m1)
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