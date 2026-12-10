
### ---- Sections 0 is required to run everything ---- ###

### ---- Sections 1-2-3 can be skipped, they cover data preparation ---- ###

### ---- Sections 4-5-6 cover the statistical analysis ---- ###



# 0 - SCRIPT PREPARATION ----

.start_time <- Sys.time() #Set the clock!




packages <- c(
  # Operate with data
  "openxlsx", "readxl", "writexl", "dplyr", "tidyr", "tidyverse", "purrr", "tibble", "broom",
  
  # Occurrence data
  "rgbif", "askpass", "BiocManager", "remotes", 
  
  # Maps and variables
  "terra", "sf", "geodata", "rnaturalearth", "exactextractr",
  
  # Models 
  "ape", "phylolm", "phytools", 
  
  # Plots
  "ggplot2", "viridis", "corrplot",
  
  # Wake up!
  "beepr", "here" 
)



# Install and load missing packages
install.packages(setdiff(packages, rownames(installed.packages())))
invisible(lapply(packages, library, character.only = T))


#IF BiocManager and remotes are not present then run all this:

#if (!require("BiocManager", quietly = T)) install.packages("BiocManager", repos = "http://cran.us.r-project.org")
#if (!require("remotes", quietly = T)) install.packages("remotes", repos = "http://cran.us.r-project.org")
#BiocManager::install("ComplexHeatmap")

#packages <- c("rgbif", "askpass", "BiocManager", "remotes", "BeeBDC", "galah")
#install.packages(setdiff(packages, rownames(installed.packages())))
#invisible(lapply(packages, library, character.only = T))
#rm(list = ls())


# Is the directory correct?
here()


# Create folders
directory <- c("figures", "results", "rawdata")
for(name in directory) {
  if (!dir.exists(name)){
    dir.create(name)
  }else{
    print("dir already exists")
  }
}


### YOU SHOULD NOW BE ABLE TO RUN THE SCRIPT
rm(list = ls())
beep()
cat("Required packages installed, now the script should run.\n\n\n")





#---------------------------------------------------------------------------#





# 1 - RAW DATA ----


## 1.1 - Download the data  ----

# Key to search GBIF database
bee_families <- c("Andrenidae", "Apidae", "Colletidae",
                 "Halictidae", "Megachilidae", "Melittidae")


keys <- sapply(bee_families, function(x) {
  name_backbone(name = x, rank = "family")$usageKey
})


taxon_info <- name_backbone(name = "Apoidea", class = "Insecta")
print(taxon_info[, c("usageKey", "scientificName", "class", "family")])
my_key <- taxon_info$usageKey

# User info
usethis::edit_r_environ()
pwd <- askpass("Insert GBIF password")
user <- Sys.getenv("GBIF_USER")
email <- Sys.getenv("GBIF_EMAIL")

# It takes a couple of hours -> Zzzz...
download_job <- occ_download(pred_in("familyKey", keys),
                             pred("continent", "EUROPE"),
                             format = "SIMPLE_CSV",
                             user = user,
                             pwd = pwd,
                             email = email)


occ_download_wait(download_job)
beep()
rm(pwd)

# Download the ZIP file and import the data
res <- occ_download_get(download_job)
raw_gbif <- occ_download_import(res)
head(raw_gbif[, c("species", "genus", "family", "decimalLatitude", "decimalLongitude", "year")])



##1.2 - Clean the data ----

# raw_gbif <- readRDS("rawdata/raw_gbif.rds")

clean_gbif <- raw_gbif %>%
  filter(!is.na(decimalLatitude) & !is.na(decimalLongitude)) %>% # Remove empty coordinates
  filter(!is.na(year)) %>%                                       # Remove empty years
  filter(taxonRank == "SPECIES") %>%                             # Remove un-ID species
  filter(decimalLatitude != 0 | decimalLongitude != 0) %>%       # Remove 0,0 (Null Island)
  select(family, genus, species, #Keep the taxonomy
         decimalLatitude, decimalLongitude, #Keep the coordinates
         year, month) %>% #Keep the date and the type of record
  distinct(species,
           decimalLatitude, decimalLongitude, year,
           .keep_all = T) #Remove duplicates: same species, same location, same year

# Save the raw dataset
saveRDS(raw_gbif, "rawdata/raw_gbif.rds")
rm(raw_gbif)
gc()

# Remove Apis mellifera
clean_gbif_2 <- clean_gbif %>%
  filter(species != "Apis mellifera")



## 1.3 - Save data ----
clean_gbif_2 <- clean_gbif_2 %>%
  filter(!is.na(species) & species != "") # Be sure to remove empty species!

clean_gbif_3 <- clean_gbif_2 %>%
  filter(clean_gbif_2$year >= 2010) # Remove old records   

saveRDS(clean_gbif_3, "rawdata/clean_gbif.rds")

# clean_gbif_3 <- readRDS ("rawdata/clean_gbif.rds")

# Species list
species_summary <- clean_gbif_3 %>%
  group_by(family, genus, species) %>%
  summarise(N_records = n(), .groups = "drop") %>%
  arrange(desc(N_records))

write.xlsx(species_summary, "rawdata/species-list-full.xlsx")



## 1.4 - Furhter filters ----
db <- readRDS("rawdata/clean_gbif.rds")

# Filter 1: merge records closer than 1000m
cell_size <- 0.027   # Around 3 km

db <- db %>%
  mutate(
    lat_cell = floor(decimalLatitude / cell_size),
    lon_cell = floor(decimalLongitude / cell_size)
  ) %>%
  distinct(species, lat_cell, lon_cell, .keep_all = T)

# Filter 2: remove rare species (<50 records)
db <- db %>%
  group_by(species) %>%
  filter(n() >= 50) %>%
  ungroup()

# Extract altitude
elev <- elevation_global(res = 0.5, path = tempdir())
coords <- db[, c("decimalLongitude", "decimalLatitude")]
db$elevation <- extract(elev, coords)[, 2]

# Filter 3: remove high altitude species (>1000m average)
db <- db %>%
  group_by(species) %>%
  filter(mean(elevation, na.rm = T) < 1000) %>%
  ungroup()

species_summary <- db %>%
  group_by(family, genus, species) %>%
  summarise(N_records = n(), .groups = "drop") %>%
  arrange(desc(N_records))

saveRDS(db, "rawdata/clean_gbif-altitude.rds")
write.xlsx(species_summary, "rawdata/species-list-filtered.xlsx")

#Finish
rm(list = ls())
gc()
beep()
cat("Data dowloaded and exported.\n\n\n")





#---------------------------------------------------------------------------#





# 2 - LANDUSE & URBAN AFFINITY ----
db <- readRDS("rawdata/clean_gbif-altitude.rds")


# Impervious cover
lc_built <- landcover(var = "built", path = tempdir())

europe_ext <- ext(-30, 60, 28, 70)
lc_crop <- crop(lc_built, europe_ext)
lc_proj <- project(lc_crop, "EPSG:3035")
lc_agg  <- aggregate(lc_proj, fact = 5, fun = mean)

unique_coords <- db %>% distinct(lat_round, lon_round)

pts <- vect(unique_coords, geom = c("lon_round", "lat_round"), crs = "EPSG:4326") %>%
  project("EPSG:3035")

buf_sf <- st_as_sf(buffer(pts, width = 2000))

vals <- exact_extract(lc_agg, buf_sf, fun = "mean")
unique_coords$built <- vals

db <- db %>%
  left_join(unique_coords, by = c("lat_round", "lon_round"))


# Remove NAs
db <- db %>% drop_na(built, elevation)

saveRDS(db, "rawdata/clean_gbif-altitude-built.rds") #875'531 records, 543 species


#Clean the environment
rm(list=ls())
gc()

# Urban affinity
db <- readRDS("rawdata/clean_gbif-altitude-built.rds")
global_mean_built <- mean(db$built, na.rm = T) #0.088 (8%)

species_summary <- db %>%
  group_by(family, genus, species) %>%
  summarise(
    N_records = n(),
    Altitude = mean(elevation, na.rm = T),
    Latitude = mean(decimalLatitude, na.rm = T),
    Built = mean(built, na.rm = T),
    Urban_breadth = IQR(built, na.rm = T),
    .groups = "drop"
  ) %>%
  mutate(
    Urban_affinity_global = Built - global_mean_built)


# Urban preference with convex hulls
db_sf <- st_as_sf(db, coords = c("decimalLongitude", "decimalLatitude"), crs = 4326)

hulls <- db_sf %>%
  group_by(species) %>%
  summarise(geometry = st_union(geometry)) %>%
  mutate(geometry = st_convex_hull(geometry))

chunk_size <- 20
hull_chunks <- split(hulls, ceiling(seq_len(nrow(hulls)) / chunk_size))

built_available <- map_dfr(hull_chunks, .progress = T, function(chunk) {
  st_join(db_sf["built"], chunk["species"]) %>%
    st_drop_geometry() %>%
    group_by(species) %>%
    summarise(built_available = mean(built, na.rm = T))
})

species_summary <- species_summary %>%
  left_join(built_available, by = "species") %>%
  mutate(Urban_preference = Built - built_available)

# Save the data
write.xlsx(species_summary, "rawdata/species-summary.xlsx")


# Temporal trend
species_summary <- read.xlsx("rawdata/species-summary.xlsx")

# Define temporal blocks
db_temp <- db %>%
  mutate(block = case_when(
    year >= 2010 & year <= 2015 ~ "2010-2015",
    year >= 2016 & year <= 2020 ~ "2016-2020",
    year >= 2021 & year <= 2026 ~ "2021-2026"
  )) %>%
  filter(!is.na(block))

# Urban affinity per species per block
ua_blocks <- db_temp %>%
  group_by(species, block) %>%
  summarise(built_block = mean(built, na.rm = T), .groups = "drop") %>%
  mutate(ua_block = built_block - global_mean_built)

# Delta between consecutive blocks
ua_delta <- ua_blocks %>%
  ungroup() %>%
  select(species, block, ua_block) %>%
  pivot_wider(names_from = block, values_from = ua_block) %>%
  mutate(
    delta_1 = `2016-2020` - `2010-2015`,
    delta_2 = `2021-2026` - `2016-2020`
  ) %>%
  rowwise() %>%
  mutate(Temporal_urban_shift = mean(c(delta_1, delta_2), na.rm = T)) %>%
  ungroup() %>%
  select(species, delta_1, delta_2, Temporal_urban_shift)

# Join to species_summary
species_summary <- species_summary %>%
  left_join(ua_delta, by = "species")

# Save the data
write.xlsx(species_summary, "rawdata/species-summary.xlsx")
  


#Finish
rm(list = ls())
gc()
beep()
cat("Final dataset saved.\n\n\n")





#---------------------------------------------------------------------------# 





# 3 - BEE TRAITS ----
sp_list <- read.xlsx("rawdata/species-summary.xlsx")
traits <- read.csv("bee_traits.csv", sep = ";")


# Select traits of interest and join
traits_clean <- traits %>%
  mutate(
    species = Species,
    ITD_F_mm = as.numeric(gsub(",", ".", ITD_F_mm))
  ) %>%
  select(species, ITD_F_mm, Sociality, Voltinism, Lecty, NestingMethod, NestPosition)


# Create a dictionary for taxonomic mismatch
name_dict <- c("Andrena carantonica"  = "Andrena scotica",
               "Andrena similis" = "Andrena croceiventris",
               "Eucera chrysopyga" = "Eucera pollinosa",
               "Halictus confusus"  = "Seladonia confusa",
               "Halictus pollinosus"  = "Seladonia pollinosa",
               "Halictus gemmeus" = "Seladonia gemmea",
               "Halictus leucaheneus" = "Seladonia leucahenea",
               "Halictus smaragdulus" = "Seladonia smaragdula",
               "Halictus subauratus"  = "Seladonia subaurata",
               "Halictus tumulorum"  = "Seladonia tumulorum",
               "Lasioglossum discum" = "Lasioglossum discus",
               "Coelioxys afra"  = "Coelioxys afer",
               "Coelioxys conicus"  = "Coelioxys quadridentatus",
               "Megachile pilidens"  = "Megachile argentata",
               "Tetraloniella dentata" = "Tetralonia dentata",
               "Tetraloniella salicariae" = "Tetralonia salicariae",
               "Pseudapis diversipes" = "Nomiapis diversipes",
               "Dioxys cinctus" = "Dioxys cincta"
               )

sp_list_traits <- sp_list %>%
  mutate(species_traits = recode(species, !!!name_dict)) %>%
  left_join(traits_clean, by = c("species_traits" = "species")) %>%
  select(-species_traits)


# Uniform sociality
sp_list_traits <- sp_list_traits %>%
  mutate(Sociality = case_when(
    Sociality %in% c("eusocial", "polymorphic", "eusocial/solitary", "facultative inquiline",
                     "parasocial (semisocial)") ~ "Eusocial",
    Sociality %in% c("solitary/parasocial (subsocial)", "solitary", "parasocial",
                     "solitary/parasocial (communal)") ~ "Solitary",
    Sociality %in% c("cleptoparasite") ~ "Cleptoparasite",
    Sociality %in% c("obligate inquiline") ~ "Social parasite",
    is.na(Sociality) ~ "Solitary"
  ))
unique(sp_list_traits$Sociality)

# Correct sociality for Stelis
sp_list_traits <- sp_list_traits %>%
  mutate(Sociality = if_else(genus == "Stelis", "Cleptoparasite", Sociality))

# Uniform voltinism
sp_list_traits <- sp_list_traits %>%
  mutate(Voltinism = case_when(
    Voltinism %in% c("univoltine", "univoltine/bivoltine", "univoltine/multivoltine") ~ "Univoltine",
    Voltinism %in% c("multivoltine", "bivoltine", "bivoltine/multivoltine") ~ "Multivoltine",
    is.na(Voltinism) ~ "Univoltine"
  ))
unique(sp_list_traits$Voltinism)

# Uniform parasites
sp_list_traits <- sp_list_traits %>%
  mutate(
    Lecty         = if_else(Sociality %in% c("Cleptoparasite", "Social parasite"), "Parasite", Lecty),
    NestingMethod = if_else(Sociality %in% c("Cleptoparasite", "Social parasite"), "Parasite", NestingMethod),
    NestPosition  = if_else(Sociality %in% c("Cleptoparasite", "Social parasite"), "Parasite", NestPosition)
  )


# Uniform lecty
sp_list_traits <- sp_list_traits %>%
  mutate(Lecty = case_when(
    Lecty %in% c("polylectic", "polylectic/facultative inquiline") ~ "Polylectic",
    Lecty %in% c("oligolectic") ~ "Oligolectic",
    Lecty %in% c("Parasite") ~ "Parasite",
    is.na(Lecty) ~ "Polylectic"
  ))

unique(sp_list_traits$Lecty)

# Uniform nesting method
sp_list_traits <- sp_list_traits %>%
  mutate(NestingMethod = case_when(
    NestingMethod %in% c("excavator") ~ "Excavator",
    NestingMethod %in% c("mason", "renter/mason", "renter/excavator") ~ "Mason",
    NestingMethod %in% c("renter", "renter/facultative inquiline") ~ "Renter",
    NestingMethod %in% c("Parasite") ~ "Parasite",
    is.na(NestingMethod) ~ "Renter"
  ))
unique(sp_list_traits$NestingMethod)

# Uniform nesting position
sp_list_traits <- sp_list_traits %>%
  mutate(NestPosition = case_when(
    NestPosition %in% c("under ground", "under ground/facultative inquiline") ~ "Under ground",
    NestPosition %in% c("above ground", "above ground/facultative inquiline") ~ "Above ground",
    NestPosition %in% c("above ground/under ground", "under ground/above ground") ~ "Both",
    NestPosition %in% c("Parasite") ~ "Parasite",
    is.na(NestPosition) ~ "Above ground"
  ))
unique(sp_list_traits$NestPosition)

#Parasites will be manually assigned with the nest posisition of the host

# Uniform size
sp_list_traits <- sp_list_traits %>%
  mutate(ITD_F_mm = case_when(
    is.na(ITD_F_mm) & genus == "Bombus"    ~ "Large",
    is.na(ITD_F_mm) & genus == "Sphecodes" ~ "Small",
    ITD_F_mm < 2                         ~ "Small",
    ITD_F_mm > 4                         ~ "Large",
    TRUE                                   ~ "Medium"
  ))


write.xlsx (sp_list_traits, "rawdata/species-summary-traits.xlsx")

# IUCN red list status will be uploaded manually. Please, see next sections
# Further adjustments will be done manually

#Finish
rm(list = ls())
gc()
beep()
cat("Final dataset saved.\n\n\n")





#---------------------------------------------------------------------------#





# 4 - DESCRIPTIVE PLOTS ----
db <- readRDS("clean_gbif-altitude-built.rds")
df <- read.xlsx("Final-dataset.xlsx")

# Check
setdiff(df$Species, unique(db$species)) #OK 1'068'942 records, 532 species

# Create my palette
color_dict <- c(
  "Polylectic"  = "#1B7837",
  "Oligolectic" = "#5AAE61",
  "Solitary"       = "#2166AC",
  "Eusocial"       = "#4393C3",
  "Cleptoparasite" = "#92C5DE",
  "Social parasite" = "#D1E5F0",
  "Small" = "#762A83",
  "Medium" = "#9970AB",
  "Large" = "#C2A5CF",
  "Univoltine" = "#B2182B",
  "Bivoltine" = "#D6604D",
  "Multivoltine" = "#F4A582",
  "Excavator" = "#8C510A",
  "Renter" = "#BF812D",
  "Mason" = "#DFC27D",
  "Under ground" = "#01665E",
  "Above ground" = "#35978F",
  "Both" = "#80CDC1",
  "Parasite" = "grey",
  "Not threatened" = "#2ECC71",
  "Threatened" = "#E74C3C"
)

family_colors <- c(
  "Andrenidae"   = "red4",
  "Apidae"       = "gold3",
  "Colletidae"   = "cyan3",
  "Halictidae"   = "green4",
  "Megachilidae" = "pink2",
  "Melittidae"   = "purple4"
)


# Summary table
sum_tab <- bind_rows(
  df %>% count(Size)      %>% rename(Class = Size)      %>% mutate(Trait = "Size"),
  df %>% count(Sociality)     %>% rename(Class = Sociality)     %>% mutate(Trait = "Sociality"),
  df %>% count(Lecty)         %>% rename(Class = Lecty)         %>% mutate(Trait = "Lecty"),
  df %>% count(Nesting_method) %>% rename(Class = Nesting_method) %>% mutate(Trait = "Nesting method"),
  df %>% count(Nest)  %>% rename(Class = Nest)  %>% mutate(Trait = "Nest"),
  df %>% count(Voltinism)  %>% rename(Class = Voltinism)  %>% mutate(Trait = "Voltinism"),
  df %>% count(IUCN2)  %>% rename(Class = IUCN2)  %>% mutate(Trait = "IUCN")
) %>%
  select(Trait, Class, n)

write.xlsx (sum_tab, "rawdata/species-summary-table-traits.xlsx")


summary_traits <- bind_rows(
  df %>% group_by(Class = Size)            %>% mutate(Trait = "Size"),
  df %>% group_by(Class = Sociality)       %>% mutate(Trait = "Sociality"),
  df %>% group_by(Class = Lecty)           %>% mutate(Trait = "Lecty"),
  df %>% group_by(Class = Nesting_method)  %>% mutate(Trait = "Nesting method"),
  df %>% group_by(Class = Nest)            %>% mutate(Trait = "Nest"),
  df %>% group_by(Class = Voltinism)       %>% mutate(Trait = "Voltinism"),
  df %>% group_by(Class = IUCN2)           %>% mutate(Trait = "IUCN")
) %>%
  group_by(Trait, Class) %>%
  summarise(
    n                  = n(),
    Urban_pref_mean    = round(mean(Urban_preference,  na.rm = T), 3),
    Urban_pref_SE      = round(sd(Urban_preference,    na.rm = T) / sqrt(sum(!is.na(Urban_preference))), 3),
    Urban_breadth_mean = round(mean(Urban_breadth,     na.rm = T), 3),
    Urban_breadth_SE   = round(sd(Urban_breadth,       na.rm = T) / sqrt(sum(!is.na(Urban_breadth))), 3),
    Urban_temp_mean    = round(mean(Temporal_urban_shift,    na.rm = T), 3),
    Urban_temp_SE      = round(sd(Temporal_urban_shift,      na.rm = T) / sqrt(sum(!is.na(Temporal_urban_shift))), 3),
    .groups = "drop"
  ) %>%
  mutate(
    `Urban preference`  = paste0(Urban_pref_mean,    " ± ", Urban_pref_SE),
    `Urban breadth`     = paste0(Urban_breadth_mean, " ± ", Urban_breadth_SE),
    `Urban temporal shift`    = paste0(Urban_temp_mean,    " ± ", Urban_temp_SE)
  ) %>%
  select(Trait, Class, n, `Urban preference`, `Urban breadth`, `Urban temporal shift`)

write.xlsx(summary_traits, "results/summary-traits-urban.xlsx")



## 4.1 - Map ----
world <- ne_countries( returnclass = "sf")

ggplot() +
  theme_bw() +
  theme(panel.background = element_rect(fill = "lightcyan")) +
  geom_sf(data = world, fill = "white", color = "darkgrey", linewidth = 0.5) +
  labs(x = "Latitude", y = "Longitude") +
  stat_bin_hex(data = db,
               aes(x = decimalLongitude, y = decimalLatitude),
               bins = 250) +
  scale_fill_viridis(option = "D", trans = "log10", name = "Records (Log10)") +
  coord_sf(xlim = c(-30, 60), ylim = c(28, 70)) +
  theme(text = element_text(size = 15),
        axis.text = element_text(size = 12, color = "black"),
        legend.position = "bottom")

ggsave("figures/map.pdf", width = 30, height = 20, units = "cm")



## 4.2 - Urban per genera ----
ggplot(df, aes(x = Urban_affinity, y = reorder(Genus, Urban_affinity, median), fill = Family)) +
  geom_vline(xintercept = 0, linetype = "solid", color = "black", linewidth = 0.5) +
  geom_boxplot(color = "black", outliers = FALSE, alpha = 0.2) +
  geom_point(aes(color = Family), size = 1.5, alpha = 0.7, position = position_nudge(y = 0),) +
  scale_fill_manual(values = family_colors) +
  scale_color_manual(values = family_colors) +
  labs(x = "Urban affinity", y = "") +
  theme_bw() +
  theme(
    text = element_text(size = 20),
    axis.text.x = element_text(size = 15, color = "black"),
    axis.text.y = element_text(face = "italic", size = 12, color = "black"),
    legend.position = "right"
  ) +
  guides(color = "none")

ggsave("figures/urban-affinity.pdf", width = 18, height = 25, units = "cm")


ggplot(df, aes(x = Urban_breadth, y = reorder(Genus, Urban_breadth, median), fill = Family)) +
  geom_boxplot(color = "black", outliers = FALSE, alpha = 0.2) +
  geom_point(aes(color = Family), size = 1.5, alpha = 0.7, position = position_nudge(y = 0),) +
  scale_fill_manual(values = family_colors) +
  scale_color_manual(values = family_colors) +
  labs(x = "Urban breadth", y = "") +
  theme_bw() +
  theme(
    text = element_text(size = 20),
    axis.text.x = element_text(size = 15, color = "black"),
    axis.text.y = element_text(face = "italic", size = 12, color = "black"),
    legend.position = "right"
  ) +
  guides(color = "none")

ggsave("figures/urban-breadth.pdf", width = 18, height = 25, units = "cm")


ggplot(df, aes(x = Urban_preference, y = reorder(Genus, Urban_preference, median), fill = Family)) +
  geom_vline(xintercept = 0, linetype = "solid", color = "black", linewidth = 0.5) +
  geom_boxplot(color = "black", outliers = FALSE, alpha = 0.2) +
  geom_point(aes(color = Family), size = 1.5, alpha = 0.7, position = position_nudge(y = 0),) +
  scale_fill_manual(values = family_colors) +
  scale_color_manual(values = family_colors) +
  labs(x = "Urban preference", y = "") +
  theme_bw() +
  theme(
    text = element_text(size = 20),
    axis.text.x = element_text(size = 15, color = "black"),
    axis.text.y = element_text(face = "italic", size = 12, color = "black"),
    legend.position = "right"
  ) +
  guides(color = "none")

ggsave("figures/urban-preference.pdf", width = 18, height = 25, units = "cm")


ggplot(df, aes(x = Temporal_urban_shift, y = reorder(Genus, Temporal_urban_shift, median), fill = Family)) +
  geom_vline(xintercept = 0, linetype = "solid", color = "black", linewidth = 0.5) +
  geom_boxplot(color = "black", outliers = FALSE, alpha = 0.2) +
  geom_point(aes(color = Family), size = 1.5, alpha = 0.7, position = position_nudge(y = 0),) +
  scale_fill_manual(values = family_colors) +
  scale_color_manual(values = family_colors) +
  labs(x = "Urban temporal shift", y = "") +
  theme_bw() +
  theme(
    text = element_text(size = 20),
    axis.text.x = element_text(size = 15, color = "black"),
    axis.text.y = element_text(face = "italic", size = 12, color = "black"),
    legend.position = "right"
  ) +
  guides(color = "none")

ggsave("figures/urban-temporal.pdf", width = 18, height = 25, units = "cm")


## 4.3 - Urban per family ----
ggplot(df, aes(x = Urban_affinity, y = reorder(Family, Urban_affinity, median), fill = Family)) +
  geom_vline(xintercept = 0, linetype = "solid", color = "black", linewidth = 0.5) +
  geom_boxplot(color = "black", outliers = FALSE, alpha = 0.2) +
  geom_point(aes(color = Family), size = 1.5, alpha = 0.7, position = position_nudge(y = 0),) +
  scale_fill_manual(values = family_colors) +
  scale_color_manual(values = family_colors) +
  labs(x = "Urban affinity", y = "") +
  theme_bw() +
  theme(
    text = element_text(size = 20),
    axis.text.x = element_text(size = 15, color = "black"),
    axis.text.y = element_text(size = 12, color = "black"),
    legend.position = "none") +
  guides(color = "none")

ggsave("figures/urban-affinity-fam.pdf", width = 15, height = 7, units = "cm")


ggplot(df, aes(x = Urban_breadth, y = reorder(Family, Urban_breadth, median), fill = Family)) +
  geom_boxplot(color = "black", outliers = FALSE, alpha = 0.2) +
  geom_point(aes(color = Family), size = 1.5, alpha = 0.7, position = position_nudge(y = 0),) +
  scale_fill_manual(values = family_colors) +
  scale_color_manual(values = family_colors) +
  labs(x = "Urban breadth", y = "") +
  theme_bw() +
  theme(
    text = element_text(size = 20),
    axis.text.x = element_text(size = 15, color = "black"),
    axis.text.y = element_text(size = 12, color = "black"),
    legend.position = "none") +
  guides(color = "none")

ggsave("figures/urban-breadth-fam.pdf", width = 15, height = 7, units = "cm")


ggplot(df, aes(x = Urban_preference, y = reorder(Family, Urban_preference, median), fill = Family)) +
  geom_vline(xintercept = 0, linetype = "solid", color = "black", linewidth = 0.5) +
  geom_boxplot(color = "black", outliers = FALSE, alpha = 0.2) +
  geom_point(aes(color = Family), size = 1.5, alpha = 0.7, position = position_nudge(y = 0),) +
  scale_fill_manual(values = family_colors) +
  scale_color_manual(values = family_colors) +
  labs(x = "Urban preference", y = "") +
  theme_bw() +
  theme(
    text = element_text(size = 20),
    axis.text.x = element_text(size = 15, color = "black"),
    axis.text.y = element_text(size = 12, color = "black"),
    legend.position = "none") +
  guides(color = "none")

ggsave("figures/urban-preference-fam.pdf", width = 15, height = 7, units = "cm")


ggplot(df, aes(x = Temporal_urban_shift, y = reorder(Family, Temporal_urban_shift, median), fill = Family)) +
  geom_vline(xintercept = 0, linetype = "solid", color = "black", linewidth = 0.5) +
  geom_boxplot(color = "black", outliers = FALSE, alpha = 0.2) +
  geom_point(aes(color = Family), size = 1.5, alpha = 0.7, position = position_nudge(y = 0),) +
  scale_fill_manual(values = family_colors) +
  scale_color_manual(values = family_colors) +
  labs(x = "Urban temporal shift", y = "") +
  theme_bw() +
  theme(
    text = element_text(size = 20),
    axis.text.x = element_text(size = 15, color = "black"),
    axis.text.y = element_text(size = 12, color = "black"),
    legend.position = "none") +
  guides(color = "none")

ggsave("figures/urban-temporal-fam.pdf", width = 15, height = 7, units = "cm")


## 4.4 - Correlations ----
df_plot <- df[,c(5:12)]
cor_matrix <- cor(df_plot, use = "complete.obs")

pdf("figures/corPlot.pdf", width = 7, height = 7)

corrplot(cor_matrix,
         method      = "number",
         type        = "upper",
         insig       = "blank",
         tl.col      = "black",
         tl.srt      = 45,
         diag        = FALSE,
         col         = colorRampPalette(c("darkblue", "grey80", "red4"))(20))

dev.off()


## 4.5 - Distribution traits ----
sum_tab %>%
  ggplot(aes(x = reorder(Class, n), y = n, fill = Class)) +
  geom_col(color = "black", show.legend = FALSE) +
  scale_fill_manual(values = color_dict) +
  facet_wrap(~Trait, scales = "free") +
  coord_flip() +
  labs(x = NULL, y = "Number of species") +
  theme_bw() +
  theme(
    strip.text         = element_text(face = "bold", size = 11),
    axis.text          = element_text(size = 9),
    panel.grid.major.y = element_blank()
  )

ggsave("figures/traits.pdf", width = 25, height = 15, units = "cm")




#Finish
rm(list = ls())
gc()
beep()
dev.off()
cat("Descriptive plots saved.\n\n\n")





#---------------------------------------------------------------------------# 





# 5 - PHYLO MODELS ----
df <- read.xlsx("Final-dataset.xlsx")

# Create my palette
color_dict <- c(
  "Polylectic"  = "#1B7837",
  "Oligolectic" = "#5AAE61",
  "Solitary"       = "#2166AC",
  "Eusocial"       = "#4393C3",
  "Cleptoparasite" = "#92C5DE",
  "Social parasite" = "#D1E5F0",
  "Small" = "#762A83",
  "Medium" = "#9970AB",
  "Large" = "#C2A5CF",
  "Univoltine" = "#B2182B",
  "Bivoltine" = "#D6604D",
  "Multivoltine" = "#F4A582",
  "Excavator" = "#8C510A",
  "Renter" = "#BF812D",
  "Mason" = "#DFC27D",
  "Under ground" = "#01665E",
  "Above ground" = "#35978F",
  "Both" = "#80CDC1",
  "Parasite" = "grey",
  "Not threatened" = "#2ECC71",
  "Threatened" = "#E74C3C"
)

family_colors <- c(
  "Andrenidae"   = "red4",
  "Apidae"       = "gold3",
  "Colletidae"   = "cyan3",
  "Halictidae"   = "green4",
  "Megachilidae" = "pink2",
  "Melittidae"   = "purple4"
)

# Load tree
full_tree <- read.tree("Tree.nwk")
mt <- full_tree[[1]]

# Pruning the tree with our species
tree_pruned <- drop.tip(mt, setdiff(mt$tip.label, df$animal))

# Checks
is.ultrametric(tree_pruned) #Check 1 --> FALSE
tree_pruned <- chronos(tree_pruned) #If FALSE, then do this
is.ultrametric(tree_pruned) #Check 1 --> TRUE
is.rooted(tree_pruned) #Check 2 --> TRUE
mt$edge.length <= 0 #Check 3 --> ALL FALSE
setdiff(tree_pruned$tip.label, df$animal) # --> 0
all(df$animal %in% tree_pruned$tip.label) # --> TRUE

# Remove big tree
rm(mt, full_tree)

# Tree for plotting
df1 <- df[match(tree_pruned$tip.label, df$animal), ] #Reorder species as in the tree
tree_plot <- tree_pruned
correct_lables <- df1$Species
correct_lables <- as.character(correct_lables)
tree_plot$tip.label <- correct_lables #Correct tip labels

#Plot the tree
tip_colors <- family_colors[df1$Family]

pdf("figures/basic-tree.pdf", width = 10, height = 40)
plot(tree_plot,
     cex = 0.5,
     font = 3,
     edge.width = 1,
     show.tip.label = T,
     edge.color = "grey30",
     tip.color = tip_colors,
     label.offset = 0.02)
dev.off()

#Clean the environment
rm(df1, correct_lables)


# Datasets for models
rownames(df) <- df$animal
df_np <- df %>% filter(Lecty != "Parasite")


## 5.1 -  Models ----
model_ua <- phylolm(Urban_affinity ~ N_records + Altitude + Latitude +
                      Size + Sociality + Nest + Voltinism + IUCN2,
                    data  = df,
                    phy   = tree_pruned,
                    model = "lambda", REML = T, boot  = 999)

model_ua_np <- phylolm(Urban_affinity ~ N_records + Altitude + Latitude +
                         Size + Sociality + Voltinism + Lecty + Nest + IUCN2,
                       data  = df_np,
                       phy   = tree_pruned,
                       model = "lambda", REML = T, boot  = 999)

model_ub <- phylolm(Urban_breadth ~ N_records + Altitude + Latitude +
                      Size + Sociality + Nest + Voltinism + IUCN2,
                    data  = df,
                    phy   = tree_pruned,
                    model = "lambda", REML = T, boot  = 999)

model_ub_np <- phylolm(Urban_breadth ~ N_records + Altitude + Latitude +
                         Size + Sociality + Voltinism + Lecty + Nest + IUCN2,
                       data  = df_np,
                       phy   = tree_pruned,
                       model = "lambda", REML = T, boot  = 999)

model_up <- phylolm(Urban_preference ~ N_records + Altitude + Latitude +
                      Size + Sociality + Nest + Voltinism + IUCN2,
                    data  = df,
                    phy   = tree_pruned,
                    model = "lambda", REML = T, boot  = 999)

model_up_np <- phylolm(Urban_preference ~ N_records + Altitude + Latitude +
                         Size + Sociality + Voltinism + Lecty + Nest + IUCN2,
                       data  = df_np,
                       phy   = tree_pruned,
                       model = "lambda", REML = T, boot  = 999)

model_ut <- phylolm(Temporal_urban_shift ~ N_records + Altitude + Latitude +
                      Size + Sociality + Nest + Voltinism + IUCN2,
                    data  = df,
                    phy   = tree_pruned,
                    model = "lambda", REML = T, boot  = 999)

model_ut_np <- phylolm(Temporal_urban_shift ~ N_records + Altitude + Latitude +
                         Size + Sociality + Voltinism + Lecty + Nest + IUCN2,
                       data  = df_np,
                       phy   = tree_pruned,
                       model = "lambda", REML = T, boot  = 999)


## 5.2 - Save results ----
extract_phylolm <- function(model, response) {
  
  sum_m <- summary(model)
  coef_df <- as.data.frame(sum_m$coefficients)
  
  data.frame(
    Response       = response,
    term           = rownames(coef_df),
    `Estimate ± SE` = paste0(round(coef_df$Estimate, 3), " ± ", round(coef_df$StdErr, 3)),
    `t value`      = round(coef_df$t.value, 3),
    p              = ifelse(coef_df$p.value < 0.001, "<0.001", 
                            as.character(round(coef_df$p.value, 3))),
    Lambda         = round(model$optpar, 2),
    R2             = round(sum_m$r.squared, 3),
    Adj_R2         = round(sum_m$adj.r.squared, 3),
    check.names    = F
  )
}

phylo_results <- bind_rows(
  extract_phylolm(model_ua, "Urban affinity"),
  extract_phylolm(model_ua_np, "Urban affnity NP"),
  extract_phylolm(model_ub, "Urban breadth"),
  extract_phylolm(model_ub_np, "Urban breadth NP"),
  extract_phylolm(model_up, "Urban preference"),
  extract_phylolm(model_up_np, "Urban preference NP"),
  extract_phylolm(model_ut, "Urban temporal shift"),
  extract_phylolm(model_ut_np, "Urban temporal shift NP")
)

rownames(phylo_results) <- NULL
write.xlsx(phylo_results, "results/PhyloLM.xlsx", rowNames = F)



## 5.3 - Plots ----
plot_trait_urban <- function(data, response_var, response_label, traits, ref_line = 0) {
  data %>%
    select(all_of(c(response_var, traits))) %>%
    pivot_longer(-all_of(response_var), names_to = "Trait", values_to = "Class") %>%
    ggplot(aes(x = reorder(Class, .data[[response_var]], median),
               y = .data[[response_var]],
               fill = Class)) +
    geom_hline(yintercept = ref_line, linetype = "solid", color = "black", linewidth = 0.6) +
    geom_boxplot(color = "black", outliers = F, alpha = 0.5) +
    geom_point(aes(color = Class), size = 1, alpha = 0.3,
               position = position_jitter(width = 0.2)) +
    scale_fill_manual(values = color_dict) +
    scale_color_manual(values = color_dict) +
    facet_wrap(~Trait, scales = "free") +
    coord_flip() +
    labs(x = NULL, y = response_label) +
    theme_bw() +
    theme(
      strip.text         = element_text(face = "bold", size = 13),
      axis.text          = element_text(size = 12, color = "black"),
      panel.grid.major.y = element_blank(),
      legend.position    = "none"
    )
}

traits <- c("Size", "Sociality", "Voltinism", "Lecty", "Nest", "IUCN2")

plot_trait_urban(df, "Urban_affinity",  "Urban affinity",  traits)
ggsave("figures/model-urban-affinity.pdf", width = 25, height = 10, units = "cm")

p_up <- plot_trait_urban(df, "Urban_preference", "Urban preference", traits)
ggsave("figures/model-urban-preference.pdf", width = 25, height = 10, units = "cm")

p_ub <- plot_trait_urban(df, "Urban_breadth",   "Urban breadth", traits, ref_line = median(df$Urban_breadth, na.rm = T))
ggsave("figures/model-urban-breadth.pdf", width = 25, height = 10, units = "cm")

p_ut <- plot_trait_urban(df, "Temporal_urban_shift",   "Urban temporal shift", traits, ref_line = 0)
ggsave("figures/model-urban-temporal.pdf", width = 30, height = 10, units = "cm")



# Ancestral states

# Create named numeric vector for the trait
trait_vector <- setNames(df$Urban_preference, df$Species)

# Reorder to match the tree tip order
trait_vector <- trait_vector[tree_plot$tip.label]
trait_vector <- na.omit(trait_vector)
species <- names(trait_vector)

# Check alignment
all(names(trait_vector) == tree_plot$tip.label)

# Run Ancestral state
tmp <- fastAnc(tree_plot, trait_vector, vars = T,  CI = T, , method = "ML")
ancestral_states <- tmp$ace #Extract the states

# Plot the reconstructions
pdf("figures/AncState_UrbPr.pdf", width = 10, height = 35)
tree.col <- contMap(tree_plot, trait_vector, plot = F)
tree.col <- setMap(tree.col, colors = c("green4", "white", "grey10"))
plot(tree.col, fsize = 0.5, legend = T)
dev.off()


# Create named numeric vector for the trait
trait_vector <- setNames(df$Urban_breadth, df$Species)

# Reorder to match the tree tip order
trait_vector <- trait_vector[tree_plot$tip.label]
trait_vector <- na.omit(trait_vector)
species <- names(trait_vector)

# Check alignment
all(names(trait_vector) == tree_plot$tip.label)

# Run Ancestral state
tmp <- fastAnc(tree_plot, trait_vector, vars = T,  CI = T, , method = "ML")
ancestral_states <- tmp$ace #Extract the states

# Plot the reconstructions
pdf("figures/AncState_UrbBr.pdf", width = 10, height = 35)
tree.col <- contMap(tree_plot, trait_vector, plot = F)
tree.col <- setMap(tree.col, colors = c("lightblue3", "white", "red4"))
plot(tree.col, fsize = 0.5, legend = T)
dev.off()


# Finish
rm(list = setdiff(ls(), c("df", "db", "color_dict", "family_colors", "sum_tab")))
gc()
beep()
dev.off()
cat("Models run.\n\n\n")





#---------------------------------------------------------------------------# 





# 6 - SIMPLE MODELS ----
df <- read.xlsx("Final-dataset.xlsx")
df_par <- read.xlsx("Final-dataset.xlsx", sheet = "Parasites")


## 6.1 - Stewise LM ----

# Select variables
vars <- c("Urban_breadth","Urban_preference", "Temporal_urban_shift")
predictors <- c("N_records", "Altitude", "Latitude",
                "Size", "Sociality", "Voltinism", "Lecty",
                "Nest", "IUCN2")

extract_coef_table <- function(model_summary) {
  coef_df <- as.data.frame(model_summary$coefficients)
  coef_df$term <- rownames(coef_df)
  rownames(coef_df) <- NULL
  colnames(coef_df) <- c("Estimate", "SE", "t", "p", "term")
  coef_df <- coef_df %>%
    mutate(
      `Estimate ± SE`  = paste0(round(Estimate, 3), " ± ", round(SE, 3)),
      `Test statistic` = round(t, 3),
      P                = ifelse(p < 0.001, "<0.001", as.character(round(p, 3)))
    ) %>%
    select(term, `Estimate ± SE`, `Test statistic`, P)
  return(coef_df)
}

reg_results <- list()

for(var in vars) {
  cat("Processing:", var, "\n")
  
  # Full model
  formula_full <- as.formula(paste(var, "~", paste(predictors, collapse = " + ")))
  lm_full <- lm(formula_full, data = df)
  
  # Stepwise
  lm_step <- step(lm_full, direction = "both", k = 2, trace = 0)
  
  # Estrai summary
  sum_full <- summary(lm_full)
  sum_step <- summary(lm_step)
  
  reg_results[[var]] <- list(
    full = lm_full,
    step = lm_step,
    sum_full = sum_full,
    sum_step = sum_step
  )
  
  cat("  Full R²:", round(sum_full$r.squared, 3),
      "| Step R²:", round(sum_step$r.squared, 3), "\n")
}


# Save results
all_tables <- list()

for(var in vars) {
  
  sum_full <- reg_results[[var]]$sum_full
  sum_step <- reg_results[[var]]$sum_step
  
  tab_full <- extract_coef_table(sum_full) %>%
    mutate(Response = var, Model = "Full") %>%
    select(Response, Model, everything())
  
  tab_step <- extract_coef_table(sum_step) %>%
    mutate(Response = var, Model = "Stepwise") %>%
    select(Response, Model, everything())
  
  all_tables[[paste0(var, "_full")]] <- tab_full
  all_tables[[paste0(var, "_step")]] <- tab_step
}


final_table <- bind_rows(all_tables)
write.xlsx(final_table, "results/LM.xlsx", rowNames = F)



## 6.2 - Parasite T-test ----

# Prepare the data
df_par_long <- df_par %>%
  separate_rows(Hosts, sep = ",") %>%
  mutate(
    Host = trimws(Hosts),
    Host = na_if(Host, "")
  ) %>%
  filter(!is.na(Host)) %>%
  select(Species_P, Parasitism, Host)

head(df_par_long)


# Matching with our species
df_par_long %>%
  mutate(in_df = Host %in% df$Species) %>%
  count(in_df)


# Paired dataset
df_paired <- df_par_long %>%
  filter(Host %in% df$Species) %>%
  left_join(df %>% select(Species, Urban_preference,
                          Urban_breadth, Temporal_urban_shift),
            by = c("Species_P" = "Species")) %>%
  rename(UP_parasite = Urban_preference,
         UB_parasite = Urban_breadth,
         UT_parasite = Temporal_urban_shift) %>%
  left_join(df %>% select(Species, Urban_preference,
                          Urban_breadth, Temporal_urban_shift),
            by = c("Host" = "Species")) %>%
  rename(UP_host = Urban_preference,
         UB_host = Urban_breadth,
         UT_host = Temporal_urban_shift) %>%
  mutate(
    diff_UP = UP_parasite - UP_host,
    diff_UB = UB_parasite - UB_host,
    diff_UT = UT_parasite - UT_host
  )

write.xlsx(df_paired, "rawdata/Paired-parasites.xlsx")

# Test
metrics <- c("UP" = "Urban preference", 
             "UB" = "Urban breadth", 
             "UT" = "Urban temporal shift")

parasite_long <- df_paired %>%
  select(Species_P, Parasitism, Host, UP_parasite, UB_parasite, UT_parasite,
         UP_host, UB_host, UT_host) %>%
  pivot_longer(cols = -c(Species_P, Parasitism, Host),
               names_to = c("Metric", "Group"),
               names_pattern = "(..)_(.*)")

ttest_results <- bind_rows(
  lapply(names(metrics), function(m) {
    
    social <- df_paired %>% filter(Parasitism == "Social parasite") %>% pull(paste0(m, "_parasite"))
    host_s <- df_paired %>% filter(Parasitism == "Social parasite") %>% pull(paste0(m, "_host"))
    
    clepto <- df_paired %>% filter(Parasitism == "Cleptoparasite")  %>% pull(paste0(m, "_parasite"))
    host_c <- df_paired %>% filter(Parasitism == "Cleptoparasite")  %>% pull(paste0(m, "_host"))
    
    bind_rows(
      tidy(t.test(social, host_s, paired = TRUE)) %>%
        mutate(Metric = metrics[m], Comparison = "Social parasite vs Host"),
      tidy(t.test(clepto, host_c, paired = TRUE)) %>%
        mutate(Metric = metrics[m], Comparison = "Cleptoparasite vs Host")
    )
  })
) %>%
  select(Metric, Comparison, estimate, conf.low, conf.high, statistic, p.value) %>%
  mutate(across(where(is.numeric), ~ round(.x, 4)))

write.xlsx(ttest_results, "results/Ttest.xlsx")


# Plot
parasites <- unique(df_paired$Species_P)
hosts     <- unique(df_paired$Host)

df_paired_unique <- df %>%
  filter(Species %in% c(parasites, hosts)) %>%
  left_join(df_paired %>% select(Species_P, Parasitism) %>% distinct(),
            by = c("Species" = "Species_P")) %>%
  mutate(Type = case_when(
    Species %in% hosts               ~ "Host",
    Parasitism == "Cleptoparasite"   ~ "Cleptoparasite",
    Parasitism == "Social parasite"  ~ "Social parasite",
    TRUE ~ NA_character_
  )) %>%
  select(Species, Type, Urban_preference, Urban_breadth, Temporal_urban_shift) %>%
  pivot_longer(cols = c(Urban_preference, Urban_breadth, Temporal_urban_shift),
               names_to = "Metric", values_to = "value") %>%
  mutate(
    Metric = recode(Metric,
                    "Urban_preference" = "Urban preference",
                    "Urban_breadth"    = "Urban breadth",
                    "Temporal_urban_shift"   = "Urban temporal shift"),
    Metric = factor(Metric, levels = c("Urban preference", "Urban breadth", "Urban temporal shift")),
    Type   = factor(Type, levels = c("Cleptoparasite", "Social parasite", "Host"))
  )

ggplot(df_paired_unique, aes(x = Type, y = value, fill = Type)) +
  geom_boxplot(color = "black", outliers = F, alpha = 0.5, width = 0.7) +
  geom_point(aes(fill = Type), size = 2, alpha = 0.3, shape = 21,
             color = "black", position = position_jitter(width = 0.1)) +
  geom_hline(yintercept = 0, linetype = "solid", color = "black", linewidth = 0.5) +
  scale_fill_manual(values = c("Host"           = "gold2",
                               "Cleptoparasite" = "#92C5DE",
                               "Social parasite" = "#D1E5F0")) +
  facet_wrap(~Metric, scales = "free_y") +
  labs(x = NULL, y = NULL) +
  theme_bw() +
  theme(
    strip.text      = element_text(face = "bold", size = 12),
    axis.text       = element_text(size = 10, color = "black"),
    axis.text.x     = element_text(angle = 70, hjust = 1),
    legend.position = "none"
  )

ggsave("figures/host-parasite.pdf", width = 20, height = 20, units = "cm")



## 6.2 - ANOVA family ----

anova_results <- bind_rows(
  aov(Urban_preference ~ Family, data = df) %>% tidy() %>% mutate(Metric = "Urban preference"),
  aov(Urban_breadth    ~ Family, data = df) %>% tidy() %>% mutate(Metric = "Urban breadth"),
  aov(Temporal_urban_shift    ~ Family, data = df) %>% tidy() %>% mutate(Metric = "Urban temporal shift")
)

tukey_results <- bind_rows(
  TukeyHSD(aov(Urban_preference ~ Family, data = df))$Family %>%
    as.data.frame() %>% rownames_to_column("Comparison") %>% mutate(Metric = "Urban preference"),
  TukeyHSD(aov(Urban_breadth    ~ Family, data = df))$Family %>%
    as.data.frame() %>% rownames_to_column("Comparison") %>% mutate(Metric = "Urban breadth"),
  TukeyHSD(aov(Temporal_urban_shift    ~ Family, data = df))$Family %>%
    as.data.frame() %>% rownames_to_column("Comparison") %>% mutate(Metric = "Urban temporal shift")
)

# Save results
wb <- createWorkbook()
addWorksheet(wb, "ANOVA")
addWorksheet(wb, "Tukey")
writeData(wb, "ANOVA", anova_results)
writeData(wb, "Tukey", tukey_results)
saveWorkbook(wb, "results/ANOVA-family.xlsx", overwrite = T)





#---------------------------------------------------------------------------#





#FINISH
gc()
dev.off()
beep(3)
.end_time <- Sys.time()
elapsed <- difftime(.end_time, .start_time, units = "mins")
cat("Script run in", round(elapsed, 3), "minutes \n\n\n")
rm(list = ls())