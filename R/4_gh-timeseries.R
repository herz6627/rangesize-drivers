# library------
library(dplyr)
library(tidyr)


# data upload & clean----- 
hopper_data <- read.csv("data/CGR022.csv") %>% #use CGR022 bc current CGR023 has data missing for 2 years
  rename_with(tolower)

# Species to filter out - katydids, crickets, and unknown
other_species <- c(
  # Katydids (Tettigoniidae)
  "Amblycorypha oblongifolia", "Amblycorypha rotundifolia", "Amblycorypha spp.",
  "Arethaea constricta", "Conocephalus spp.", "Neoconocephalus ensiger",
  "Neoconocephalus robustus", "Neoconocephalus spp.", "Orchelimum spp.",
  "Pediodectes nigromarginatus", "Scudderia furcata",
  "Scudderia spp.", "Scudderia texensis", "Tettigoniidae spp.",
  # Crickets
  "Gryllidae spp.", "Oecanthinae spp.", "Tettigidea lateralis")
# Unknown - doesn't seem like Sarah removed unknowns so I kept them in, but I did remove Conocephalus spp which Sarah didn't remove originally
#"unknown")

# Create grasshopper only df
grasshoppers <- hopper_data %>%
  filter(!species %in% other_species) %>% 
  filter(!grepl(" spp.", species))
unique(grasshoppers$species) #56 species including unknown
# I removed gh's that were only identified to genus level (mostly nymphs)

# # ghop abundance per year/watersheds----
# count_totals_ghop <- grasshoppers %>%
#   group_by(RECYEAR, WATERSHED) %>%
#   summarise(total_cnt = sum(TOTAL, na.rm = TRUE))

# Count number of samples (year + month + day + watershed + repsite combo) per year/watershed
n_samples_all <- grasshoppers %>%
  distinct(recyear, watershed, recmonth, recday, repsite) %>% #keep only unique combinations of those columns = 1 sample
  group_by(recyear, watershed) %>%
  summarise(n_samples = n(), .groups = "drop")

# Total species abundance count per year x watershed
species_yr_total_ghop_WS <- grasshoppers %>% 
  group_by(species, recyear, watershed) %>% 
  summarise(total_abun = sum(total, na.rm = TRUE),
  .groups = "drop")

# Include sample effort to get mean abun per sample for each species x watershed x year - this doesn't include added 0 counts
# species_yr_total_ghop_WS_se <- species_yr_total_ghop_WS %>%
#   left_join(n_samples_all %>%
#               select(recyear, watershed, n_samples),
#             by = c("recyear", "watershed")) %>%
#   mutate(mean_abundance = total / n_samples)


# Create all species × watershed × year combinations so absent species have zero counts
watershed_years <- n_samples_all %>% #get all watershed x year combos from 2003 onward
  filter(recyear >= 2002)

spp_names = unique(grasshoppers$species) #get species names

species_yr <- crossing(  #create all watershed x year x species combos
  watershed_years,
  species = spp_names
)

# Mean abun per sample for each grasshopper spp x watershed x year combo spanning 2003-2020
grasshopper_species_yr_abun <- species_yr %>%   #join with species abun x watershed x year df
  left_join(
    species_yr_total_ghop_WS,
    by = c("species", "recyear", "watershed")
  ) %>% 
  mutate(
    total_abun = replace_na(total_abun, 0), #replace NA values with 0
    mn_abun_smple = total_abun/n_samples #standardize with sampling effort
  )

# now, combine PVC data with gh time series to make species x year-specific gh densities ---- 
grasshopper_dat <- grasshopper_species_yr_abun[, c("recyear", "watershed", "n_samples", "species", "mn_abun_smple")]
grasshopper_dat <- grasshopper_dat %>% 
  rename(n_grasshop = mn_abun_smple)

grasshopper_dat_lastyear <- grasshopper_dat %>% 
  rename(n_grasshop_previous = n_grasshop) %>% 
  select(-n_samples) %>% 
  mutate(recyear = recyear + 1) # modified so that grasshopppers in year previous for 1996 will be NA instead of grasshopper number in year 1991

grasshopperTS_dat <- left_join(grasshopper_dat, grasshopper_dat_lastyear, by = c("recyear", "watershed", "species")) %>% 
  rename(year = recyear) %>%
  filter(year != 2002)


#### Find average abun/sample 2003-2020 for each spp x watershed and each spp x grazing x fire 

# Label watersheds grazed and ungrazed 
grazed <- c("n01a", "n01b", "n04a", "n04d", "n20a", "n20b")
ungrazed <- c("001d", "002c", "002d", "004b", "004f", "020b", "0spb", "0sub")

one <- c("001d", "0spb", "n01a", "n01b")
two <- c("002d", "002c", "0sub")
four <- c("004b", "n04a", "n04d", "004f")
twenty <- c("020b", "n20a", "n20b")

watershed_treatments <- tibble(
  watershed = unique(grasshopper_species_yr_abun$watershed)
) %>%
  mutate(
    Grazing = case_when(
      watershed %in% grazed ~ "grazed",
      watershed %in% ungrazed ~ "ungrazed",
      TRUE ~ NA_character_
    ),
    Fire = case_when(
      watershed %in% one ~ "1",
      watershed %in% two ~ "2",
      watershed %in% four ~ "4",
      watershed %in% twenty ~ "20",
      TRUE ~ NA_character_
    )
  )



pvc_dat <- read_csv( "output/1_dat-all.csv") # this is the pvc data
ghplantlinks01 <- read_csv("output/3_ghplantlinks01.csv") # these are the 0/1 links of specific GH species with specific GH data

plantsp_list <- unique(pvc_dat$species)
watershed_list <- unique(pvc_dat$watershed)
mean_gh <- as.data.frame(cbind(plantsp_list, rep(NA, length(plantsp_list))))
names(mean_gh) <- c("species", "mean_gh")

pvc_dat_new <- NULL
for (i in 1:length(plantsp_list)){
  result <- NA
  if (plantsp_list[i] %in% ghplantlinks01$pl_species) {
  
    temp <- ghplantlinks01[which(plantsp_list[i] == ghplantlinks01$pl_species), 1:31]
  grasshoppers_i <- names(temp[which(temp==1)]) # these are the GH species that consume that paricular plant species 
 # time series data
   grasshopperTS_dat_i <- grasshopperTS_dat [grasshopperTS_dat$species %in% grasshoppers_i, ] # only those GH that consume the plant spcies of interest
  grasshopperTS_dat_i <- grasshopperTS_dat_i %>%
    group_by(year, watershed) %>%
    summarise(
      n_grasshop = sum(n_grasshop),
      n_grasshop_previous = sum(n_grasshop_previous), .groups = "drop_last")
  temp <- pvc_dat[pvc_dat$species == plantsp_list[i], ] %>% 
    left_join(grasshopperTS_dat_i, by= c("year", "watershed") )
  
  # treatment level means
  grasshopper_species_ws_mean <- grasshopperTS_dat_i %>%
    left_join(
      watershed_treatments,
      by = "watershed"
    )     %>%
    group_by( watershed, Grazing, Fire) %>%
    summarise(
      mean_n_grasshop= mean(n_grasshop, na.rm = TRUE),
      .groups = "drop"
    )
  
  # Average abun/sample (2003-2020) for each spp x grazing x fire combo 
  grasshopper_species_treatment_mean <- grasshopper_species_ws_mean %>%
    group_by(Grazing, Fire) %>%
    summarise(
      mean_n_grasshop = mean(mean_n_grasshop, na.rm = TRUE),
      n_watersheds = n(),
      .groups = "drop"
    )
mean_gh[i, 2] <- grasshopper_species_treatment_mean %>%
    filter(Grazing== "grazed", Fire== "1") %>% select(mean_n_grasshop)
  
  } else {temp <- pvc_dat[pvc_dat$species == plantsp_list[i], ] %>% mutate(
    n_grasshop = NA_real_,
    n_grasshop_previous = NA_real_
  ) }
  pvc_dat_new <- rbind(pvc_dat_new, temp)
  temp <- NULL
}


write_csv(pvc_dat_new, "output/4_dat-all-wGHdata.csv")
write_csv(mean_gh, "output/4_mean_gh.csv")
