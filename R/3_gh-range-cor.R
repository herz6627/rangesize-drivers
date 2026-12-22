# Herzog, Fall 2024

# Load library ------------------------------------------------------------
library(tidyverse)

# load files --------------------------------------------------------------
range_sizes <- read_csv("./output/2_range-size-df.csv")[,2:3] %>% # range sizes
  rename(species = "V1",
         range_est = "V2") 

# welti et al. 2018 data-----
path <- "./data/doi_10_5061_dryad_s6j1822__v20190107/Welti et al. 2018_Online data_Plant-grasshopper networks.xlsx"
sheetnames <- readxl::excel_sheets(path)
sheetnames <- sheetnames[-1] # remove info sheet
mylist <- lapply(sheetnames, readxl::read_excel, path = path) # read in each sheet
names(mylist) <- sheetnames # name the dataframes

# combine matrices into one large matrix with all grasshopper sp and plant sp
fix_rows <- function(M) {
  if (nrow(M) == 0) return(M)                  # skip the empty starting matrix
  rn <- rownames(M)
  rn[!is.na(rn) & rn == "buchloe dactyloides"] <- "bouteloua dactyloides"
  rownames(M) <- rn
  if (anyDuplicated(rn)) M <- rowsum(M, group = rn)
  M
}

sum <- matrix(0, 0, 0)
for (i in seq_along(mylist)) {
  Mat1 <- fix_rows(sum)
  Mat2 <- mylist[[i]] %>% 
    column_to_rownames("...1") %>% 
    as.matrix() %>%
    fix_rows()
  # Get the row and column names 
  rn1 <- rownames(Mat1)
  rn2 <- rownames(Mat2) # since its a tibble gotta extract column
  cn1 <- colnames(Mat1)
  cn2 <- colnames(Mat2)
   # Construct row and column names for the sum matrix
  rnsum <- unique(c(rn1, rn2))
  cnsum <- unique(c(cn1, cn2))
  # Make the matrix of zeros
  sum <- matrix(0, length(rnsum), length(cnsum),
                dimnames = list(rnsum, cnsum))
  # Put all indices of each matrix into a matrix
  # with column 1 being the row name, column 2 being the 
  # column name, and add the results into the sum
  ind <- cbind(rn1[row(Mat1)], cn1[col(Mat1)])
  sum[ind] <- sum[ind] + Mat1[ind]
  ind <- cbind(rn2[row(Mat2)], cn2[col(Mat2)])
  sum[ind] <- sum[ind] + Mat2[ind]
} 

# replace values with 1/0 as values in matrix are now meaningless
sum[sum > 0] <- 1 
sum.welti <- sum
rownames(sum.welti) <- str_to_sentence(rownames(sum.welti))

# grasshopper species in sum.welti with corresponding entry in Campbell/Mulkern
gh_sp_id <- matrix( 
data = c("B auriventris" , "B auriventris",
"H speciosus" , "Hesperotettix speciosus",
"M femurrubrum" , "Melanoplus femurrubrum", 
"M keeleri" , "Melanoplus keeleri",
"M sanguinipus" , "Melanoplus sanguinipes",
"Melan biv"  , "Melanoplus bivittatus"     ,
 "Merm picta" ,  "Merm picta",
"O speciosa" ,  "Orphulella speciosa",  
"P nebrascencis" , "Phoetaliotes nebrascensis",
"H alba"  ,  "Hypochlora alba"   ,
"M scudderi" ,  "Melanoplus scudderi",
"C olivacea"  ,  "Campylacantha olivacea" ,
"S admirabilis" ,"Syrbula admirabilis" ,
"A deorum"  ,    "Ageneotettix deorum" ,
"M differentialis", "M differentialis",
"A xanthoptera" ,  "A xanthoptera",
"M packardii" ,  "M packardii" ,
"A simplex"  ,  "Arphia simplex",     
"H viridis" ,  "Hesperotettix viridis",  
"P brunneri"   , "P brunneri",
"B magna"    ,     "B magna",
"A conspersa" , "A conspersa",  
"P haldemani" , "Pardalophora haldemanii",  
"S lineata"  ,   "S lineata"  ,
 "B gracile"  ,  "B gracile" ,
"E sordidus"    ,  "E sordidus"), ncol= 2, byrow= TRUE)
  

plant_sp_id <- matrix(data= c(            #spelling issues in the campbell and mulkern matrices
  "Vernonia baldwini",  "Vernonia baldwinii",
  "Sporobolus asper",   "Sporobolus compositus",
  "Koeleria pyramidata"  , "Koeleria macrantha" ,
  "Senecio plattensis",   "Packera plattensis",
  "Hedyotis nigricans" ,  "Stenaria nigricans",
  "Festuca octoflora"   ,  "Vulpia octoflora",
  "Buchloe dactyloides" ,  "Bouteloua dactyloides",
  "Agropyron smithii"  ,   "Pascopyrum smithii",
  "Bromus japonicus"  , "Bromus arvensis"  ,
  "Ceanothus cuneatus"  , "Ceanothus cuneatus" ,
  "Chloris truncata"   ,"Chloris truncata" ,
  "Eragrostis spectablis", "Eragrostis spectabilis",
  "Euthamia graminifolia" ,"Euthamia graminifolia",
  "Gaura parviflora"   ,   "Oenothera curtiflora",
  "Louisiana artemisia"  ,"Artemisia ludoviciana",
  "Mimosa nuttallii"  , "Mimosa quadrivalvis",
  "Psoralea tenuiflora" , "Pediomelum tenuiflorum",
  "Salvia spathacea" ,   "Salvia spathacea" ,
  "Andropogon gerardi"  ,"Andropogon gerardii"  ,
  "Andropogon scoparius",  "Schizachyrium scoparium",
  "Anemone canadensis"  ,  "Anemone canadensis",
  "Aster ericoides",     "Symphyotrichum ericoides",
  "Astragalus caryocarpus" ,"Astragalus crassicarpus",
  "Baptisia leucophaea"  , "Baptisia bracteata",
  "Ceanthus ovatus"   ,    "Ceanothus herbaceus",
  "Koeleria cristata"  ,   "Koeleria macrantha",
  "Kuhnia eupatorioides" ,"Brickellia eupatorioides",
  "Panicum scribnerianum" ,"Dichanthelium oligosanthes",
  "Plantago purshii"  ,  "Plantago patagonica" ,
  "Reullia ciliosa"  ,    "Ruellia ciliosa",
  "Ruellia ciliosa"  ,    "Ruellia ciliosa",
  "Schrankia nuttallii" , "Mimosa quadrivalvis",
  "Solidago graminifolia" ,"Solidago graminifolia"

), ncol=2, byrow=TRUE)
matches <- match(colnames(sum.welti), gh_sp_id[, 1])
colnames(sum.welti)[!is.na(matches)] <- gh_sp_id[matches[!is.na(matches)], 2]

# AML adding Campbell and Murken to the range size- number of grasshopper consumers correlation fig
# # Campbell 1974 grasshopper diet data-----
grasshopper_dat_campbell <-
  read_csv("./data/grasshopperDiets/Campbell ghopdiets.csv") %>%
  rename(plant_species = ...1) %>%
  separate_wider_delim(plant_species, delim = " ", names = c("genus", "epithet", NA), too_few = "align_start") %>%  # split columns, removing variety names
  mutate(epithet = case_when(epithet == "sp." ~ "spp.",
                             is.na(epithet) ~ "spp.", # fill in blank epithets with spp.
                             TRUE ~ epithet)) %>%
  unite(plant_species, genus, epithet, remove = F, na.rm = T, sep = " ") # combine genus and epithet, now cleaned



# North Dakota Agricultural Experiment Station (Fargo) & Mulkern, G. B. (1969). Food habits and preferences of grassland grasshoppers of the north central Great Plains. Agricultural Experiment Station, North Dakota State University.
grasshopper_dat_mulkern <-
  read_csv("./data/grasshopperDiets/mulkern ghop diets.csv") %>%
  rename("Campylacantha olivacea"= "Campylacantha olivacea olivacea") %>%
  rename(plant_species = ...1) %>%
  separate_wider_delim(plant_species, delim = " ", names = c("genus", "epithet", NA), too_few = "align_start") %>%  # split columns, removing variety names
  mutate(epithet = case_when(epithet == "sp." ~ "spp.", # clean up epithets
                             TRUE ~ epithet)) %>%
  unite(plant_species, genus, epithet, remove = F, na.rm = T, sep = " ") # combine genus and epithet, now cleaned


library(dplyr)

corrections <- data.frame(
  old_name = plant_sp_id[, 1],
  new_name = plant_sp_id[, 2],
  stringsAsFactors = FALSE
)

grasshopper_dat_campbell <- grasshopper_dat_campbell %>%
  left_join(corrections, by = c("plant_species" = "old_name")) %>%
  mutate(plant_species = coalesce(new_name, plant_species)) %>%
  select(-new_name) %>%
  select(-genus) %>%
  select(-epithet) %>%
separate_wider_delim(plant_species, delim = " ", names = c("genus", "epithet"),
                     cols_remove = FALSE) 

grasshopper_dat_mulkern <- grasshopper_dat_mulkern %>%
  left_join(corrections, by = c("plant_species" = "old_name")) %>%
  mutate(plant_species = coalesce(new_name, plant_species)) %>%
  select(-new_name) %>%
  select(-genus) %>%
  select(-epithet) %>%
  separate_wider_delim(plant_species, delim = " ", names = c("genus", "epithet"),
                       cols_remove = FALSE) 
combined_matrix <- full_join(
  
  # sum.welti
  as.data.frame(sum.welti) %>%
    rownames_to_column("plant_species") %>%
    pivot_longer(
      -plant_species,
      names_to = "grasshopper_species",
      values_to = "welti"
    ),
  
  # Campbell
  grasshopper_dat_campbell %>%
    select(plant_species, where(is.numeric)) %>%
    pivot_longer(
      -plant_species,
      names_to = "grasshopper_species",
      values_to = "campbell"
    ),
  
  by = c("plant_species", "grasshopper_species")
) %>%
  mutate(
    welti = replace_na(welti, 0),
    campbell = replace_na(campbell, 0),
    value = welti + campbell
  ) %>%
  select(plant_species, grasshopper_species, value) %>%
  pivot_wider(
    names_from = grasshopper_species,
    values_from = value,
    values_fill = 0
  ) %>%
  column_to_rownames("plant_species") %>%
  as.matrix()

combined_matrix <- full_join(
  
  # 1. Existing combined matrix
  as.data.frame(combined_matrix) %>%
    rownames_to_column("plant_species") %>%
    pivot_longer(
      -plant_species,
      names_to = "grasshopper_species",
      values_to = "combined"
    ),
  
  # 2. Mulkern data
  grasshopper_dat_mulkern %>%
    select(plant_species, where(is.numeric)) %>%
    pivot_longer(
      -plant_species,
      names_to = "grasshopper_species",
      values_to = "mulkern"
    ),
  
  by = c("plant_species", "grasshopper_species")
)  %>%
  mutate(
    combined = replace_na(combined, 0),
    mulkern = replace_na(mulkern, 0),
    value = combined + mulkern
  ) %>%
  select(plant_species, grasshopper_species, value) %>%
  filter(plant_species != "Ruellia ciliosa") %>% # this species is not present at konza, so we have no range size data for it
   pivot_wider(
    names_from = grasshopper_species,
    values_from = value,
    values_fill = 0
  ) %>%
  column_to_rownames("plant_species") %>%
  as.matrix()

combined_matrix[combined_matrix>0] <- 1 # ok, this is a matrix of zeros and ones that represent which grasshopper species consumes which plant species
rownames(combined_matrix) <- str_to_sentence(rownames(combined_matrix)) 
colnames(combined_matrix) <- str_to_sentence(colnames(combined_matrix)) 

rownames(combined_matrix)[which(rownames(combined_matrix) == "Agropyron smithii")] <- "Pascopyrum smithii"
rownames(combined_matrix)[which(rownames(combined_matrix) == "Festuca octoflora")] <- "Vulpia octoflora"
rownames(combined_matrix)[which(rownames(combined_matrix) == "Hedyotis nigricans")] <- "Stenaria nigricans"
rownames(combined_matrix)[which(rownames(combined_matrix) == "Senecio plattensis")] <- "Packera plattensis"

ghplantlinks01 <- as.data.frame(combined_matrix)
ghplantlinks01$pl_species <- rownames(combined_matrix) 

ghplantlinks01 <- ghplantlinks01[-grep(" spp", ghplantlinks01$pl_species),]# remove plant name that contain " spp"; i.e., rows that contain " spp" 
rownames(ghplantlinks01) <- NULL
ghplantlinks01 <- ghplantlinks01 %>% #rename(new = old)
  rename( "Arphia conspersa" = "A conspersa", 
          "Arphia xanthoptera" = "A xanthoptera", 
          "Boopedon auriventris" = "B auriventris",
          "Boopedon gracile" = "B gracile",
          "Brachystola magna" = "B magna", 
          "Encoptolophus sordidus"= "E sordidus" , 
          "Hippiscus ocelote"=  "Hippiscus rugosus",
          "Melanoplus differentialis" = "M differentialis", 
          "Melanoplus packardii" = "M packardii",
          "Mermiria picta"  = "Merm picta"  , 
          "Paratylotropidia brunneri"= "P brunneri",
          "Schistocerca lineata"= "S lineata"
  )
write_csv(ghplantlinks01, "output/3_ghplantlinks01.csv")

# make the grasshopper names match those in the fucking GH-timeseries

# how many grasshopper species eat a plant species
pl_gh_links <- rowSums(combined_matrix)
names(pl_gh_links) <- str_to_sentence(names(pl_gh_links)) # format species names to match
pl_gh_links <- data.frame(species= names(pl_gh_links),gh_links= as.numeric(pl_gh_links))
rownames(pl_gh_links) <- NULL

# Begin matching grasshopper and plant data-------------------------------------------------------------------

## correlation between links and range size --------------------------------
pl_gh_links <- pl_gh_links %>%
  as_tibble() %>% 
  mutate(species = str_replace_all(species, "spp.", "spp")) %>% 
  separate(species, c("genus", "epithet"), remove = F) %>% 
  mutate(id_level = case_when(
    epithet == "spp" ~ "genus",
    epithet != "spp" ~ "species"
  )) %>% 
  left_join(range_sizes) %>% 
  filter(gh_links != 0) # dont care about the sp that gh dont eat



range_sizes$genus <- sub(" .*", "", range_sizes$species)

# temp1 <- range_sizes %>% #filter data to just species and range size
#   distinct() %>% 
#   filter(genus %in% unique(pl_gh_links$genus)) %>%  # filter genera to those found in grasshoppers
#   left_join(dplyr::select(pl_gh_links, species, gh_links, id_level))
# 
# temp2 <- temp1 %>% # add link data for genus level observations
#   filter(is.na(gh_links)) %>% # filter to species missing link data
#   dplyr::select(-c(gh_links, id_level)) %>% 
#   filter(genus != "Carex") %>% # for Carex, the number of links was differnet for mulkern vs. campell
#   left_join(dplyr::select(
#     filter(pl_gh_links, epithet == "spp") # filter to only those observations at the genus level
#     , genus, gh_links, id_level), by = "genus") %>%  # NOTE there may be discrepancies due to multiple genus matches
#   filter(!is.na(gh_links)) # filter to species *not* missing link data
# 
# range_gh_dat <- temp1 %>% # combine data
#   filter(!is.na(gh_links)) %>% # filter to species *not* missing link data
#   bind_rows(temp2)  # add to first table
# 
# range_gh_dat <- left_join(range_sizes, range_gh_dat, by= c("species","genus", "range_est" ), relationship= "one-to-one") 
# range_gh_dat$gh_links[is.na(range_gh_dat$gh_links)] <- 0 # adding back in the plant species who have no links with the gh
# range_gh_dat$gh_links[which(range_gh_dat$genus == "Carex")] <- NA # b/c Carex did have links but we just don't know how many
# range_gh_dat <- range_gh_dat[, c("species","genus",  "range_est", "gh_links")]# for continuity of code to make sure AML doesn't go insane

range_gh_dat <- range_sizes %>% #filter data to just species and range size
  distinct() %>% # this code only leaves in plant species that are an exact match
  left_join(dplyr::select(pl_gh_links, species, gh_links, id_level))

# model selection
range_gh_dat_temp <- range_gh_dat[!is.na(range_gh_dat$gh_links) & range_gh_dat$gh_links>0,]
mod <- lm(log(gh_links+1) ~ log(range_est), data = range_gh_dat_temp, na.action = "na.fail") # make model. random effect barely changes model
dredge_out <- MuMIn::dredge(mod) # test with AICc
dredge_out
DHARMa::simulateResiduals(fittedModel = mod, plot = T) # check model fit
summary(MuMIn::get.models(dredge_out, 1)[[1]]) # best model

# with summary stats
MuMIn::dredge(mod, m.lim = c(NA, 1))
              
              # , extra = list(
#  "R^2", "*" = function(x) {
 #   s <- summary(x)
  #  c(Rsq = s$r.squared, adjRsq = s$adj.r.squared,
  #    F = s$fstatistic[[1]]) # this function is no longer working for some reason; I removed it
    
 # })
#)


# graph -------------------------------
library(ggplot2)
library(dplyr)
theme_pretty <- theme_set(
  theme_light()
)
theme_pretty <- theme_update(
  #base_size = 14, 
  strip.background = element_rect(
    color="black", fill="gray80", size=1.5, linetype="blank"),
  strip.text = element_text(colour = 'black')
)


gh_links_range_size <- range_gh_dat[range_gh_dat$gh_links>0 & !is.na(range_gh_dat$gh_links),] %>% 
  ggplot(aes(x = log(range_est), y = log(gh_links))) + # transform range sizes?
  geom_point(color= "grey39") +
  geom_smooth(method = lm, se = FALSE, color= "black") +
  theme_classic(base_size = 14) +
  
  theme(
    axis.title.y = element_text(size = 16),
    axis.text = element_text(size = 14),
    theme(legend.position = "none")) +
  # labs(x = "Plant range size, log", y = "Number consumer grasshopper species, log")
  labs(x = expression(paste("Ln(plant range size, ", km^2, ")")), y = "Ln(grasshopper enemy richness)")
ggsave("./figs/3_gh-range-correlation.png", units = "in", width = 4, height = 4) # save


# save data
write_csv(range_gh_dat[range_gh_dat$gh_links>0 & !is.na(range_gh_dat$gh_links),], "./output/3_range-gh-dat-for-plot.csv")
write_csv(range_gh_dat, "./output/3_range-gh-dat.csv")
