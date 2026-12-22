# Sarah Herzog
# Fall 2024
# tgis code takes the species specific regressions and regresses them against plant range size

# library -----------------------------------------------------------------
library(MuMIn)
library(lme4)
library(tidyverse)

# Load files --------------------------------------------------------------
# range size and grasshopper linkage information
ranges <- read_csv("./output/3_range-gh-dat.csv") %>% 
  #select(!range_size_class) %>% 
  rename(range_size = range_est) #%>% 
  #mutate(range_size = range_size/10^7
    

# plant info
# http://lter.konza.ksu.edu/content/pps01-konza-prairie-plant-species-list
sp_info <- read_csv("./data/PPS011.csv") %>% 
  rename(epithet = species) %>% 
  unite(species, genus, epithet, remove = F, sep = " ") %>% mutate(species = str_to_sentence(species))

all_sp_dat_AML <- left_join(ranges, sp_info[, c("species","lifespan", "growthform")], by= "species")

# phylogenetic tree to run PGLS

library(U.PhyloMaker)
megatree <- read.tree("data/plant_20221117/plant_megatree.tre")
gen.list <- read.csv("data/plant_20221117/plant_genus_list.csv", sep=",")
sp.list <- as.data.frame(all_sp_dat_AML[,c("species", "genus")])
KPBS.phylogeny <- phylo.maker(sp.list, megatree, gen.list, nodes.type = 1, scenario = 3)[[1]]

#geiger::name.check(KPBS.phylogeny, all_sp_dat_AML, data.names= species)
#  functions --------------------------------------------------------------
source("./R/6_functions.R")


model_selection = F # needs to match same variable in 4_*
include_interaction = T # do we want to include results with bison:GH interaction effects?
include_zeros = F
transform_coeffs = T # if FALSE: still takes absolute values, but no log()
filterXL = F # should GH analyses/coeffs contain plant species with XL range sizes. if T, removes largest (>2) range sizes
var_names = c('(Intercept)', "bison1", "fri","n_grasshop", "spei", "years_since_last_burn", 'bison1:n_grasshop', "bison1_mod", "n_grasshop_mod")


# set theme for figures -------------------------------------------------------------------
theme_pretty <- theme_set(
  theme_light()
)
theme_pretty <- theme_update(
  strip.background = element_rect(
    color="black", fill="gray80", size=1.5, linetype="blank"),
  strip.text = element_text(colour = 'black')
)


# load and format files --------------------------------------------------------------
if (include_interaction == T) {
  # interaction effect ------------------------------------------------------
  # colonization models
  col_mods <-  list.files(path = "./output/4_sp-mod-out/all-with-bison-GH-interaction/sp-colonization/.", pattern = ".RDS", full.names = T) %>%
    lapply(., readRDS) %>% 
    setNames( # name list objects by species' name
      str_remove( # remove characters after species name
        str_remove(list.files(path = "./output/4_sp-mod-out/all-with-bison-GH-interaction/sp-colonization/.", pattern = ".RDS", full.names = F), ".*_"), # remove prefix
        "-.*")
    )
  # midpoint change models
  cc_mods <-  list.files(path = "./output/4_sp-mod-out/all-with-bison-GH-interaction/sp-cc-change/.", pattern = ".RDS", full.names = T) %>%
    lapply(., readRDS) %>% 
    setNames( # name list objects by species' name
      str_remove( # remove characters after species name
        str_remove(list.files(path = "./output/4_sp-mod-out/all-with-bison-GH-interaction/sp-cc-change/.", pattern = ".RDS", full.names = F), ".*_"), # remove prefix
        "-.*")
    )
  # extinction models
  ext_mods <-  list.files(path = "./output/4_sp-mod-out/all-with-bison-GH-interaction/sp-extinction/.", pattern = ".RDS", full.names = T) %>%
    lapply(., readRDS) %>% 
    setNames( # name list objects by species' name
      str_remove( # remove characters after species name
        str_remove(list.files(path = "./output/4_sp-mod-out/all-with-bison-GH-interaction/sp-extinction/.", pattern = ".RDS", full.names = F), ".*_"), # remove prefix
        "-.*")
    )
}

if (include_interaction == F) {
  # colonization models
  col_mods <-  list.files(path = "./output/4_sp-mod-out/all/sp-colonization/.", pattern = ".RDS", full.names = T) %>%
    lapply(., readRDS) %>% 
    setNames( # name list objects by species' name
      str_remove( # remove characters after species name
        str_remove(list.files(path = "./output/4_sp-mod-out/all/sp-colonization/.", pattern = ".RDS", full.names = F), ".*_"), # remove prefix
        "-.*")
    )
  # midpoint change models
  cc_mods <-  list.files(path = "./output/4_sp-mod-out/all/sp-cc-change/.", pattern = ".RDS", full.names = T) %>%
    lapply(., readRDS) %>% 
    setNames( # name list objects by species' name
      str_remove( # remove characters after species name
        str_remove(list.files(path = "./output/4_sp-mod-out/all/sp-cc-change/.", pattern = ".RDS", full.names = F), ".*_"), # remove prefix
        "-.*")
    )
  # extinction models
  ext_mods <-  list.files(path = "./output/4_sp-mod-out/all/sp-extinction/.", pattern = ".RDS", full.names = T) %>%
    lapply(., readRDS) %>% 
    setNames( # name list objects by species' name
      str_remove( # remove characters after species name
        str_remove(list.files(path = "./output/4_sp-mod-out/all/sp-extinction/.", pattern = ".RDS", full.names = F), ".*_"), # remove prefix
        "-.*")
    )
}

# colonization
col_dat <- mod_list_to_df(col_mods) %>% 
  left_join(all_sp_dat_AML) %>%  # add growthform, gh links, range size for each species
  select(!starts_with("watershed")) %>%  # remove watershed coeficients if needed
  {if (include_zeros == T) mutate(., across(where(is.numeric), ~replace(., is.na(.), 0))) else .} %>%  # if values are missing, make them zero
  mutate(
    temp = replace_na(`bison1:n_grasshop`, 0), # want to get bison or GH values, even if there is no interaction value
    bison1_mod = bison1+temp, # modify the bison and GH coef with the interaction value
    n_grasshop_mod = n_grasshop+temp) %>% 
  select(-temp) 
# cc change
cc_dat <- mod_list_to_df(cc_mods) %>% 
  left_join(all_sp_dat_AML) %>%  # add growthform, gh links, range size for each species
  select(!starts_with("watershed")) %>%  # remove watershed coeficients if needed
  {if (include_zeros == T) mutate(., across(where(is.numeric), ~replace(., is.na(.), 0))) else .} %>%  # if values are missing, make them zero
  mutate(
    temp = replace_na(`bison1:n_grasshop`, 0), # want to get bison or GH values, even if there is no interaction value
    bison1_mod = bison1+temp, # modify the bison and GH coef with the interaction value
    n_grasshop_mod = n_grasshop+temp) %>% 
  select(-temp) 

# extinction
ext_dat <- mod_list_to_df(ext_mods) %>% 
  left_join(all_sp_dat_AML) %>%  # add growthform, gh links, range size for each species
  select(!starts_with("watershed")) %>%  # remove watershed coeficients if needed
  {if (include_zeros == T) mutate(., across(where(is.numeric), ~replace(., is.na(.), 0))) else .} %>%  # if values are missing, make them zero
  mutate(
    temp = replace_na(`bison1:n_grasshop`, 0), # want to get bison or GH values, even if there is no interaction value
    bison1_mod = bison1+temp, # modify the bison and GH coef with the interaction value
    n_grasshop_mod = n_grasshop+temp) %>% 
  select(-temp) 

# combine data and format -------------------------------------------------
# !@!!! MAKE SURE THIS IS CORRECT WHEN CHANGING THE DATASETS
dat <- col_dat %>% 
  mutate(mod = "colonization") %>% 
  full_join(cc_dat %>% mutate(mod = "midpoint_change"))%>% 
  full_join(ext_dat %>% mutate(mod = "extinction")) %>% 
  left_join(sp_info) %>% # add species info
  select('(Intercept)', bison1, fri,n_grasshop, spei, years_since_last_burn, 'bison1:n_grasshop', bison1_mod, n_grasshop_mod, n, everything()) %>%  # organize columns
  pivot_longer(cols = all_of(c('(Intercept)', var_names)), names_to = "var", values_to = "val") %>% 
  mutate(var = as.factor(var)
         # val = val,
         # type = case_when(
         #   var %in% c("bison1", "log(n_grasshop)", "log(n_grasshop_previous)") ~ "biotic",
         #   var %in% c("spei", 'fri2', "fri4", 'fri20', "years_since_last_burn", "log(years_since_last_burn + 1)", "fri") ~ "abiotic")
  ) %>% 
  filter(var != "(Intercept)") 


# stats for manuscript ----------------------------------------------------

# # how many coefficients are used for each model
# dat %>% 
#   group_by(mod, var) %>% 
#   summarise(n = sum(!is.na(val))) %>% 
#   pivot_wider(names_from = var, values_from = n) %>% 
#   write_csv("./output/5_summary-table-n-coeff.csv")
# 
# # range sizes
# dat %>% 
#   summarise(
#     med = median(range_size),
#     sd = sd(range_size),
#     min = min(range_size),
#     max = max(range_size)
#   )
# 
# # effect sizes
# dat %>%
#   # mutate(val = log(abs(val))) %>% 
#   group_by(var, mod) %>%
#   summarise(
#     med = median(val, na.rm = T),
#     mean = mean(val, na.rm = T),
#     sd = sd(val, na.rm = T),
#     min = min(val, na.rm = T),
#     max = max(val, na.rm = T)
#   ) %>%
#   arrange(desc(mean)) %>% 
#   View()
# 
# # primary drivers
# dat %>%
#   filter(var %in% c("bison1", "fri", "n_grasshop", "n_grasshop_previous", "years_since_last_burn", "spei"),
#          range_size < 2) %>%
#   group_by(var, mod) %>%
#   summarise(
#     med = median(val, na.rm = T),
#     mean = mean(val, na.rm = T),
#     sd = sd(val, na.rm = T),
#     min = min(val, na.rm = T),
#     max = max(val, na.rm = T)
#   ) %>%
#   arrange(desc(mean)) %>%
#   View()



# coefficient values graph ------------------------------------------------

# # all
# plot_coefficients(dat, filterXL = TRUE, coeff_type = "all")
# ggsave("./figs/5_coeff-values-log.png", height = 3, width = 6)

# # primary coeffs
# plot_coefficients(dat, filterXL = TRUE, coeff_type = "primary")
# ggsave("./figs/5_coeff-values-log-primary.png", height = 3, width = 4)
# 
# # secondary coeffs
# plot_coefficients(dat, filterXL = TRUE, coeff_type = "secondary")
# ggsave("./figs/5_coeff-values-log-secondary.png", height = 3, width = 6)

# new modified figures made by AML----- 
all <- dat
grasses.only <- dat %>% filter(growthform =="g")
consumed.gh <- dat %>% 
  filter(gh_links >0 & !is.na(gh_links))
all$lifespan[which(all$lifespan == "b")] <- "a"

consumed.gh$valxmean <- NA
# add in the multiplication term by the average number of grasshoppers that eat you
mean_gh <- read_csv("output/4_mean_gh.csv")
my_species <- unique(consumed.gh$species)
for (i in 1:length(my_species)){
  
  consumed.gh$valxmean[consumed.gh$species == my_species[i]] <- 
    
    consumed.gh$val[consumed.gh$species == my_species[i]] * as.numeric(mean_gh[which(mean_gh$species == my_species[i]), 2])
}
consumed.gh$val <- consumed.gh$valxmean
# first, violin plot
#install.packages("vioplot")
library(vioplot)

# demographic rates: values of `mod` in the data, and their axis labels
mods       <- c("colonization", "midpoint_change", "extinction")
mod_labels <- expression("Colonization", lambda, "Extirpation")

# one panel per driver (panels are lettered A, B, C, ... in this order)
drivers <- list(
  list(df = all,          var = "spei"),
  list(df = all,          var = "fri"),
  list(df = all,          var = "years_since_last_burn"),
  list(df = grasses.only, var = "bison1"),
  list(df = consumed.gh,  var = "n_grasshop")
)
graphics.off()
pdf(file = "figs/6_AML_Fig2.pdf", width = 8.5, height = 4.8, pointsize = 12)
par(oma = c(2.6, 0, 0, 0))     # outer bottom margin for the shared x-label
layout(matrix(1:5, ncol = 5), widths = c(1.4, 1, 1, 1, 1))
par(cex = 1)                   # layout() shrinks text to 0.66 with >2 columns; reset

for (i in seq_along(drivers)) {
  d <- drivers[[i]]
  
  vals <- lapply(mods, function(m) {
    v <- d$df$val[which(d$df$mod == m & d$df$var == d$var)]
    v[is.finite(v)]
  })
  has_pts <- lengths(vals) > 0
  has_vio <- lengths(vals) >= 2
  if (!any(has_pts)) stop("No data for driver '", d$var, "'")
  if (any(!has_pts)) warning("No data for ", d$var, " in: ",
                             paste(mods[!has_pts], collapse = ", "))
  
  rng  <- range(c(unlist(vals), 0))
  pad  <- 0.05 * diff(rng)
  ylim <- c(rng[1] - pad, rng[2] + pad)
  
  par(mar = c(6, if (i == 1) 5 else 3, 0.5, 0.3))     # bottom margin = 6
  
  plot(0:1, 0:1, type = "n", xlim = c(0.5, length(mods) + 0.5), ylim = ylim,
       axes = FALSE, ann = FALSE)
  abline(h = 0, col = "grey60", lwd = 1.5)
  if (any(has_vio)) {
    do.call(vioplot, c(unname(vals[has_vio]),
                       list(at = which(has_vio), add = TRUE,
                            col = adjustcolor("gray", alpha.f = 0.7))))
  }
  ticks <- pretty(ylim)
  ticks <- ticks[ticks >= ylim[1] & ticks <= ylim[2]]
  
  axis(side = 1, at = seq_along(mods), labels = FALSE)
  usr <- par("usr")
  for (k in seq_along(mods)) {
    text(x = k, y = usr[3] - 0.04 * diff(usr[3:4]), labels = mod_labels[k],
         srt = 40, adj = c(1, 1), xpd = NA, cex = 1.35)   # category labels cex = 1.35
  }
  axis(side = 2, at = ticks, cex.axis = 0.92)
  stripchart(vals[has_pts], at = which(has_pts),
             vertical = TRUE, method = "jitter", jitter = 0.3, add = TRUE,
             pch = 16, col = adjustcolor("black", alpha.f = 0.3), cex = 0.5)
  
  if (i == 1) mtext("Effect size", side = 2, line = 3.4, cex = 1.4)
  
  text(x = usr[1], y = usr[4], labels = LETTERS[i],
       adj = c(-0.2, 1.3), font = 2, cex = 1.2)
}
mtext("Demographic rate", side = 1, outer = TRUE, line = 1.0, cex = 1.4)   # line = 1.0
dev.off()

layout(1)
par(oma = c(0, 0, 0, 0))

# now, AML's regression of range size vs.  (abs(coefficient estimates))----

library(ggplot2)
library(patchwork)
theme_fig <- theme_classic(base_size = 12) +
  theme(axis.title = element_text(size = 16),
        axis.text  = element_text(size = 14, colour = "black"),
        legend.position = "none")

AML_plot <- function(dat, var, mod, prettycoefname,
                     vitalratename = mod, panel_label = NULL,
                     log_x = TRUE, log_y = TRUE,
                     xlim = NULL, ylim = NULL,
                     lifespan_level = NULL,  # NULL averages over lifespan levels,
                     # weighted by number of species
                     center_line = TRUE) {   # TRUE: slope through the data mean
  
  temp <- dat[
    dat$var == var &
      dat$mod == mod &
      !is.na(dat$range_size) &
      !is.na(dat$lifespan) &
      !is.na(dat$n) &
      !is.na(dat$val),
  ]
  
  # y: log|val| or |val|
  temp$val <- abs(temp$val)
  if (log_y) temp$val <- log(temp$val)
  
  # x: log(range_size) or raw range_size
  if (log_x) {
    xname <- "logrange_size"
    temp[[xname]] <- log(temp$range_size)
  } else {
    xname <- "range_size"
  }
  
  temp$lifespan <- factor(temp$lifespan)
  temp$species <- sub(" ", "_", temp$species)
  
  # model formula: lifespan only if it has more than one level
  rhs <- if (length(unique(temp$lifespan)) > 1) {
    c(xname, "lifespan")
  } else {
    xname
  }
  model <- nlme::gls(
    reformulate(rhs, response = "val"),
    data = temp,
    na.action = "na.fail",
    correlation = corBrownian(phy = KPBS.phylogeny,
                              form = ~species),
    method = "ML",
    weights = ~ 1 / n
  )
  
  p_range <- summary(model)$tTable[xname, "p-value"]
  
  if (p_range <= 0.05) {
    line_type <- "solid"
  } else if (p_range <= 0.10) {
    line_type <- "dashed"
  } else {
    line_type <- NA
  }
  
  if (!is.na(line_type)) {
    b  <- coef(model)
    xs <- seq(min(temp[[xname]]), max(temp[[xname]]),
              length.out = 100)
    
    if (center_line) {
      # model slope, positioned through the mean of the plotted points
      xbar <- mean(temp[[xname]])
      ybar <- mean(temp$val)
      lp   <- ybar + b[[xname]] * (xs - xbar)
    } else {
      # model's own line: intercept + slope * x
      lp <- b[["(Intercept)"]] + b[[xname]] * xs
      
      # add the lifespan coefficient, if the model has one
      if ("lifespan" %in% rhs) {
        lv <- levels(temp$lifespan)
        if (!is.null(lifespan_level) && !lifespan_level %in% lv) {
          stop("lifespan_level '", lifespan_level,
               "' is not a level of lifespan: ",
               paste(lv, collapse = ", "))
        }
        # offset for each level; the reference level has no
        # coefficient (offset 0), and NA coefficients count as 0
        off <- vapply(lv, function(l) {
          cn <- paste0("lifespan", l)
          v  <- if (cn %in% names(b)) b[[cn]] else 0
          if (is.na(v)) 0 else v
        }, numeric(1))
        names(off) <- lv
        
        offset <- if (is.null(lifespan_level)) {
          w <- as.numeric(table(temp$lifespan)[lv]) / nrow(temp)
          sum(off * w)
        } else {
          off[[lifespan_level]]
        }
        lp <- lp + offset
      }
    }
    
    pred_dat <- data.frame(xs, pred = lp)
    names(pred_dat)[1] <- xname
  }
  
  # default axis limits only apply to the log scales
  if (is.null(xlim) && log_x) xlim <- c(13, 19)
  
  if (is.null(ylim) && log_y) ylim <- c(-9, 5)
  # if (is.null(ylim) && !log_y) ylim <- c(0, 15)
  
  # y-axis label
  eff_lab <- if (log_y) {
    list(pre = "Ln", post = "")
  } else {
    list(pre = "|", post = "|")
  }
  ylab <- if (vitalratename == "lambda") {
    bquote(.(eff_lab$pre) * .(prettycoefname) * " effect on " * lambda * .(eff_lab$post))
  } else {
    paste0(eff_lab$pre, prettycoefname, " effect on ", vitalratename, eff_lab$post)
  }
  
  p <- ggplot(temp, aes(x = .data[[xname]], y = val)) +
    
    geom_point(color = "grey39",
               aes(alpha = log10(n)),
               size = 2.5) +
    
    {
      if (!is.na(line_type)) {
        geom_line(
          data = pred_dat,
          aes(x = .data[[xname]], y = pred),
          linewidth = 1,
          linetype = line_type,
          inherit.aes = FALSE
        )
      }
    } +
    
    scale_alpha_continuous(
      range = c(0.35, 1),
      breaks = log10(c(50, 100, 250, 500, 1000, 2500, 5000)),
      labels = c("50", "100", "250", "500",
                 "1,000", "2,500", "5,000"),
      name = "n",
      guide = "none"
    ) +
    labs(y = ylab, x = NULL) +
    
    # panel letter (one only; the duplicate annotate/coord_cartesian was removed)
    annotate("text", x = -Inf, y = Inf, label = panel_label,
             hjust = -0.2, vjust = 1.3, size = 5, fontface = "bold") +
    coord_cartesian(ylim = ylim, xlim = xlim) +
    theme_fig +
    theme(plot.margin = margin(t = 2, r = 3, b = 2, l = 2))
  model$data_used <- temp
  return(list(p, model))
}
diag_f <- function(my_mod) {
  r  <- resid(my_mod, type = "normalized")
  fv <- fitted(my_mod)
  
  op <- par(mfrow = c(1, 2))
  on.exit(par(op))
  
  plot(fv, r, xlab = "Fitted values", ylab = "Normalized residuals",
       main = "Normalized Residuals v Fitted Values")
  abline(h = 0)
  
  hist(r, main = "Normalized residuals", xlab = "Residual")
}


p1 <- AML_plot(all, "spei", "colonization", "SPEI", "col.", ylim = c(0, 1.5), log_x = TRUE, log_y = FALSE,panel_label= "A")
diag_f(p1[[2]])
p2 <- AML_plot(all, "spei", "midpoint_change", "SPEI", "lambda", ylim = c(0, 1.5), log_x = TRUE, log_y = FALSE, panel_label= "B")
diag_f(p2[[2]])
p3 <- AML_plot(all, "spei", "extinction", "SPEI", "ext.",ylim = c(0, 1.5), log_x = TRUE, log_y = FALSE,panel_label= "C")
diag_f(p3[[2]])
p4 <- AML_plot(all, "fri", "colonization", "FRI", "col.",ylim = c(0, 8),  log_x = TRUE, log_y = FALSE, panel_label= "D")
diag_f(p4[[2]]) # these residuals look real bad, but the result is robust to discarding outliers (which improves residuals drmatically)
p5 <- AML_plot(all, "fri", "midpoint_change","FRI", "lambda", ylim = c(0, 8), log_x = TRUE, log_y = FALSE, panel_label= "E")
diag_f(p5[[2]])
p6 <- AML_plot(all, "fri", "extinction","FRI", "ext.", ylim = c(0, 8), log_x = TRUE, log_y = FALSE,panel_label= "F")
diag_f(p6[[2]])# these residuals look real bad, but the result is robust using a log-log plot (which improves residuals)
p7 <- AML_plot(all[-which(all$species == "Symphyotrichum ericoides"),], "years_since_last_burn", "colonization", "TSF", "col.", ylim = c(0, 0.8), log_x = TRUE, log_y = FALSE,panel_label= "G")
diag_f(p7[[2]])
p8 <- AML_plot(all, "years_since_last_burn", "midpoint_change", "TSF", "lambda" ,log_x = TRUE, log_y = FALSE,panel_label= "H",ylim = c(0, 0.8))
diag_f(p8[[2]])# these residuals look real bad, but the result is robust using a log-log plot & excluding an outlier (which improves residuals)
p9 <- AML_plot(all, "years_since_last_burn", "extinction", "TSF", "ext.", log_x = TRUE, log_y = FALSE,ylim = c(0, 0.8), panel_label= "I")
diag_f(p9[[2]])


# Example 3 x 3 arrangement:
all_plots <-
  (p1[[1]] + p2[[1]] + p3[[1]] +
     p4[[1]] + p5[[1]] + p6[[1]] +
     p7[[1]] + p8[[1]] + p9[[1]]) +
  plot_layout(ncol = 3)


# Add shared x-axis label
all_plots <- all_plots +
  plot_annotation(
    caption = expression(paste("Ln(plant range size, ", km^2, ")", sep= " "))
  ) &
  theme(
    plot.caption = element_text(
      size = 14,
      hjust = 0.5
    )
  )

graphics.off()
ggsave("figs/6_AML_Fig3.pdf", all_plots, width = 7.5, height = 8, dpi = 300)


grasses.only$lifespan[which(grasses.only$lifespan=="b")] <-"a"
grasses.only$logrange_size <- log(grasses.only$range_size)

# bison panels use the same y-axis as the grasshopper panels, c(0, 7.3)
p1.b <- AML_plot(grasses.only[-which(grasses.only$species == "Bouteloua dactyloides"), ], "bison1", "colonization", "Bison", "col.", ylim = c(0, 7.3), log_x = TRUE, log_y = FALSE, panel_label= "A")
diag_f(p1.b[[2]]) # this one looks poor, but results are robust to removing Bouteloua dactyloides, which improves residual plots
p2.b <- AML_plot(grasses.only, "bison1", "midpoint_change", "Bison", "lambda", log_x = TRUE, log_y = FALSE, panel_label= "B", ylim = c(0, 7.3))
diag_f(p2.b[[2]])# results are robust to removing the outlier (Bouteloua curtipendula; y value of -15.5), which is not shown in the graph
p3.b <- AML_plot(grasses.only, "bison1", "extinction", "Bison", "ext.",log_x = TRUE, log_y = FALSE,panel_label= "C", ylim = c(0, 7.3))
diag_f(p3.b[[2]])

consumed.gh$lifespan[which(consumed.gh$lifespan=="b")] <-"a"
consumed.gh$logrange_size <- log(consumed.gh$range_size)

consumed.gh <- consumed.gh[which(consumed.gh$species != "Tridens flavus") ,] # for whatever reason, this species is a significant outlier for all three regressions below, messing up residuals, so I am not including it in the regressions
p4.g <- AML_plot(consumed.gh, "n_grasshop", "colonization", "Grassh.", 
                 "col.", log_x = TRUE, log_y = FALSE,panel_label= "D", ylim= c(0, 7.3)) 
diag_f(p4.g[[2]]) # residuals look ok
p5.g <- AML_plot(consumed.gh, "n_grasshop", "midpoint_change","Grassh.", "lambda", log_x = TRUE, 
                 log_y = FALSE,panel_label= "E", ylim= c(0, 7.3)) 
diag_f(p5.g[[2]]) 
p6.g <- AML_plot(consumed.gh, "n_grasshop", "extinction","Grassh.", "ext.", log_x = TRUE, log_y = FALSE,panel_label= "F", ylim= c(0, 7.3)) 
diag_f(p6.g[[2]]) 

# Example 3 x 3 arrangement:
all_plots <-
  (p1.b[[1]] + p2.b[[1]] + p3.b[[1]] +
     p4.g[[1]] + p5.g[[1]] + p6.g[[1]] ) +
  plot_layout(ncol = 3)


# Add shared x-axis label
all_plots <- all_plots +
  plot_annotation(
    caption = expression(paste("Ln(plant range size, ", km^2, ")", sep= " "))
  ) &
  theme(
    plot.caption = element_text(
      size = 16,
      hjust = 0.5
    )
  )

graphics.off()
ggsave("figs/6_AML_Fig4.pdf", all_plots, width = 7.5, height = 5.6, dpi = 300)


texreg::wordreg(list(p1[[2]], p2[[2]],p3[[2]],
                     p4[[2]],p5[[2]],p6[[2]], 
                     p7[[2]],p8[[2]],p9[[2]], 
                     p1.b[[2]], p2.b[[2]],p3.b[[2]],
                     p4.g[[2]],p5.g[[2]],p6.g[[2]]), 
                file= "figs/6_AML_TableS1.docx",
                stars= c(0.05, 0.1), 
                single.row=TRUE,
                cutstom.header= list("SPEI effect"= 1:3, 
                                     "FRI effect" = 4:6, 
                                     "TSF effect"= 7:9, 
                                     "Bison effect" = 10:12, 
                                     "Grasshopper effect"= 13:15), 
                custom.model.names= rep(c("Colonization", "Population growth rate", "Extirpation"), 5))
#  show.se=TRUE, pred.labels= c("Intercept", "Ln(range size)", "Perennial lifespan"))

# now, regress GH response vs. no. gh enemies

temp <- consumed.gh[
  consumed.gh$var == "n_grasshop" &
    !is.na(consumed.gh$range_size) &
    !is.na(consumed.gh$lifespan) &
    !is.na(consumed.gh$n) &
    !is.na(consumed.gh$val),
]
temp$lifespan <- factor(temp$lifespan)
temp$species <- sub(" ", "_", temp$species)
temp$loggh_links <- log(temp$gh_links)
temp2 <- temp[temp$mod == "midpoint_change",]
temp2$logabsval <- log(abs(temp2$val))
lambda.mod <- nlme::gls(logabsval ~ loggh_links + lifespan, data = temp2 ,
                        na.action = "na.fail",
                        correlation = corBrownian(phy = KPBS.phylogeny,
                                                  form = ~species),
                        method = "ML",
                        weights = ~ 1 / n
)

b   <- coef(lambda.mod)
p   <- summary(lambda.mod)$tTable["loggh_links", "p-value"]
lt  <- if (p <= 0.05) "solid" else if (p <= 0.10) "dashed" else NA

xs   <- seq(min(temp2$loggh_links), max(temp2$loggh_links), length.out = 100)
xbar <- mean(temp2$loggh_links)
ybar <- mean(temp2$logabsval)

# model slope, positioned through the mean of the plotted points
line <- data.frame(loggh_links = xs,
                   logabsval = ybar + b[["loggh_links"]] * (xs - xbar))

pB <- ggplot(temp2, aes(x = loggh_links, y = logabsval)) +
  geom_point(color = "grey39", aes(alpha = log10(n)), size = 2.5) +
  {if (!is.na(lt)) geom_line(data = line, linewidth = 1, linetype = lt)} +
  scale_alpha_continuous(range = c(0.35, 1), guide = "none") +
  labs(x = "Ln(grasshopper enemy richness)", y = "Ln(|grasshopper effect size|)") +
  annotate("text", x = -Inf, y = Inf, label = "B",       # panel letter inside the plot
           hjust = -0.2, vjust = 1.3, size = 5, fontface = "bold") +
  theme_fig


d <- read.csv("./output/3_range-gh-dat-for-plot.csv")
ok <- is.finite(log(d$gh_links)) & is.finite(log(d$range_est))   # lm can't handle log(0)
fit <- lm(log(gh_links) ~ log(range_est), data = d[ok, ])
p   <- summary(fit)$coefficients["log(range_est)", "Pr(>|t|)"]
lt  <- if (p <= 0.05) "solid" else if (p <= 0.10) "dashed" else NA

pA <- ggplot(data = d,
             aes(x = log(range_est), y = log(gh_links))) +
  geom_point(color = "grey39", size = 2.5) +
  {if (!is.na(lt)) geom_smooth(method = lm, se = FALSE,
                               color = "black", linetype = lt, linewidth = 1)} +
  annotate("text", x = -Inf, y = Inf, label = "A",       # panel letter inside the plot
           hjust = -0.2, vjust = 1.3, size = 5, fontface = "bold") +
  theme_fig +
  labs(x = expression(paste("Ln(plant range size, ", km^2, ")")),
       y = "Ln(grasshopperenemy richness)")

all_plots <- pA + pB + plot_layout(ncol = 2)     # no plot_annotation tags: letters are inside now
graphics.off()
ggsave("figs/6_AML_Fig5.pdf", all_plots, width = 7.5, height = 3.8, dpi = 300)

# models and model testing using absolute values of coefficients and log transformation (back to Sarah's code)----------------------------------
pdf("./figs/5_col-resids.pdf")
col_mod_test_abs <- col_dat %>% 
  select('(Intercept)', bison1, fri,n_grasshop, spei, years_since_last_burn, 'bison1:n_grasshop', bison1_mod, n_grasshop_mod, n, everything()) %>% 
  mod_test(include_weights = T)
dev.off()
pdf("./figs/5_cc-resids.pdf")
cc_mod_test_abs <- cc_dat %>%
  select('(Intercept)', bison1, fri,n_grasshop, spei, years_since_last_burn, 'bison1:n_grasshop', bison1_mod, n_grasshop_mod, n, everything()) %>%
  # filter(species != "Gleditsia triacanthos") %>%
  mod_test(include_weights = T)
dev.off()
pdf("./figs/5_ext-resids.pdf")
ext_mod_test_abs <- ext_dat %>% 
  select('(Intercept)', bison1, fri,n_grasshop, spei, years_since_last_burn, 'bison1:n_grasshop', bison1_mod, n_grasshop_mod, n, everything()) %>% 
  mod_test(include_weights = T)
dev.off()
# which models have range size as a predictor?
res <- get_sig_coeffs(col_mod_test_abs, cc_mod_test_abs, ext_mod_test_abs)
res

# plot
# get linear model predictions
pred_col <- bind_rows(col_mod_test_abs$predicted) %>% 
  mutate(mod = "colonization")
pred_cc <- bind_rows(cc_mod_test_abs$predicted) %>% 
  mutate(mod = "midpoint_change")
pred_ext <- bind_rows(ext_mod_test_abs$predicted) %>% 
  mutate(mod = "extinction")
pred_dat <- bind_rows(pred_col, pred_cc, pred_ext)


make_fig(dat_df = dat, pred_df = pred_dat, sig_coeffs_list = res, filter.var.vec = c("bison1_mod", "n_grasshop_mod", "bison1.n_grasshop", "bison1:n_grasshop"), height = 5.5, width = 4)
# # plot with only drivers of interest
# make_fig(dat_df = dat, pred_df = pred_dat, sig_coeffs_list = res, height = 4, width = 4, filter.var.vec = c("bison1_mod", "n_grasshop_mod", "bison1.n_grasshop", "bison1:n_grasshop"), fld = "./figs/5_mod-res-subset-primary.png")
# # plot with non-drivers of interest
# make_fig(dat_df = dat, pred_df = pred_dat, sig_coeffs_list = res, height = 6.5, width = 4, filter.var.vec = c("fri", "bison1", "spei", "n_grasshop", "years_since_last_burn",  "n_grasshop_previous"), fld = "./figs/5_mod-res-subset-secondary.png")

# save
res %>% 
  unlist() %>% 
  as.data.frame() %>% 
  rownames_to_column(var = "mod") %>% 
  rename("range.coeff" = 2) %>% 
  mutate(mod = case_when(mod == "cc.bison1.n_grasshop" ~ "cc.bison1:n_grasshop", # change character for interactions
                         mod == "col.bison1.n_grasshop" ~ "col.bison1:n_grasshop",
                         mod == "ext.bison1.n_grasshop" ~ "ext.bison1:n_grasshop",
                         .default = mod)) %>% 
  separate_wider_delim(1, delim = ".", names = c("mod", "driver")) %>% 
  write_csv("./output/5_summary-table-range-coeff-vals.csv")


# removing outliers (extra large range size) --------------------------------------------------------
# what sp to remove
XL_sp <- dat %>% 
  filter(range_size < 2) %>% 
  pull(species) %>% 
  unique()

pdf("./figs/5_col-resids-noXL.pdf")
col_mod_test_abs <- col_dat %>% 
  filter(species %in% XL_sp) %>% 
  select('(Intercept)', bison1, fri,n_grasshop,  spei, years_since_last_burn, 'bison1:n_grasshop', bison1_mod, n_grasshop_mod, n, everything()) %>% 
  mod_test(include_weights = T)
dev.off()
pdf("./figs/5_cc-resids-noXL.pdf")
cc_mod_test_abs <- cc_dat %>% 
  filter(species %in% XL_sp) %>% 
  select('(Intercept)', bison1, fri,n_grasshop, spei, years_since_last_burn, 'bison1:n_grasshop', bison1_mod, n_grasshop_mod, n, everything()) %>% 
  mod_test(include_weights = T)
dev.off()
pdf("./figs/5_ext-resids-noXL.pdf")
ext_mod_test_abs <- ext_dat %>% 
  filter(species %in% XL_sp) %>% 
  select('(Intercept)', bison1, fri,n_grasshop, spei, years_since_last_burn, 'bison1:n_grasshop', bison1_mod, n_grasshop_mod, n, everything()) %>% 
  mod_test(include_weights = T)
dev.off()


# which models have range size as a predictor?
res <- get_sig_coeffs(col_mod_test_abs, cc_mod_test_abs, ext_mod_test_abs)
res

# plot
# get linear model predictions
pred_col <- bind_rows(col_mod_test_abs$predicted) %>% 
  mutate(mod = "colonization")
pred_cc <- bind_rows(cc_mod_test_abs$predicted) %>% 
  mutate(mod = "midpoint_change")
pred_ext <- bind_rows(ext_mod_test_abs$predicted) %>% 
  mutate(mod = "extinction")
pred_dat_noXL <- bind_rows(pred_col, pred_cc, pred_ext)

# make_fig(dat_df = dat, pred_df = pred_dat, sig_coeffs_list = res, height = 9, width = 4, fld = "./figs/5_mod-res-noXLrange.png", filter.sp = T, filter.sp.vec = XL_sp)
# # plot with only drivers of interest
make_fig(dat_df = dat, pred_df = pred_dat_noXL,  sig_coeffs_list = res, height = 5.5, width = 4, 
         # filter.var.vec = c("bison1_mod", "n_grasshop_mod", "bison1.n_grasshop", "bison1:n_grasshop", "fri", "n_grasshop_previous", "years_since_last_burn"), 
         filter.var.vec = c("bison1_mod", "n_grasshop_mod", "bison1.n_grasshop", "bison1:n_grasshop"),
         fld = "./figs/5_mod-res-subset-noXL-primary.png", filter.sp = T,  filter.sp.vec = XL_sp)
# # plot with non-drivers of interest
# make_fig(dat_df = dat,pred_df = pred_dat,  sig_coeffs_list = res, height = 6.5, width = 4, 
#          filter.var.vec = c("bison1", "spei", "n_grasshop"), 
#          fld = "./figs/5_mod-res-subset-noXL-secondary.png", filter.sp = T,  filter.sp.vec = XL_sp)


# save
res %>% 
  unlist() %>% 
  as.data.frame() %>% 
  rownames_to_column(var = "mod") %>% 
  rename("range.coeff" = 2) %>% 
  mutate(mod = case_when(mod == "cc.bison1.n_grasshop" ~ "cc.bison1:n_grasshop", # change character for interactions
                         mod == "col.bison1.n_grasshop" ~ "col.bison1:n_grasshop",
                         mod == "ext.bison1.n_grasshop" ~ "ext.bison1:n_grasshop",
                         .default = mod)) %>% 
  separate_wider_delim(1, delim = ".", names = c("mod", "driver")) %>% 
  write_csv("./output/5_summary-table-range-coeff-vals-noXLrange.csv")



# Just using grass species ------------------------------------------------
grass_sp <- dat %>% 
  filter(growthform == "g",
         range_size < 1.4 # removing XL range sizes! we have a big outlier. NOTE that this is smaller than the above range size limit
  ) %>% 
  select(species) %>% 
  distinct() %>% 
  pull(species)

col_mod_test_grass <- col_dat %>% 
  select('(Intercept)', bison1, fri,n_grasshop, spei, years_since_last_burn, 'bison1:n_grasshop', bison1_mod, n_grasshop_mod, n, everything()) %>% 
  filter(species %in% grass_sp) %>%
  mod_test(include_lifespan = F, include_weights = T, 
           # phylo = tree
           ) # not enough data to use lifespan

cc_mod_test_grass <- cc_dat %>% 
  select('(Intercept)', bison1, fri,n_grasshop, spei, years_since_last_burn, 'bison1:n_grasshop', bison1_mod, n_grasshop_mod, n, everything()) %>% 
  filter(species %in% grass_sp) %>%
  mod_test(include_lifespan = F, include_weights = T, 
           # phylo = tree
           )

ext_mod_test_grass <- ext_dat %>% 
  select('(Intercept)', bison1, fri,n_grasshop, spei, years_since_last_burn, 'bison1:n_grasshop', bison1_mod, n_grasshop_mod, n, everything()) %>% 
  filter(species %in% grass_sp) %>%
  mod_test(include_lifespan = F, include_weights = T, 
           # phylo = tree
           )

# which models have range size as a predictor?
res_grass <- get_sig_coeffs(col_mod_test_grass, cc_mod_test_grass, ext_mod_test_grass)
res_grass

# plot
# get linear model predictions
pred_col <- bind_rows(col_mod_test_grass$predicted) %>% 
  mutate(mod = "colonization")
pred_cc <- bind_rows(cc_mod_test_grass$predicted) %>% 
  mutate(mod = "midpoint_change")
pred_ext <- bind_rows(ext_mod_test_grass$predicted) %>% 
  mutate(mod = "extinction")
pred_dat_grass <- bind_rows(pred_col, pred_cc, pred_ext)


make_fig(dat_df = dat, 
         pred_df = pred_dat_grass, 
         res_grass, 
         height = 5.5, width = 4, fld = "./figs/5_mod-results-just-grass-sp.png", 
         filter.sp = T, 
         filter.sp.vec = grass_sp, 
         filter.var.vec = c("bison1_mod", "n_grasshop_mod", "bison1.n_grasshop", "bison1:n_grasshop")
         )

# save
res_grass %>% 
  unlist() %>% 
  as.data.frame() %>% 
  rownames_to_column(var = "mod") %>% 
  rename("range.coeff" = 2) %>% 
  mutate(mod = case_when(mod == "cc.bison1.n_grasshop" ~ "cc.bison1:n_grasshop", # change character for interactions
                         mod == "col.bison1.n_grasshop" ~ "col.bison1:n_grasshop",
                         mod == "ext.bison1.n_grasshop" ~ "ext.bison1:n_grasshop",
                         .default = mod)) %>% 
  separate_wider_delim(1, delim = ".", names = c("mod", "driver")) %>% 
  write_csv("./output/5_summary-table-range-coeff-vals-just-grass-sp.csv")



# GH sp ----------------------------------------------------------
dats <- c("gh-campbell", "gh-mulkern", "gh-welti", "gh")
for (i in 1:length(dats)) {
  if (include_interaction == F) {
    
    
    # colonization models
    col_mods <-  list.files(path = paste0("./output/4_sp-mod-out/", dats[i],"/sp-colonization/."), pattern = ".RDS", full.names = T) %>%
      lapply(., readRDS) %>% 
      setNames( # name list objects by species' name
        str_remove( # remove characters after species name
          str_remove(list.files(path =  paste0("./output/4_sp-mod-out/", dats[i],"/sp-colonization/."), pattern = ".RDS", full.names = F), ".*_"), # remove prefix
          "-.*")
      )
    # midpoint change models
    cc_mods <-  list.files(path =  paste0("./output/4_sp-mod-out/", dats[i],"/sp-cc-change/."), pattern = ".RDS", full.names = T) %>%
      lapply(., readRDS) %>% 
      setNames( # name list objects by species' name
        str_remove( # remove characters after species name
          str_remove(list.files(path =  paste0("./output/4_sp-mod-out/", dats[i],"/sp-cc-change/."), pattern = ".RDS", full.names = F), ".*_"), # remove prefix
          "-.*")
      )
    # extinction models
    ext_mods <-  list.files(path =  paste0("./output/4_sp-mod-out/", dats[i],"/sp-extinction/."), pattern = ".RDS", full.names = T) %>%
      lapply(., readRDS) %>% 
      setNames( # name list objects by species' name
        str_remove( # remove characters after species name
          str_remove(list.files(path =  paste0("./output/4_sp-mod-out/", dats[i],"/sp-extinction/."), pattern = ".RDS", full.names = F), ".*_"), # remove prefix
          "-.*")
      )
    
    # colonization
    col_dat <- mod_list_to_df(col_mods) %>% 
      left_join(ranges) %>%  # add range size for each species
      select(!starts_with("watershed")) %>%  # remove watershed coeficients if needed
      select('(Intercept)', bison1, fri,n_grasshop,  spei, years_since_last_burn, n, everything()) %>% # organize columns
      mutate(across(where(is.numeric), ~replace(., is.na(.), 0))) # if values are missing, make them zero
    # cc change
    cc_dat <- mod_list_to_df(cc_mods) %>% 
      left_join(ranges) %>%  # add range size for each species
      select(!starts_with("watershed")) %>%  # remove watershed coeficients if needed
      select('(Intercept)', bison1, fri,n_grasshop, spei, years_since_last_burn, n, everything()) %>% # organize columns
      mutate(across(where(is.numeric), ~replace(., is.na(.), 0))) %>% # if values are missing, make them zero
      mutate(bison1_mod = bison1+`bison1:n_grasshop`, # modify the bison and GH coef with the interaction value
             n_grasshop_mod = n_grasshop+`bison1:n_grasshop`)
    # extinction
    ext_dat <- mod_list_to_df(ext_mods) %>% 
      left_join(ranges) %>%  # add range size for each species
      select(!starts_with("watershed")) %>%  # remove watershed coeficients if needed
      select('(Intercept)', bison1, fri,n_grasshop, spei, years_since_last_burn, n, everything()) %>% # organize columns
      mutate(across(where(is.numeric), ~replace(., is.na(.), 0))) # if values are missing, make them zero
    
    
    
    sp <- unique(c(col_dat$species, cc_dat$species, ext_dat$species)) # species included in this dataset
    
    # model testing
    col_mod_test_abs <- col_dat %>% 
      mutate(
        # across(1:7, ~.+1), # no zeros for log
        across(1:7, abs),
        across(1:7, ~.+0.001), # no zeros for log
        across(1:7, log), # response variables are now transformed to log(abs())
      ) %>% 
      mod_test(., plot.title = paste0(dats[i], " log, col"))
    cc_mod_test_abs <- cc_dat %>% 
      mutate(
        # across(1:7, ~.+1), # no zeros for log
        across(1:7, abs),
        across(1:7, ~.+0.001), # no zeros for log
        across(1:7, log), # response variables are now transformed to log(abs())
      ) %>% 
      mod_test(., plot.title = paste0(dats[i], " log cc"))
    ext_mod_test_abs <- ext_dat %>% 
      mutate(
        # across(1:7, ~.+1), # no zeros for log
        across(1:7, abs),
        across(1:7, ~.+0.001), # no zeros for log
        across(1:7, log), # response variables are now transformed to log(abs())
      ) %>% 
      mod_test(.,  plot.title = paste0(dats[i], " log ext"))
    
    
    gh_dat <- col_dat %>% 
      mutate(mod = "colonization") %>% 
      full_join(cc_dat %>% mutate(mod = "midpoint_change"))%>% 
      full_join(ext_dat %>% mutate(mod = "extinction")) %>% 
      left_join(sp_info) %>% # add species info
      select('(Intercept)', bison1, fri,n_grasshop, spei, years_since_last_burn, n, everything()) %>%  # organize columns
      pivot_longer(cols = all_of(c('(Intercept)', var_names)), names_to = "var", values_to = "val") %>% 
      mutate(var = as.factor(var),
             val = val,
             # type = case_when(
             #   var %in% c("bison1", "log(n_grasshop)", "log(n_grasshop_previous)") ~ "biotic",
             #   var %in% c("spei", 'fri2', "fri4", 'fri20', "years_since_last_burn", "log(years_since_last_burn + 1)", "fri") ~ "abiotic")
      ) %>% 
      filter(var != "(Intercept)")
  }
  
  if (include_interaction == T) {
    
    # colonization models
    col_mods <-  list.files(path = paste0("./output/4_sp-mod-out/", dats[i],"-with-bison-GH-interaction","/sp-colonization/."), pattern = ".RDS", full.names = T) %>%
      lapply(., readRDS) %>% 
      setNames( # name list objects by species' name
        str_remove( # remove characters after species name
          str_remove(list.files(path =  paste0("./output/4_sp-mod-out/", dats[i],"-with-bison-GH-interaction","/sp-colonization/."), pattern = ".RDS", full.names = F), ".*_"), # remove prefix
          "-.*")
      )
    # midpoint change models
    cc_mods <-  list.files(path =  paste0("./output/4_sp-mod-out/", dats[i],"-with-bison-GH-interaction","/sp-cc-change/."), pattern = ".RDS", full.names = T) %>%
      lapply(., readRDS) %>% 
      setNames( # name list objects by species' name
        str_remove( # remove characters after species name
          str_remove(list.files(path =  paste0("./output/4_sp-mod-out/", dats[i],"-with-bison-GH-interaction","/sp-cc-change/."), pattern = ".RDS", full.names = F), ".*_"), # remove prefix
          "-.*")
      )
    # extinction models
    ext_mods <-  list.files(path =  paste0("./output/4_sp-mod-out/", dats[i],"-with-bison-GH-interaction","/sp-extinction/."), pattern = ".RDS", full.names = T) %>%
      lapply(., readRDS) %>% 
      setNames( # name list objects by species' name
        str_remove( # remove characters after species name
          str_remove(list.files(path =  paste0("./output/4_sp-mod-out/", dats[i],"-with-bison-GH-interaction","/sp-extinction/."), pattern = ".RDS", full.names = F), ".*_"), # remove prefix
          "-.*")
      )
    
    # colonization
    col_dat <- mod_list_to_df(col_mods) %>% 
      left_join(ranges) %>%  # add range size for each species
      select(!starts_with("watershed")) %>%  # remove watershed coeficients if needed
      {if (include_zeros == T) mutate(., across(where(is.numeric), ~replace(., is.na(.), 0))) else .} %>%  # if values are missing, make them zero
      mutate(
        temp = replace_na(`bison1:n_grasshop`, 0), # want to get bison or GH values, even if there is no interaction value
        bison1_mod = bison1+temp, # modify the bison and GH coef with the interaction value
        n_grasshop_mod = n_grasshop+temp) %>% 
      select(-temp) %>% 
      {if (filterXL == T) {filter(., species %in% XL_sp)} else .} %>% # remove XL range sizes if needed
      # if zeros are included, we need to make them non-zero before loging
      {if (include_zeros == T) mutate(., 
                                      across(any_of(var_names), abs), 
                                      across(all_of(var_names), ~.+0.001), 
                                      across(all_of(var_names), log)) else mutate(., 
                                                                                  across(all_of(var_names), abs), 
                                                                                  across(all_of(var_names), log))} # no zeros for log. response variables are now transformed to log(abs())
    
    # cc change
    cc_dat <- mod_list_to_df(cc_mods) %>% 
      left_join(ranges) %>%  # add range size for each species
      select(!starts_with("watershed")) %>%  # remove watershed coeficients if needed
      {if (include_zeros == T) mutate(., across(where(is.numeric), ~replace(., is.na(.), 0))) else .} %>%  # if values are missing, make them zero
      mutate(
        temp = replace_na(`bison1:n_grasshop`, 0), # want to get bison or GH values, even if there is no interaction value
        bison1_mod = bison1+temp, # modify the bison and GH coef with the interaction value
        n_grasshop_mod = n_grasshop+temp) %>% 
      select(-temp) %>% 
      {if (filterXL == T) {filter(., species %in% XL_sp)} else .} %>% 
      # if zeros are included, we need to make them non-zero before loging
      {if (include_zeros == T) mutate(., 
                                      across(any_of(var_names), abs), 
                                      across(all_of(var_names), ~.+0.001), 
                                      across(all_of(var_names), log)) else mutate(., 
                                                                                  across(all_of(var_names), abs), 
                                                                                  across(all_of(var_names), log))} # no zeros for log. response variables are now transformed to log(abs())
    
    # extinction
    ext_dat <- mod_list_to_df(ext_mods) %>% 
      left_join(ranges) %>%  # add range size for each species
      select(!starts_with("watershed")) %>%  # remove watershed coeficients if needed
      {if (include_zeros == T) mutate(., across(where(is.numeric), ~replace(., is.na(.), 0))) else .} %>%  # if values are missing, make them zero
      mutate(
        temp = replace_na(`bison1:n_grasshop`, 0), # want to get bison or GH values, even if there is no interaction value
        bison1_mod = bison1+temp, # modify the bison and GH coef with the interaction value
        n_grasshop_mod = n_grasshop+temp) %>% 
      select(-temp) %>% 
      {if (filterXL == T) {filter(., species %in% XL_sp)} else .} %>% # remove XL range sizes if needed
      # if zeros are included, we need to make them non-zero before loging
      {if (include_zeros == T) mutate(., 
                                      across(any_of(var_names), abs), 
                                      across(all_of(var_names), ~.+0.001), 
                                      across(all_of(var_names), log)) else mutate(., 
                                                                                  across(all_of(var_names), abs), 
                                                                                  across(all_of(var_names), log))} # no zeros for log. response variables are now transformed to log(abs())
    
    
    sp <- unique(c(col_dat$species, cc_dat$species, ext_dat$species)) # species included in this dataset
    
    # model testing
    col_mod_test_abs <- col_dat %>% 
      select('(Intercept)', bison1, fri,n_grasshop, spei, years_since_last_burn, 'bison1:n_grasshop', bison1_mod, n_grasshop_mod, n, everything()) %>% 
      mod_test(., plot.title = paste0(dats[i], " log, col"))
    cc_mod_test_abs <- cc_dat %>% 
      select('(Intercept)', bison1, fri,n_grasshop, spei, years_since_last_burn, 'bison1:n_grasshop', bison1_mod, n_grasshop_mod, n, everything()) %>% 
      mod_test(., plot.title = paste0(dats[i], " log cc"))
    ext_mod_test_abs <- ext_dat %>% 
      select('(Intercept)', bison1, fri,n_grasshop, spei, years_since_last_burn, 'bison1:n_grasshop', bison1_mod, n_grasshop_mod, n, everything()) %>% 
      mod_test(.,  plot.title = paste0(dats[i], " log ext"))
    
    ## combine data and format -------------------------------------------------
    gh_dat <- col_dat %>% 
      mutate(mod = "colonization") %>% 
      full_join(cc_dat %>% mutate(mod = "midpoint_change"))%>% 
      full_join(ext_dat %>% mutate(mod = "extinction")) %>% 
      left_join(sp_info) %>% # add species info
      select('(Intercept)', bison1, fri,n_grasshop, spei, years_since_last_burn, 'bison1:n_grasshop', bison1_mod, n_grasshop_mod, n, everything()) %>%  # organize columns
      pivot_longer(cols = all_of(c('(Intercept)', var_names)), names_to = "var", values_to = "val") %>% 
      mutate(var = as.factor(var),
      ) %>% 
      filter(var != "(Intercept)") 
  }
  
  # which models have range size as a predictor?
  res_gh <- get_sig_coeffs(col_mod_test_abs, cc_mod_test_abs, ext_mod_test_abs)
  # range_size coefficient values for the given driver models
  print(paste0("results for log transformed:", dats[i]))
  print(res_gh)
  
  # save
  res_gh %>% 
    unlist() %>% 
    as.data.frame() %>% 
    rownames_to_column(var = "mod") %>% 
    rename("range.coeff" = 2) %>% 
    mutate(mod = case_when(mod == "cc.bison1.n_grasshop" ~ "cc.bison1:n_grasshop", # change character for interactions
                           mod == "col.bison1.n_grasshop" ~ "col.bison1:n_grasshop",
                           mod == "ext.bison1.n_grasshop" ~ "ext.bison1:n_grasshop",
                           .default = mod)) %>% 
    separate_wider_delim(1, delim = ".", names = c("mod", "driver")) %>% 
    write_csv("./output/5_summary-table-range-coeff-vals.csv")
  
  # figure
  # get linear model predictions
  pred_col <- bind_rows(col_mod_test_abs$predicted) %>%
    mutate(mod = "colonization")
  pred_cc <- bind_rows(cc_mod_test_abs$predicted) %>%
    mutate(mod = "midpoint_change")
  pred_ext <- bind_rows(ext_mod_test_abs$predicted) %>%
    mutate(mod = "extinction")
  pred_dat_gh <- bind_rows(pred_col, pred_cc, pred_ext)
  
  
  make_fig(dat_df = gh_dat, 
           pred_df = pred_dat_gh, 
           res_gh, 
           height = 5.5, width = 4, fld = paste0("./figs/5_mod-results-",dats[i], ".png"), 
           filter.sp = T, 
           filter.sp.vec = sp, 
           filter.var.vec = c("bison1_mod", "n_grasshop_mod", "bison1.n_grasshop", "bison1:n_grasshop"))
  
  if(dats[i] == "gh") {
    
    dat_gh = gh_dat # for use later
    
    # # plot with only drivers of interest
    # make_fig(sig_coeffs_list = sig_coeffs, height = 4, width = 4, filter.var.vec = c("bison1_mod", "n_grasshop_mod", "bison1:n_grasshop", "bison1.n_grasshop", "fri", "years_since_last_burn"), fld = paste0("./figs/5_mod-results-",dats[i], "-primary.png"), filter.sp = T, filter.sp.vec = sp)
    # # plot with non-drivers of interest
    # make_fig(sig_coeffs_list = sig_coeffs, height = 6.5, width = 4, filter.var.vec = c("bison1", "spei","n_grasshop"), fld = paste0("./figs/5_mod-results-",dats[i], "-secondary.png"), filter.sp = T, filter.sp.vec = sp)

  }
}


# combined figure ---------------------------------------------------------
# want all species (including XL range sp) for climate, TSF, and FRI
# only grass sp for bison, 
# and only GH sp for grasshopper

# get dat set up
dat_sub = dat |> 
  filter(var %in% c("spei", "years_since_last_burn", "fri"))

dat_grass = dat %>% 
  filter(
    growthform == "g",
    var %in% c("bison1")
  )

dat_gh = dat_gh |> 
  filter(var %in% c("n_grasshop"))

dat_merged = bind_rows(dat_sub, dat_grass, dat_gh)


# get prediction values assembled
pred1 <- pred_dat |> 
  filter(var %in% c("spei", "years_since_last_burn", "fri"))

pred2 <- pred_dat_grass |> 
  filter(
    growthform == "g",
    var %in% c("bison1")
  )

pred3 <- pred_dat_gh |> 
  filter(var %in% c("n_grasshop"))

pred_merged = bind_rows(pred1, pred2, pred3)



# get regression results set up
res1 = 
  lapply(res, function(x) {
  x[intersect(names(x), c("spei", "years_since_last_burn", "fri"))]
})

res2 = 
  lapply(res_grass, function(x) {
    x[intersect(names(x), c("bison1"))]
  })

res3 = 
  lapply(res_gh, function(x) {
    x[intersect(names(x), c("n_grasshop"))]
  })

# now combine them
lst = list(res1, res2, res3)
  
res_combined <- lapply(names(lst[[1]]), function(nm) {
  do.call(c, lapply(lst, `[[`, nm))
})
names(res_combined) <- names(lst[[1]])


# make the figure
make_fig(dat_df = dat_merged, 
         pred_df = pred_merged, 
         res_combined, 
         height = 5.5, width = 4, fld = paste0("./figs/5_mod-results-merged.png"), 
         filter.sp = F, 
         filter.var.vec = c("bison1_mod", "n_grasshop_mod", "bison1.n_grasshop", "bison1:n_grasshop"))






# oddball info for manuscript ---------------------------------------------
if (include_interaction == T) {
  ## interaction effect ------------------------------------------------------
  # colonization models
  col_mods <-  list.files(path = "./output/4_sp-mod-out/all-with-bison-GH-interaction/sp-colonization/.", pattern = ".RDS", full.names = T) %>%
    lapply(., readRDS) %>% 
    setNames( # name list objects by species' name
      str_remove( # remove characters after species name
        str_remove(list.files(path = "./output/4_sp-mod-out/all-with-bison-GH-interaction/sp-colonization/.", pattern = ".RDS", full.names = F), ".*_"), # remove prefix
        "-.*")
    )
  # midpoint change models
  cc_mods <-  list.files(path = "./output/4_sp-mod-out/all-with-bison-GH-interaction/sp-cc-change/.", pattern = ".RDS", full.names = T) %>%
    lapply(., readRDS) %>% 
    setNames( # name list objects by species' name
      str_remove( # remove characters after species name
        str_remove(list.files(path = "./output/4_sp-mod-out/all-with-bison-GH-interaction/sp-cc-change/.", pattern = ".RDS", full.names = F), ".*_"), # remove prefix
        "-.*")
    )
  # extinction models
  ext_mods <-  list.files(path = "./output/4_sp-mod-out/all-with-bison-GH-interaction/sp-extinction/.", pattern = ".RDS", full.names = T) %>%
    lapply(., readRDS) %>% 
    setNames( # name list objects by species' name
      str_remove( # remove characters after species name
        str_remove(list.files(path = "./output/4_sp-mod-out/all-with-bison-GH-interaction/sp-extinction/.", pattern = ".RDS", full.names = F), ".*_"), # remove prefix
        "-.*")
    )
}

if (include_interaction == F) {
  # colonization models
  col_mods <-  list.files(path = "./output/4_sp-mod-out/all/sp-colonization/.", pattern = ".RDS", full.names = T) %>%
    lapply(., readRDS) %>% 
    setNames( # name list objects by species' name
      str_remove( # remove characters after species name
        str_remove(list.files(path = "./output/4_sp-mod-out/all/sp-colonization/.", pattern = ".RDS", full.names = F), ".*_"), # remove prefix
        "-.*")
    )
  # midpoint change models
  cc_mods <-  list.files(path = "./output/4_sp-mod-out/all/sp-cc-change/.", pattern = ".RDS", full.names = T) %>%
    lapply(., readRDS) %>% 
    setNames( # name list objects by species' name
      str_remove( # remove characters after species name
        str_remove(list.files(path = "./output/4_sp-mod-out/all/sp-cc-change/.", pattern = ".RDS", full.names = F), ".*_"), # remove prefix
        "-.*")
    )
  # extinction models
  ext_mods <-  list.files(path = "./output/4_sp-mod-out/all/sp-extinction/.", pattern = ".RDS", full.names = T) %>%
    lapply(., readRDS) %>% 
    setNames( # name list objects by species' name
      str_remove( # remove characters after species name
        str_remove(list.files(path = "./output/4_sp-mod-out/all/sp-extinction/.", pattern = ".RDS", full.names = F), ".*_"), # remove prefix
        "-.*")
    )
}

# colonization
col_dat <- mod_list_to_df(col_mods) %>% 
  left_join(ranges) %>%  # add range size for each species
  select(!starts_with("watershed")) %>%  # remove watershed coeficients if needed
  {if (include_zeros == T) mutate(., across(where(is.numeric), ~replace(., is.na(.), 0))) else .} %>%  # if values are missing, make them zero
  mutate(
    temp = replace_na(`bison1:n_grasshop`, 0), # want to get bison or GH values, even if there is no interaction value
    bison1_mod = bison1+temp, # modify the bison and GH coef with the interaction value
    n_grasshop_mod = n_grasshop+temp) %>% 
  select(-temp)
# cc change
cc_dat <- mod_list_to_df(cc_mods) %>% 
  left_join(ranges) %>%  # add range size for each species
  select(!starts_with("watershed")) %>%  # remove watershed coeficients if needed
  {if (include_zeros == T) mutate(., across(where(is.numeric), ~replace(., is.na(.), 0))) else .} %>%  # if values are missing, make them zero
  mutate(
    temp = replace_na(`bison1:n_grasshop`, 0), # want to get bison or GH values, even if there is no interaction value
    bison1_mod = bison1+temp, # modify the bison and GH coef with the interaction value
    n_grasshop_mod = n_grasshop+temp) %>% 
  select(-temp)
# extinction
ext_dat <- mod_list_to_df(ext_mods) %>% 
  left_join(ranges) %>%  # add range size for each species
  select(!starts_with("watershed")) %>%  # remove watershed coeficients if needed
  {if (include_zeros == T) mutate(., across(where(is.numeric), ~replace(., is.na(.), 0))) else .} %>%  # if values are missing, make them zero
  mutate(
    temp = replace_na(`bison1:n_grasshop`, 0), # want to get bison or GH values, even if there is no interaction value
    bison1_mod = bison1+temp, # modify the bison and GH coef with the interaction value
    n_grasshop_mod = n_grasshop+temp) %>% 
  select(-temp) 
# NOTE coeffs are not transformed like they are above

# !@!!! MAKE SURE THIS IS CORRECT WHEN CHANGING THE DATASETS
dat <- col_dat %>% 
  mutate(mod = "colonization") %>% 
  full_join(cc_dat %>% mutate(mod = "midpoint_change"))%>% 
  full_join(ext_dat %>% mutate(mod = "extinction")) %>% 
  left_join(sp_info) %>% # add species info
  select('(Intercept)', bison1, fri,n_grasshop, spei, years_since_last_burn, 'bison1:n_grasshop', bison1_mod, n_grasshop_mod, n, everything()) %>%  # organize columns
  pivot_longer(cols = all_of(c('(Intercept)', var_names)), names_to = "var", values_to = "val") %>% 
  mutate(var = as.factor(var),
         # val = val,
         # type = case_when(
         #   var %in% c("bison1", "log(n_grasshop)", "log(n_grasshop_previous)") ~ "biotic",
         #   var %in% c("spei", 'fri2', "fri4", 'fri20', "years_since_last_burn", "log(years_since_last_burn + 1)", "fri") ~ "abiotic")
  ) %>% 
  filter(var != "(Intercept)")

if (filterXL == T) {
  dat <- dat %>% 
    filter(range_size < 2) 
}





# how many coefficients are used for each model
dat %>% 
  group_by(mod, var) %>% 
  summarise(n = sum(!is.na(val))) %>% 
  pivot_wider(names_from = var, values_from = n) %>% 
  write_csv("./output/5_summary-table-n-coeff.csv")

# range sizes
dat %>% 
  summarise(
    med = median(range_size),
    sd = sd(range_size),
    min = min(range_size),
    max = max(range_size)
  )

# effect sizes
dat %>%
  # mutate(val = log(abs(val))) %>% 
  group_by(var, mod) %>%
  summarise(
    med = median(val, na.rm = T),
    mean = mean(val, na.rm = T),
    sd = sd(val, na.rm = T),
    min = min(val, na.rm = T),
    max = max(val, na.rm = T)
  ) %>%
  arrange(desc(mean)) %>% 
  View()
# log transformed
# dat %>%
#   mutate(val = log(abs(val))) %>%
#   group_by(var) %>%
#   summarise(
#     med = median(val, na.rm = T),
#     sd = sd(val, na.rm = T),
#     min = min(val, na.rm = T),
#     max = max(val, na.rm = T)
#   ) %>%
#   arrange(desc(sd))

# number of bison at konza
read_csv("./data/CBH011.csv", show_col_types = FALSE) %>% 
  group_by(RecYear) %>% 
  summarise(n = sum(NumofFemale + NumofMale)) %>%
  # arrange(desc(RecYear))
  filter(RecYear >= 2013 & RecYear <= 2023) %>%
  summarise(mean_bison = mean(n))


#### END
