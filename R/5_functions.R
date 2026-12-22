
### Herzog 2024
library(stringr)

# Split a formula string on "+" signs that are NOT inside parentheses
split_terms <- function(s) {
  if (!nzchar(s)) return(character(0))
  ch    <- strsplit(s, "")[[1]]
  depth <- c(0, head(cumsum((ch == "(") - (ch == ")")), -1))  # paren depth before each char
  is_split <- ch == "+" & depth == 0
  grp <- cumsum(is_split)
  out <- vapply(
    split(ch[!is_split], factor(grp[!is_split], levels = 0:sum(is_split))),
    paste, character(1), collapse = ""
  )
  str_trim(out)
}

remove_terms <- function(x, drop_exact = character(), drop_pattern = character()) {
  squish <- function(z) str_remove_all(z, "\\s+")        # ignore all whitespace when comparing
  drop_exact <- squish(drop_exact)
  pattern <- if (length(drop_pattern)) str_c("(", drop_pattern, ")", collapse = "|") else NULL
  
  vapply(x, function(s) {
    terms <- split_terms(s)
    terms <- terms[terms != ""]                          # handles leading/trailing/double "+"
    key   <- squish(terms)                               # whitespace-free version used for matching
    drop  <- key %in% drop_exact
    if (!is.null(pattern)) drop <- drop | str_detect(key, pattern)
    terms <- terms[!drop]                                # keep the original spacing of what remains
    if (length(terms) == 0) "1" else str_c(terms, collapse = " + ")
  }, character(1), USE.NAMES = FALSE)
}

# Any term containing n_grasshop or n_grasshop_previous, alone or in an interaction, in any order
n_grasshop_pat <- "(^|[:*])n_grasshop(_previous)?($|[:*])"

# Any term containing bison, alone or in an interaction, in any order
bison_pat <- "(^|[:*])bison($|[:*])"
fri_pat <- "(?<![\\w.])fri(?![\\w.])"

big_func <- function(dat, 
                     param = c("bison + spei + n_grasshop + years_since_last_burn + fri"), 
                     file_name = NULL, 
                     dir_out = "./output/4_sp-mod-out/", 
                     model_selection = F) {
  
  # make directory 
  dir_out <- paste0(dir_out, file_name, "/")
  # create directories if not already present
  dir.create(dir_out, recursive=TRUE) # recursive= TRUE allows the command to make multiple folders if needed
  dir.create(file.path(dir_out, "sp-colonization"))
  dir.create(file.path(dir_out, "sp-cc-change"))
  dir.create(file.path(dir_out, "sp-extinction"))
  # empty folders if data is already in there
  unlink(file.path(dir_out, "sp-colonization/*"))
  unlink(file.path(dir_out, "sp-cc-change/*"))
  unlink(file.path(dir_out, "sp-extinction/*"))
  parameters <- param
  for (s in sp) { # break data down by species 
    start_time <- Sys.time() # document time  
    sp_dat <- dat %>% # filter to species of interest
      filter(species == s)
    ## test if data is missing any factors. If so, drop it from the global model
    if(all(is.na(sp_dat$n_grasshop))){
      parameters <- remove_terms(parameters, drop_pattern = n_grasshop_pat)
    }
    if(length(unique(sp_dat$bison)) < 2){ # if lacking multiple levels of bison, remove parameter
      parameters <- remove_terms(parameters, drop_pattern = bison_pat)  }
    if(length(unique(sp_dat$fri)) < 2){ # if lacking multiple levels of fri, remove parameter
      parameters <- remove_terms(parameters, drop_pattern = fri_pat) 
    }

    
    ##### make model for colonization -----------------------
    col_mod_dat <-
      sp_dat %>% 
      filter(midpoint == 0 & midpoint_next == 0 | midpoint == 0 & midpoint_next != 0)
    parameters_col <- parameters
    if(length(unique(col_mod_dat$bison)) < 2){ # if lacking multiple levels of bison, remove parameter
      parameters_col <- remove_terms(parameters_col, drop_pattern = bison_pat)  }
    if(length(unique(col_mod_dat$fri)) < 2){ # if lacking multiple levels of fri, remove parameter
      parameters_col <- remove_terms(parameters_col, drop_pattern = fri_pat) 
    }
    if(length(unique(col_mod_dat$watershed)) < 2){ # if lacking multiple levels of watersheds, remove parameter
      parameters_col <- remove_terms(parameters_col, drop_exact = c("watershed", "(1|watershed)"))
    }
    
    
    if(sum(col_mod_dat$colonization_event) > min_dat){ # arbitrary cutoff of number colonization events to run model
      col_mod <- tryCatch(
        glm(data = col_mod_dat,
            as.formula(paste0("colonization_event ~ ", parameters_col)), 
            na.action = "na.fail", 
            family = "binomial"),
        error = function(e)  {
          message(paste0("error with colonization model for species ",s,". Passing it."))
          NA # if model fails just produce NA
        },
        warning = function(w) {
          message(paste0("warning with colonization model for species ",s,". Passing it."))
          NA # if model fails just produce NA
        }
      )
      # save result
      if (sum(is.na(col_mod)) == 0) { # dont bother saving if it is NA
        coef_out <- col_mod$coefficients
        if (model_selection == T) {
          col_mod <- summary(get.models(MuMIn::dredge(col_mod), 1)[[1]])
          coef_out <- col_mod$coefficients[,1]
          if(length(coef_out)==1) names(coef_out) = "(Intercept)" # if it's an intercept only model, give it a name
        }
        
        n <- nrow(col_mod_dat) #get number of observations used in this model
        names(n) <- "n" # give it a name
        out <- append(coef_out, n) # add on to our model output
        
        saveRDS(out, paste0(dir_out ,"sp-colonization/4_", s, "-colonization", ".RDS"))
      }
    }
    print("done with colonization")
    
    ##### make model for cover changes ----------------------
    cc_mod_dat <-
      sp_dat %>% 
      filter(midpoint != 0 & midpoint_next != 0)
    parameters_cc <- parameters
    if(length(unique(cc_mod_dat$bison)) < 2){ # if lacking multiple levels of bison, remove parameter
      parameters_cc <- remove_terms(parameters_cc, drop_pattern = bison_pat) 
      }
    if(length(unique(cc_mod_dat$fri)) < 2){ # if lacking multiple levels of fri, remove parameter
      parameters_cc <- remove_terms(parameters_cc, drop_pattern = fri_pat) 
    }
    if(length(unique(cc_mod_dat$watershed)) < 2){ # if lacking multiple levels of watersheds, remove parameter
      parameters_cc <- remove_terms(parameters_cc, drop_exact = c("watershed", "(1|watershed)"))
    }
    
    if(nrow(cc_mod_dat) > min_dat & length(unique(cc_mod_dat$midpoint)) > 1){ # need enough data and more than 1 coverclass
      if (str_detect(parameters_cc, "\\(1\\|")) { # if random effects are present
        cc_mod <- glmer(data = cc_mod_dat,
                        as.formula(paste0("(midpoint_next/midpoint) ~ ", parameters_cc)), 
                        , na.action = "na.fail")
      } else {
        if(!(str_detect(parameters_cc, "\\(1\\|"))) { # if random effects are not present
          cc_mod <- glm(data = cc_mod_dat,
                        as.formula(paste0("(midpoint_next/midpoint) ~ ", parameters_cc)), 
                        , na.action = "na.fail")
        }
      }
      
      if (sum(is.na(cc_mod)) == 0) { # dont bother saving if it is NA. have to use sum for when the model objects have length > 1
        coef_out <- cc_mod$coefficients
        if (model_selection == T) {
          cc_mod <- summary(get.models(MuMIn::dredge(cc_mod), 1)[[1]])
          coef_out <- cc_mod$coefficients[,1]
          if(length(coef_out)==1) names(coef_out) = "(Intercept)" # if it's an intercept only model, give it a name
        }
        
        n <- nrow(cc_mod_dat) #get number of observations used in this model
        names(n) <- "n" # give it a name
        out <- append(coef_out, n) # add on to our model output
        
        saveRDS(out, paste0(dir_out ,"sp-cc-change/4_", s, "-cc-change", ".RDS"))
      }
    }
    print("done with cc changes")

    
    ##### make model for extinction -------------------------
    # filter data
    ext_mod_dat <-
      sp_dat %>% 
      filter(midpoint != 0 & midpoint_next != 0 | midpoint != 0 & midpoint_next == 0)
    # clean up parameters
    parameters_ext <- parameters
    if(length(unique(ext_mod_dat$bison)) < 2){ # if lacking multiple levels of bison, remove parameter
      parameters_cc <- remove_terms(parameters_cc, drop_pattern = bison_pat) 
    }
    if(length(unique(ext_mod_dat$fri)) < 2){ # if lacking multiple levels of fri, remove parameter
      parameters_ext <- remove_terms(parameters_ext, drop_pattern = fri_pat) 
    }
    if(length(unique(ext_mod_dat$watershed)) < 2){ # if lacking multiple levels of watersheds, remove parameter
      parameters_ext <- remove_terms(parameters_ext, drop_exact = c("watershed", "(1|watershed)"))
    }    
    # run model
    if(sum(ext_mod_dat$extinction_event) > min_dat){ # only run if we have enough extinction events
      ext_mod <- tryCatch(
        glm(data = ext_mod_dat,
            as.formula(paste0("extinction_event ~ ", parameters_ext))
            , na.action = "na.fail", 
            family = "binomial"
        ),
        error = function(e)  {
          message(paste0("error with extinction model for species ",s,". Passing it."))
          NA # if model fails just produce NA
        },
        warning = function(w) {
          message(paste0("warning with extinction model for species ",s,". Passing it."))
          NA # if model fails just produce NA
        }
      )

      # save result
      if (sum(is.na(ext_mod)) == 0) { # dont bother saving if it is NA
        coef_out <- ext_mod$coefficients
        if (model_selection == T) {
          ext_mod <- summary(get.models(MuMIn::dredge(ext_mod), 1)[[1]])
          coef_out <- ext_mod$coefficients[,1]
          if(length(coef_out)==1) names(coef_out) = "(Intercept)" # if it's an intercept only model, give it a name
        }
        
        n <- nrow(ext_mod_dat) #get number of observations used in this model
        names(n) <- "n" # give it a name
        out <- append(coef_out, n) # add on to our model output
        
        saveRDS(out, paste0(dir_out ,"sp-extinction/4_", s, "-extinction", ".RDS"))  
      }
      
    }
    print("done with extinction")
    print(paste0("done with ", s))
  }
}
