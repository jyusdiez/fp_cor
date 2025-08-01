## This code aims to perform AE33 data processing: 

## Author:          Jesus Yus Diez
# Organization:     UNG-CRA / Haze Instruments doo
# Date of creation: 2025.07.31

{#Library installation ----
  # Check for missing packages and install them
  cran_pkgs <- c("tidyverse","RColorBrewer","plyr","scales","data.table",
                 "openair","chron","Rcpp","dplyr","tidyr","cowplot","Cairo",
                 "ncdf4","lubridate","RCurl","cluster","factoextra",
                 "RcppRoll","gghighlight","ggridges","gridExtra","colorRamps",
                 "ggpmisc","ggforce","zoo")
  
  is_installed <- cran_pkgs %in% rownames(installed.packages())
  if(any(is_installed == FALSE)){
    install.packages(cran_pkgs[!is_installed])
  }
  # Load packages
  lapply(cran_pkgs, library, character.only=TRUE) %>% 
    invisible()
  
}

{#Import user defined codes/functions ----
  
  source("../utils/funs.R")
  source("../utils/fp_utils.R")
  
  source("../../config.R")
  
}

# set system time to UTC
Sys.setenv(TZ ="GMT")


{# Define instrument specific wavelengths and its instrumental MACs
  
  lambda_ae33 <- c(370,470,520,590,660,880,950)
  MAC_ae33    <- c(18.47,14.54,13.14, 11.58, 10.35, 7.77, 7.19)
  channels    <- 1:length(lambda_ae33)
}