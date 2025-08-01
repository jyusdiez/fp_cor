## This code is made to perform: 
## - AE33 data filtering and correction
## - Correction of FP x-ssa using literature values from: 
##    + Yus-Diez et al. (2025) (https://doi.org/10.5194/amt-18-3073-2025)
## - Data processing of:
##    + AE33
##    + CLAP
##    + MAAP
##    + Integrating nephelometer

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
  library(tidyverse)
  lapply(cran_pkgs, library, character.only = TRUE) %>% 
    invisible()
  
}

{#Import user defined codes/functions ----
  
  # Import configuration file
  source("./config.R")
  
  # Import main read and process files for the different instruments
  source("./io/instrument_process/ae33_processing.R")
  source("./io/instrument_process/maap_process.R")
  source("./io/instrument_process/scat_processing.R")

  # Import main input/output code needed for the x_ssa correction
  
  source("./io/io_xssa.R")
  
}

# set system time to UTC
Sys.setenv(TZ ="GMT")

{#Main ----
  
  {## Import data ----
    
    # Get files 
    df_fp.r <- read_fp(fp_model)
    df_scat.r <- read_scat(scat_file_path)

  }
  
  # {# Specific filtering :
  # ## - In case the user wants to filter out specific dates from the dataset
  #   df_ae33 <- df_ae33 %>% filter(date>=as.POSIXct("2024-12-18 15:00:00",tz="UTC"))
  #   df_scat <- df_scat %>% filter(date>as.POSIXct("2024-12-18 15:00:00",tz="UTC"))
  #   df_abs_ref <- df_abs_ref %>% filter(date>as.POSIXct("2024-12-18 15:00:00",tz="UTC"))
  # }
  
  {## Process instrument files ----
    
    df_fp <- fp_proc(df_fp.r,fp_model)

    # df_scat.r <- df_scat.r %>% rename(bscat_B_0=bscat_450_tsi,bscat_G_0=bscat_550_tsi,bscat_R_0=bscat_700_tsi,
    #                               bscat_B_90=bscat_450_tsi_90,bscat_G_90=bscat_550_tsi_90,bscat_R_90=bscat_700_tsi_90,
    #                               p=P_tsi,T_air=T_tsi,RH=U_tsi)
    df_scat <- main_neph_process(df_scat.r)
    
    
    # Merge into a single file
    df_all <- merge_data(df_fp,df_scat,df_abs_ref="none")
      
        
    # Filter specific dates
    df_all <- df_all %>%
      filter(date>=as.POSIXct("2023-06-21")) # this period is weird and noisy

    
  }
  
  {# X-ssa correction

    # Correct the attenuation with literature ms values from Yus-Diez et al. (2025)

    m_s_wvs <- 1e-2*c(6.7,7.2,8.4,8.1,7.4,7.0,6.6) # ms from Granada from Yus-Diez et al. (2025) for pti and AE33 wavelengths
    
    df_all_cor <- x_ssa_cor_m(df_all,m_s_wvs)
    
    C_ref <- c(4.85,4.72,4.25,4.12,3.99,3.81,4.3)
    
    abs_cor <- fp_babs_cor(df_all_cor,C_ref,ref = "yd25")
    df_all_cor <- bind_cols(df_all_cor,abs_cor)
    
    print(df_all_cor)
    
  }
  
}



