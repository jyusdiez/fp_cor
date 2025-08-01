## This code is made to perform: 
## - FP, Abs ref and Nephe data filtering and correction
## - Analysis on the FP's x-ssa (C and m_s)
## - Correction using derived x-ssa C and m_s values
## - Data processing of:
##    + AE33
##    + CLAP
##    + MAAP
##    + Integrating nephelometer
##    + PTI: PTAAM-2l/3l

## Author:          Jesus Yus Diez
# Organization:     UNG-CRA / Haze Instruments doo
# Date of creation: 2025.02.15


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

{#Import defined codes/functions ----
  
  # Import configuration file
  source("./config.R")

  # Import main read and process files for the different instruments
  source("./io/instrument_process/ae33_processing.R")
  source("./io/instrument_process/maap_process.R")
  source("./io/instrument_process/scat_processing.R")
  source("./io/instrument_process/pnsd_processing.R")
  source("./io/instrument_process/ptaam_process.R")
  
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
    df_abs_ref.r <- read_abs_ref(ref_ins)

  }
  
  {## Date periods filtering ----
  # ## - In case the user wants to filter out instrument-specific dates from the dataset before processing
  #   df_fp.r <- df_fp.r %>% filter(date>=as.POSIXct("2024-12-18 15:00:00",tz="UTC"))
  #   df_scat.r <- df_scat.r %>% filter(date>as.POSIXct("2024-12-18 15:00:00",tz="UTC"))
  #   df_abs_ref.r <- df_abs_ref.r %>% filter(date>as.POSIXct("2024-12-18 15:00:00",tz="UTC"))
  }
  
  {## Process instrument files ----

    df_fp <- fp_proc(df_fp.r,fp_model)
    df_abs_ref <- abs_ref_proc(df_abs_ref.r,ref_ins)
    
    # df_scat.r <- df_scat.r %>% rename(bscat_B_0=bscat_450_tsi,bscat_G_0=bscat_550_tsi,bscat_R_0=bscat_700_tsi,
    #                               bscat_B_90=bscat_450_tsi_90,bscat_G_90=bscat_550_tsi_90,bscat_R_90=bscat_700_tsi_90,
    #                               p=P_tsi,T_air=T_tsi,RH=U_tsi)
    df_scat <- main_neph_process(df_scat.r)
    
    
    # Merge into a single file
    df_all <- merge_data(df_fp,df_scat,df_abs_ref)
    
    # Daet filtering for all instruments
    df_all <- df_all %>%
      filter(date>=as.POSIXct("2023-06-21"))
      # filter(date<=as.POSIXct("2025-02-17")|
      #          date>as.POSIXct("2025-02-21")) %>% # this period is weird and noisy
      # filter(date<=as.POSIXct("2025-01-31 08:00:00")|
      #          date>as.POSIXct("2025-02-07 09:30:00")) # During this period we tried online ptaam and did not worked

    
  }
  
  {# X-ssa correction ----
   # Obtain and correct the FP attenuation with the co-located reference instrument
    wvs <- wvs_all(ref_ins)
    
    result <- x_ssa_cor(df_all,wvs) # Apply correction
    df_all_cor <- result$df_all         # Extract data frame  
    C_fp <- result$c_reg                # Extract table with C and ms values: also saved in '.Data/out/'
    
    # Derive absorption for the scat corrected values
    col_atn_cor <- paste("batn",wvs,fp_model,"cor",sep = "_")
    abs_cor <- fp_babs_cor(df_all_cor[,col_atn_cor],C_ref=C_fp$C_ref,ref = "fit")
    df_all_cor <- bind_cols(df_all_cor,abs_cor)
    
  }
  
  {# C vs size ----
    # Import & process PSD data
    l_psd <- read_pnsd(smps_file_path,opc_file_path,aps_file_path = NULL)
    df_pnsd <- main_pnsd_process(l_psd)
    
    #Average (if needed) and merge data
    df_all_out_1h <- timeAverage(df_all_cor,avg.time = "1 hour") # In case the pnsd resolution is 1 hour instead of 15 min
    df_all_size <- merge(df_all_cor,df_pnsd,by="date")
    
    # Generate plots
    plot_c_size(df_size=df_size,wvs_ref = l_pti,wvs_fp = l_fp)
    
  }
  
}



