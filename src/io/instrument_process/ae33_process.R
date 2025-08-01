## This code aims to perform AE33 data processing: 

## Author:          Jesus Yus Diez
# Organization:     UNG-CRA / Haze Instruments doo
# Date of creation: 2025.05.16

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

# Main functions to read and process AE33 data 

read_ae33 <- function(ae33_file_path){ # Import data
  # ae33_file_path <- "/Users/jesusyus/Documents/Postdoc_UNG/Campaigns/Ljubljana_MAC_Sp2_2025/Data/Campaign/AE33/AE43-P00-00001"
  
  # Get files from directory (with concatenated files as in AE33 logger)
  if (fs_ae33=="merged") {
    df_ae33 <- read.csv(ae33_file_path)
    df_ae33 <- if(ae33_cams){
                  ae33_cams_renaming(df_ae33)
                } else {
                  df_ae33$date <- as.POSIXct(df_ae33$date,tz = "UTC")
                  df_ae33
                }
    
  }else if(fs_ae33=="path"){
    df_ae33 <- ae33_merge(ae33_file_path)
  }
  
  return(df_ae33)
}

ae33_process <- function(df_ae33){
  
  # Process data 
  #Filter for Status errors & recalculate BC
  df_ae33 <- ae33_filtering(df_ae33)
  df_ae33 <- ae33_bc_recalc(df_ae33)
  
  #Check for the FLE
  fle_out <- ae33_fle_check(df_ae33)
  df_ae33 <- fle_out$df_ae33
  coef_df <- fle_out$coef_df
  
  # Compute b_atn
  C_filt = 1.39 # M8060 filter tape C
  df_ae33 <- ae33_batn(df_ae33,C0 = C_filt)
  
  # Standard T&P conversion
  T_ref <- 273.15   #K;   Desired standard temperature
  P_ref <- 1013.25  #hPA; Desired standard pressure
  df_ae33_stp <- ae33_stp(df_ae33,T0=T_ref,p0=P_ref)
  
  df_ae33_stp <- ae33_aae(df = df_ae33_stp,wvs=lambda_ae33)
  
  # Write data
  
  write.csv(df_ae33,paste0(out,ae33_model,"_",site,"_proc.csv"),row.names = FALSE)
  write.csv(df_ae33_stp,paste0(out,ae33_model,"_",site,"_proc_stp.csv"),row.names = FALSE)
  
  return(df_ae33_stp)
  
}

ae33_process_cor <- function(df_ae33){
  
  # Process data 
  #Filter for Status errors & recalculate BC
  df_ae33 <- ae33_filtering(df_ae33)
  df_ae33 <- ae33_bc_recalc(df_ae33)
  
  #Check for the FLE
  fle_out <- ae33_fle_check(df_ae33)
  df_ae33 <- fle_out$df_ae33
  coef_df <- fle_out$coef_df
  
  # If manual FLE is needed:
  df_ae33 <- ae33_fle_cor(df_ae33,coef_df)
  
  # Compute b_atn
  C_filt = 1.39 # M8060 filter tape C
  df_ae33 <- ae33_batn(df_ae33,C0 = C_filt)
  
  # Standard T&P conversion
  T_ref <- 273.15   #K;   Desired standard temperature
  P_ref <- 1013.25  #hPA; Desired standard pressure
  df_ae33_stp <- ae33_stp(df_ae33,T0=T_ref,p0=P_ref)
  
  df_ae33_stp <- ae33_aae(df = df_ae33_stp,wvs=lambda_ae33)
  
  # Write data
  
  write.csv(df_ae33,paste0(out,ae33_model,"_",site,"_proc.csv"),row.names = FALSE)
  write.csv(df_ae33_stp,paste0(out,ae33_model,"_",site,"_proc_stp.csv"),row.names = FALSE)
  
  return(df_ae33_stp)
  
}


ae33_average <- function(df_ae33,avg_t){
  
  # Time average + flagging
  df_ae33_avg <- ae33_avg_flags(df_ae33,avg_time=avg_t)
  
  # Compute the AAE's for: original data, recalculated data, 370 to 660 nm
  df_ae33_avg <- ae33_aae(df = df_ae33_avg,wvs=lambda_ae33)
  
  plot(multimode::locmodes(df_ae33_avg$AAE,mod0 = 1,lowsup = 0,uppsup = 7)) # Quick representation
  
  
  write.csv(df_ae33_avg,paste0(out,ae33_model,"_",site,"_stp_",gsub(" ","",avg_t),".csv"),row.names = FALSE)

  return(df_ae33_avg)
  
}

ae33_average_sd <- function(df_ae33,avg_t){
  # Time average + flagging
  df_ae33_avg <- ae33_avg_flags(df_ae33,avg_time=avg_t)
  
  # Compute the AAE's for: original data, recalculated data, 370 to 660 nm
  df_ae33_avg <- ae33_aae(df = df_ae33_avg,wvs=lambda_ae33)
  
  plot(multimode::locmodes(df_ae33_avg$AAE,mod0 = 1,lowsup = 0,uppsup = 7)) # Quick representation
  
  # Standard deviation of the averaged data
  
  df_ae33_avg_sd <- ae33_sd(df=df_ae33,df_avg=df_ae33_avg,avg_time = avg_t)
  
  df_ae33_avg_sd <- merge(df_ae33_avg,df_ae33_avg_sd)
  
  write.csv(df_ae33_avg_sd,paste0(out,ae33_model,"_",site,"_stp_avg_sd_",gsub(" ","",avg_t),".csv"),row.names = F)
  
  return(df_ae33_avg_sd)
  
}

# Main chunk to process the data according to the needed output (high resolution vs averaging)

main_ae33_process <- function(df_ae33){
  
  df_ae33 <- ae33_process(df_ae33)
  
  print("AE33 processing finished")
  
  df_ae33_avg <- ae33_average_sd(df_ae33,avg_t)
  
  print("AE33 average finished")
  
  return(df_ae33_avg)
}

main_ae33_process_cor <- function(df_ae33){
  
  df_ae33 <- ae33_process_cor(df_ae33)
  
  print("AE33 processing finished")
  
  
  df_ae33_avg <- ae33_average_sd(df_ae33,avg_t)
  
  print("AE33 average finished")
  
  
  return(df_ae33_avg)
}

