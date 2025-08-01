## This code aims to perform Nephelometer data processing: 

## Author:          Jesus Yus Diez
# Organization:     UNG-CRA / Haze Instruments doo
# Date of creation: 2025.05.16

{#Library installation ----
  library(tidyverse)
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
  source("../utils/scat_utils.R")
  
  source("../../config.R")
  
}

# set system time to UTC
Sys.setenv(TZ ="GMT")



{ #Define instrument specific wavelengths
  
  lambda_aurora <-  c(450,525,653)
  lambda_tsi <-     c(450,550,700)
  
  lambda_nephe <- if(nephe_model%in%c("TSI","tsi")){lambda_tsi}else{lambda_aurora}
}

read_scat <- function(scat_file_path){ # Import data

  if (fs_scat=="merged") {
    df_neph <- read.csv(scat_file_path)
    df_neph <- if(scat_cams){
      nephe_cams_renaming(df_neph)
      } else {
        df_neph$date <- as.POSIXct(df_neph$date,tz = "UTC")
        df_neph
        }
    
  }else if(fs_scat=="path"){
    # Get files from directory
    df_neph <- nephe_merge(scat_file_path,nephe_model,logger_type)
  }
  
  return(df_neph)
}

neph_process <- function(df_neph){
  
  # Process data 

  # Truncation correction:
  df_neph <- nephe_trunc_correction(df_neph,nephe_model)
  
  # Standard T&P conversion
  T_ref <- 273.15   #K;   Desired standard temperature
  P_ref <- 1013.25  #hPA; Desired standard pressure
  df_neph_stp <- nephe_stp(df_neph,T0=T_ref,p0=P_ref)
  
  df_neph_stp <- nephe_intensive(df = df_neph_stp,lambda_nephe)
  
  # Write data
  
  write.csv(df_neph,paste0(out,nephe_model,"_",site,"_proc.csv"),row.names = FALSE)
  write.csv(df_neph_stp,paste0(out,nephe_model,"_",site,"_proc_stp.csv"),row.names = FALSE)
  
  
  return(df_neph_stp)
  
}

neph_average <- function(df_neph,avg_t){
  # Time average + flagging

  df_neph_avg <- nephe_avg_flags(df_neph,avg_time=avg_t)
  
  # Compute: BF, SAE, g
  df_neph_avg <- nephe_intensive(df = df_neph_avg,lambda_nephe)
  
  write.csv(df_neph_avg,paste0(out,nephe_model,"_",site,"_stp_avg_",gsub(" ","",avg_t),".csv"),row.names = FALSE)
  
  return(df_neph_avg)
}

neph_average_sd <- function(df_neph,avg_t){
  # Time average + flagging

  df_neph_avg <- nephe_avg_flags(df_neph,avg_time=avg_t)
  
  # Compute: BF, SAE, g
  df_neph_avg <- nephe_intensive(df = df_neph_avg,lambda_nephe)
  
  # Standard deviation of the averaged data
  
  df_neph_avg_sd <- nephe_sd(df=df_neph,df_avg=df_neph_avg,avg_time = avg_t)
  
  df_neph_avg_sd <- merge(df_neph_avg,df_neph_avg_sd)
  
  write.csv(df_neph_avg_sd,paste0(out,nephe_model,"_",site,"_stp_avg_sd_",gsub(" ","",avg_t),".csv"),row.names = F)
  
  return(df_neph_avg_sd)
  
}

# Main chunk to process the data according to the needed output (high resolution vs averaging)

main_neph_process <- function(df_neph){
  
  df_neph <- neph_process(df_neph)
  
  print("Nephelometer processing finished")
  
  df_neph_avg <- neph_average_sd(df_neph,avg_t)
  
  print("Nephelometer averaging finished")
  
  return(df_neph_avg)
}














