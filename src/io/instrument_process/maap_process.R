## This code aims to perform MAAP data processing: 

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


read_maap <- function(maap_file_path){
  df_mp <- read.csv(maap_file_path)
  df_mp <- maap_prep(df_mp)
  
  return(df_mp)
}

maap_average <- function(df_mp,avg_t){
  
  # Time average + flagging
  df_mp_avg <- maap_avg_flags(df_mp,avg_time=avg_t)
  
  write.csv(df_mp_avg,paste0(out,"maap","_",site,"_stp_",gsub(" ","",avg_t),".csv"),row.names = FALSE)
  
  return(df_mp_avg)
}

maap_average_sd <- function(df_mp,avg_t){
  
  # Time average + flagging
  df_mp_avg <- maap_avg_flags(df_mp,avg_time=avg_t)
  
  # Standard deviation of the averaged data
  
  df_mp_avg_sd <- maap_sd(df=df_mp,df_avg=df_mp_avg,avg_time = avg_t)
  
  df_mp_avg_sd <- merge(df_mp_avg,df_mp_avg_sd)
  
  write.csv(df_mp_avg_sd,paste0(out,"maap","_",site,"_stp_avg_sd_",gsub(" ","",avg_t),".csv"),row.names = FALSE)
  
  return(df_mp_avg_sd)
}


main_maap_process <- function(df_mp){
  
  df_mp_avg <- maap_average_sd(df_mp,avg_t)
  
  print("MAAP average finished")
  
  return(df_mp_avg)
}


