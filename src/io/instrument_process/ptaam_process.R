## This code aims to provide useful functions to preprocess and import PTAAM data: 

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
  lapply(cran_pkgs, library, character.only = TRUE) %>% 
    invisible()
  
}

{# Load defined functions 
  
  source("../utils/funs.R")
  source("../utils/pti_utils.R")
  
  source("../../config.R")
  
}


read_ptaam <- function(pti_file_path){
  
  if (fs_pti=="merged") {
    
    df_ptm <- read.table(pti_file_path,header = T,sep = "\t")[-1,]
    df_ptm <- pti_arrange(df_ptm)    
  }else if(fs_pti=="path"){
    
    df_ptm <- pti_merge(pti_file_path)
    
  }
  
  return(df_ptm)
  
}

ptaam_process <- function(df_pti){
  
  # Stp
  df_pti_stp <- pti_stp(df_pti,T0 = 273.15,p0 = 1013.25)
  
  # Compute the pti AAE
  df_pti_stp <- pti_aae(df = df_pti_stp,pti_model = pti_model)
  
  return(df_pti_stp)
}

ptaam_average <- function(df_pti){
  

  # Time average + flagging
  avg_t <- "15 min"
  df_pti_avg <- pti_avg_flags(df_pti,avg_time=avg_t)
  
  # Compute the pti AAE
  df_pti_avg <- pti_aae(df = df_pti_avg,pti_model = pti_model)
  
  write.csv(df_pti_avg,paste0(out,pti_model,"_",site,"_stp_avg_",gsub(" ","",avg_t),".csv"),row.names = F)
  
  return(df_pti_avg)

}

ptaam_average_sd <- function(df_pti){
  
  # Time average + flagging
  df_pti_avg <- pti_avg_flags(df_pti,avg_time=avg_t)
  
  # Compute the pti AAE
  df_pti_avg <- pti_aae(df = df_pti_avg,pti_model = pti_model)
  
  # Standard deviation of the averaged data
  
  df_pti_avg_sd <- pti_sd(df=df_pti,df_avg=df_pti_avg,avg_time = avg_t)
  df_pti_avg_sd <- merge(df_pti_avg,df_pti_avg_sd)
  
  write.csv(df_pti_avg_sd,paste0(out,pti_model,"_",site,"_stp_avg_sd",gsub(" ","",avg_t),".csv"),row.names = F)
  
  return(df_pti_avg_sd)
  
}

# Main chunk to process the data according to the needed output (high resolution vs averaging)

main_ptaam_process <- function(df_pti){
  
  df_pti <- ptaam_process(df_pti)
  print("ptaam processing finished -> average")
  
  
  df_pti_avg <- ptaam_average_sd(df_pti)
  
  return(df_pti_avg)
}




