## This code aims to perform pnsd data processing: 
## Author:          Jesus Yus Diez
# Organization:     UNG-CRA / Haze Instruments doo
# Date of creation: 2025.06.05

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
  source("../utils/pnsd_utils.R")
  
  source("../../config.R")
  
}

# set system time to UTC
Sys.setenv(TZ ="GMT")


read_pnsd <- function(smps_file_path,opc_file_path,aps_file_path){ # Import data
  
  if (fs_smps=="merged") {
    df_smps <- read.csv(smps_file_path)
    df_smps <- smps_preproc(df_smps)
    # In Demokritos OPC and SMPS have different timestamps (1 h vs 5 min)
    # start_smps <- round_date(as.POSIXct(df_smps$date[1],tz="UTC"),unit = "hour")
    # df_smps <- timeAverage(df_smps,avg.time = "1 hour",data.thresh = 60,
    #                       start.date = start_smps)
  }else if(fs_smps=="path"){ 
    # Get files from directory
    df_smps <- smps_merge(smps_file_path[1],smps_file_path[2]) # writes dN and dV as output and returns them as a list
  }else if(fs_smps=="none"){ 
    df_smps <- NULL
  }
  
  if (fs_opc=="merged") {
    df_opc_n <- read.csv(paste0(opc_file_path,opc_file_name_n))
    df_opc_mass <- read.csv(paste0(opc_file_path,opc_file_name_m))
    df_opc <- opc_preproc(df_opc_n,df_opc_mass)
    
  }else if(fs_opc=="none"){ 
    df_opc <- NULL
  }
  
  if (fs_aps=="merged") {
    df_aps <- read.csv(paste0(aps_file_path,"/Data/",aps_file_name))
    df_aps <- aps_preproc(df_aps)
  }else if(fs_aps=="none"){ 
    df_aps <- NULL
  }
  
  return(list(
    df_smps=df_smps,
    df_aps=df_aps,
    df_opc=df_opc))
  
  
}

pnsd_process <- function(l_pnsd){
  
  #Extract each data frame from the list
  df_smps <- l_pnsd$df_smps
  df_aps  <- l_pnsd$df_aps
  df_opc  <- l_pnsd$df_opc
  
  rm(l_pnsd) # empty memory space
  gc()
  
  # File merging + moment calculus
  # Obtain the total number concentration (N), the effective diameter (Deff), and the PM concentration
  
  if (!is.null(df_smps)&!is.null(df_aps)) {
    df_pnsd <- moments_smps_aps(df_smps,df_aps)
  }else if (!is.null(df_smps)&!is.null(df_opc)) {
    df_pnsd <- moments_smps(df_smps)
    
    df_pnsd <- merge(df_pnsd,df_opc[,c("date","PM1","PM2.5","PM10")],by="date",all.x = T)
  }else{
    df_pnsd <- moments_smps(df_smps)
  }

  write.csv(df_pnsd,paste0(out,"pnsd_",site,"_proc.csv"),row.names = FALSE)
  
  return(df_pnsd)
  
}


pnsd_average <- function(df_pnsd,avg_t){
  
  
  # Time average + flagging
  df_pnsd_avg <- pnsd_avg(df_pnsd,avg_time=avg_t)
  
  # Write data
  
  write.csv(df_pnsd_avg,paste0(out,"pnsd_",site,gsub(" ","",avg_t),".csv"),row.names = FALSE)
  
  return(df_pnsd_avg)
  
}


pnsd_average_sd <- function(df_pnsd,avg_t){
  
  # Obtain the total number concentration (N), the effective diameter (Deff), and the PM concentration
  
  # Time average + flagging

  df_pnsd_avg <- pnsd_avg(df_pnsd,avg_time=avg_t)
  
  # Standard deviation of the averaged data
  
  df_pnsd_avg_sd <- pnsd_sd(df=df_pnsd,avg_time = avg_t)
  
  df_pnsd_avg_sd <- merge(df_pnsd_avg,df_pnsd_avg_sd,by = "date")
  
  # Write data
  
  write.csv(df_pnsd_avg_sd,paste0(out,"pnsd_",site,"_stp_SD_",gsub(" ","",avg_t),".csv"),row.names = F)

  return(df_pnsd_avg_sd)
  
}

# Main chunk to process the data according to the needed output (high resolution vs averaging)

main_pnsd_process <- function(l_pnsd){
  
  df_pnsd <- pnsd_process(l_pnsd)
  
  print("PNSD processing finished")
  
  df_pnsd_avg <- pnsd_average_sd(df_pnsd,avg_t)
  
  return(df_pnsd_avg)
}



