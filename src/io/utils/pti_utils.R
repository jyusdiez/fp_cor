## This code aims to provide useful functions for ptaam analysis: 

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

  source("./funs.R")
  source("../../config.R")
  
}


pti_merge <- function(pti_file_path){
  #Obtain the file list
  file_list_pti <- list.files(path = pti_file_path,
                                pattern = "results_",
                                recursive = T,full.names = T)
  
  #Get the header from the first file
  df_header <- as.character(read.table(file_list_pti[1],
                                       header = F,nrows = 1,sep = "\t")) %>% 
    trimws()
  
  
  for (file in file_list_pti){
    # if the merged df doesn't exist, create it
    if (!exists("df")){
      df <- read.table(file, header=F, sep = "\t" , skip = 1, dec=".")
    } else {
      df_temp <- read.table(file, header=F, sep = "\t" , skip = 1, dec=".")
      df <- rbind(df, df_temp)
      rm(df_temp)
    }
  }
  
  colnames(df) <- df_header
  
  df$DateTime <- as.POSIXct(df$DateTime) # usually recorded in local time
  
  df <- df %>% 
    dplyr::rename(.,"date"="DateTime") %>% 
    dplyr::select(-ID)
  
  cols_abs <- grep("abs",names(df))
  colnames(df)[cols_abs] <- paste0("babs_",pti_wvs)
  

  return(df)
  # head(df_pti)

}

pti_arrange <- function(df){
  colnames(df)[1] <- "date"
  
  df$date <- as.POSIXct(df$date)
  # df$date <- as.POSIXct(df$date-2*60*60,tz = "UTC") #Convert to UTC
  
  df[,c(2:length(df))] <- sapply(df[,c(2:length(df))],as.numeric)
  
  df <- df[!is.na(df[,2]),]
  
  # Rename vars
  cols_abs <- grep("abs",names(df))
  colnames(df)[cols_abs] <- paste0("babs_",pti_wvs)
  
  return(df)
  
}

pti_cal_cor <- function(df){
  cols_abs <- grep("babs",names(df))
  
  if (pti_model=="ptaam-3l") {
    
    f_b=0.9644
    f_g=1.057
    f_r=0.999
    
    df[,cols_abs[1]] <- df[,cols_abs[1]]*f_b
    df[,cols_abs[2]] <- df[,cols_abs[2]]*f_g
    df[,cols_abs[3]] <- df[,cols_abs[3]]*f_r
  }
  
return(df)
  
}


pti_stp <- function(df,T0,p0){
  # Assuming Pressure is reported in hPa and Temperature in Celsius
  
  cols_abs <- grep("babs",names(df))
  
  t_ptm <- 273.15+25
  p_ptm <- 1000
  T_ref <- T0
  P_ref <- p0
  
  df_stp <- df
  
  for (i in cols_abs) {
    df_stp[,i] <- df_stp[,i]*P_ref/p_ptm*t_ptm/T_ref
  }  
  return(df_stp)
}

pti_avg_flags <- function(df,avg_time){## Filtering /flags
  
  if (pti_post_cal) {
    df <- pti_cal_cor(df)
  }
  
  cols_abs <- grep("babs",names(df))
  start_pti <- floor_date(as.POSIXct(df$date[1],tz="UTC"),unit = "hour")
  
  df_ptm_avg <- timeAverage(df,avg.time = avg_time,start.date =start_pti) 
  df_ptm_avg_median <- timeAverage(df,avg.time = avg_time,start.date =start_pti,statistic = "median") 
  
  df_ptm_avg[,"flag_ptaam"] <- ifelse((df_ptm_avg[,cols_abs[1]]-df_ptm_avg_median[,cols_abs[1]])/df_ptm_avg[,cols_abs[1]]>0.25,4,1)
  df_ptm_avg[,"flag_ptaam"] <- ifelse((df_ptm_avg[,last(cols_abs)]-df_ptm_avg_median[,last(cols_abs)])/df_ptm_avg[,last(cols_abs)]>0.25,4,df_ptm_avg$flag_ptaam)
    
  return(df_ptm_avg)  
}


pti_aae <- function(df,pti_model){
  cols_abs <- grep("babs",names(df))
  
  if(pti_model=="ptaam-2l"){
    df[,'AAE_pti'] <- -log(df[,cols_abs[1]]/df[,cols_abs[2]])/log(450/808)
  }
  else if(pti_model=="ptaam-3l"){
    
    df[,'AAE_pti'] <- apply(df[,cols_abs], 1,function(x) ae_log(x, wvs = pti_wvs))
    df[,'AAE_pti_r2'] <- apply(df[,cols_abs], 1,function(x) ae_log_r2(x, wvs = pti_wvs))
  }

  return(df)
}


pti_sd <- function(df,df_avg,avg_time){# Sd and error propagation
  
  cols_abs <- grep("babs",names(df))
  
  start_ptaam <- floor_date(as.POSIXct(df$date[1],tz="UTC"),unit = "hour")
  
  df_sd <- timeAverage(df,statistic = "sd",avg.time = avg_time,start.date = start_ptaam)
  colnames(df_sd)[-1] <- paste0("sd_",colnames(df_sd)[-1])
  
  df_sd$flag_ptaam <- df_avg$flag_ptaam
  
  if(pti_model=="ptaam-2l"){
    sigma_pti <-c(0.04,0.06)
  }
  else if(pti_model=="ptaam-3l"){
    sigma_pti <-c(0.04,0.06,0.06)
  }
    
  j <- 1
  for (i in cols_abs) {
    df_sd[,cols_abs] <- sqrt(df_sd[,cols_abs]^2+(sigma_pti[j]*df_avg[,cols_abs])^2)
    j <- j+1
  }
  # df_sd$sd_babs_450_v2 <- (1+loss_sampling)*df_sd$sd_babs450
  # df_sd$sd_babs_808_v2 <- (1+loss_sampling)*df_sd$sd_babs808
  
  if(pti_model=="ptaam-2l"){
    df_sd[,'sd_AAE_pti'] <- 1/abs(df_avg$AAE_pti)*sqrt((df_sd[,cols_abs[1]]/df_avg[,cols_abs[1]])^2+
                                                    (df_sd[,cols_abs[2]]/df_avg[,cols_abs[2]])^2)
  }
  else if(pti_model=="ptaam-3l"){
    df_sd[,'sd_AAE_pti']<- apply(df_avg[,cols_abs],
                                  1,function(x) ae_log_r2_sd(x,x.std = 0,y.std = sigma_pti,wvs = pti_wvs))
  }
  
  return(df_sd)
}


