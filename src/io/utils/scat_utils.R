## This code aims to provide useful functions for the FP analysis: 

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

{ #Define instrument specific wavelengths
  
  lambda_aurora <-  c(450,525,653)
  lambda_tsi <-     c(450,550,700)
  
}

nephe_cams_renaming <- function(df){
  
  df_rn <- df %>% rename(bscat_B_0=b_scat_450,bscat_G_0=b_scat_525,bscat_R_0=b_scat_635,
                      bscat_B_90=b_bscat_450,bscat_G_90=b_bscat_525,bscat_R_90=b_bscat_635,
                      p=P_int,T_air=T_int,RH=RH_int)
  
  df_rn$date <- as.POSIXct(df_rn$date,tz = "UTC")
  
  return(df_rn)
  
}

nephe_merge <- function(scat_file_path,nephe_model,logger_type){
  # Get files
  if(nephe_model=="aurora_4000"&logger_type=="haze"){
    #Obtain the file list
    file_list_neph <- list.files(path = scat_file_path,
                                 pattern = "data_nephelometer_",
                                 recursive = T,full.names = T)
    
    
    df_header <- as.character(read.table(file_list_neph[1],header = F,nrows = 1,sep = "\t"))
    df_header <- gsub(" ","_",df_header)
    
    df_neph <- NULL
    
    for (i in file_list_neph) {
      
      if (!exists("df_neph")) {
        df_neph <-  read.table(i,header = F,skip=2,blank.lines.skip = T,fill = T,sep="\t")
        df_neph <- df_neph[!df_neph$V2=="",]
      }else{
        
        df_temp <-  read.table(i,header = F,skip=2,blank.lines.skip = T,fill = T,sep="\t")
        df_temp <- df_temp[!df_temp$V2=="",]
        df_temp[,3:length(df_temp)] <- sapply(df_temp[,3:length(df_temp)],as.numeric)
        df_neph <- bind_rows(df_neph,df_temp)
      }
      # rm(df_temp,df_neph)
      
    }
    
    # c(15, 30, 45, 60, 75, 90 )
    df_header_v2 <- c(df_header[1:2],"bscat_R_0","bscat_G_0","bscat_B_0",
                      "bscat_R_15","bscat_G_15","bscat_B_15",
                      "bscat_R_30","bscat_G_30","bscat_B_30",
                      "bscat_R_45","bscat_G_45","bscat_B_45",
                      "bscat_R_60","bscat_G_60","bscat_B_60",
                      "bscat_R_75","bscat_G_75","bscat_B_75",
                      "bscat_R_90","bscat_G_90","bscat_B_90", df_header[9:12],"connections","n_wv")
    
    colnames(df_neph) <- df_header_v2
    
    df_neph$DateTime_computer <- as.POSIXct(strptime(df_neph$DateTime_computer,format ="%Y-%m-%d %H:%M:%S",tz = "UTC"))
    colnames(df_neph)[1] <- "date"
    df_neph$DateTime_nephelometer <- as.POSIXct(strptime(df_neph$DateTime_nephelometer,format ="%d/%m/%Y%H:%M:%S",tz = "UTC"))
    colnames(df_neph)[2] <- "date_nph"
    
    
  }else{
    print("This function does not work for your data,
          please make sure to have a merged data frame to import for processing it.")
  }
  
  
  
  write.csv(df_neph,paste0(out,"nephe_raw_all_20241218_20250225.csv"),row.names = F)

  return(df_neph)
}

nephe_trunc_correction <- function(df,nephe_model){
  
  if (nephe_model=="aurora_4000") {
    # Teri et al. (2022) correction scheme for Csae based on Muller et al. (2011) 
    
    f_GR_2021<--log(df$bscat_G_0/df$bscat_R_0)/log(525/635)
    f_BR_2021<--log(df$bscat_B_0/df$bscat_R_0)/log(450/635)
    f_BG_2021<--log(df$bscat_B_0/df$bscat_G_0)/log(450/525)
    df$bscat_B_0_muller<-df$bscat_B_0*(1.361-0.159*f_BG_2021)
    df$bscat_G_0_muller<-df$bscat_G_0*(1.352-0.151*f_BR_2021)
    df$bscat_R_0_muller<-df$bscat_R_0*(1.334-0.135*f_GR_2021)
    
  }else if(nephe_model=="aurora_3000"){
    # Muller et al. (2011) 
    
    f_GR_2021<--log(df$bscat_G_0/df$bscat_R_0)/log(525/635)
    f_BR_2021<--log(df$bscat_B_0/df$bscat_R_0)/log(450/635)
    f_BG_2021<--log(df$bscat_B_0/df$bscat_G_0)/log(450/525)
    df$bscat_B_0_muller<-df$bscat_B_0*(1.455-0.189*f_BG_2021)
    df$bscat_G_0_muller<-df$bscat_G_0*(1.434-0.176*f_BR_2021)
    df$bscat_R_0_muller<-df$bscat_R_0*(1.403-0.156*f_GR_2021)
    
    
  }else if(nephe_model=="tsi"){
    # Muller et al. (2011) 
    
    f_GR_2021<--log(df$bscat_G_0/df$bscat_R_0)/log(550/700)
    f_BR_2021<--log(df$bscat_B_0/df$bscat_R_0)/log(450/700)
    f_BG_2021<--log(df$bscat_B_0/df$bscat_G_0)/log(450/550)
    df$bscat_B_0_muller<-df$bscat_B_0*(1.345-0.146*f_BG_2021)
    df$bscat_G_0_muller<-df$bscat_G_0*(1.319-0.129*f_BR_2021)
    df$bscat_R_0_muller<-df$bscat_R_0*(1.279-0.105*f_GR_2021)
    
  }
  
  
  return(df)
  
}


nephe_stp <- function(df,T0,p0){
  # Assuming Pressure is reported in hPa and Temperature in Celsius

  cols_scat <- grep("bscat",names(df))
  
  df_stp <- df
  
  for (i in cols_scat) { # I convert only the scattering variables 
    df_stp[,i] <- df[,i]*p0/(df$p)*(df$T_air+T0)/T0
  }
  
  return(df_stp)
}

nephe_avg_flags <- function(df,avg_time){
  # Average after correction for truncation
  start_nephe <- floor_date(as.POSIXct(df$date[1],tz="UTC"),unit = "hour")
  
  df_avg <- timeAverage(df,avg.time = avg_time,
                             start.date = start_nephe)
  df_avg_median <- timeAverage(df,avg.time = avg_time,statistic = "median",
                                    start.date = start_nephe)
  
  {## filtering/flags ----
    
    df_avg$flag_neph <- ifelse((df_avg$bscat_B_0-df_avg_median$bscat_B_0)/df_avg$bscat_B_0>0.2,4,1)
    df_avg$flag_neph <- ifelse((df_avg$bscat_B_90-df_avg_median$bscat_B_90)/df_avg$bscat_B_90>0.2,4,df_avg$flag_neph)
    
    df_avg$flag_neph <- ifelse(hour(df_avg$date)==0,4,df_avg$flag_neph)
    df_avg$flag_neph <- ifelse(df_avg$RH>40,4,1)
  }
  
  return(df_avg)
  
}

nephe_intensive <- function(df,lambda_nephe){
  # Intensive properties
  
  ### BF 
  
  df$BF_B <- df$bscat_B_90/df$bscat_B_0_muller
  df$BF_G <- df$bscat_G_90/df$bscat_G_0_muller
  df$BF_R <- df$bscat_R_90/df$bscat_R_0_muller
  
  # Asymmetry parameter - B. Andrews empirical estimation
  
  df$g_B <- -7.143889*(df$BF_B)^3+7.464439*(df$BF_B)^2-3.96356*(df$BF_B)+0.9893
  df$g_G <- -7.143889*(df$BF_G)^3+7.464439*(df$BF_G)^2-3.96356*(df$BF_G)+0.9893
  df$g_R <- -7.143889*(df$BF_R)^3+7.464439*(df$BF_R)^2-3.96356*(df$BF_R)+0.9893
  
  ### SAE  
  df$bscat_B_0_muller <- ifelse(!is.finite(df$bscat_B_0_muller),NA,df$bscat_B_0_muller)
  df$bscat_G_0_muller <- ifelse(!is.finite(df$bscat_G_0_muller),NA,df$bscat_G_0_muller)
  df$bscat_R_0_muller <- ifelse(!is.finite(df$bscat_R_0_muller),NA,df$bscat_R_0_muller)
  
  df$SAE <- apply(df[,c("bscat_B_0_muller","bscat_G_0_muller","bscat_R_0_muller")],1,
                           function(x) ae_log(x,lambda_nephe))
  
  
  return(df)
}

nephe_flagging <- function(df) {
  # Filtering/flags
    df$flag_neph <- ifelse(abs(df$BF_B)>1,2, df$flag_neph )
    df$flag_neph <- ifelse(abs(df$SAE)>3,4,df$flag_neph )
    
    #   #Detection limit
      df$flag_neph <- ifelse(df$bscat_B_0_muller<=-5,
                                   ifelse(df$bscat_G_0_muller<=-5|df$bscat_R_0_muller<=-5,16,4),
                                   df$flag_neph )
    #   df %>% 
    #     count(flag_neph==2) 
      
    return(df)
}



nephe_sd <- function(df,df_avg,avg_time){
  # Error calculation
  
  sigma_nephe <- 0.05 # measurement error nephe
  
  start_nephe <- floor_date(as.POSIXct(df$date[1],tz="UTC"),unit = "hour")
  
  df_avg_sd <- timeAverage(df,statistic = "sd",avg.time = avg_time,
                           start.date = start_nephe)
  colnames(df_avg_sd)[-1] <- paste0("sd_",colnames(df_avg_sd)[-1])
  
  df_avg_sd$flag_neph <- df_avg$flag_neph
  
  {## Error propagation 
    
    # Propagate errors for scat measurements: uncertainty + sd
    cols_scat <- grep("^bscat",colnames(df))
    
    df_avg_sd[,c(cols_scat)] <- sqrt(df_avg_sd[,c(cols_scat)]^2+(sigma_nephe*df_avg[,c(cols_scat)])^2)
    
    {### Intensive variables sd
      
      # BF
      df_avg_sd$sd_BF_B <- abs(df_avg$BF_B)*sqrt((df_avg_sd$sd_bscat_B_90/df_avg$bscat_B_90)^2+
                                                             (df_avg_sd$sd_bscat_B_0_muller/df_avg$bscat_B_0_muller)^2)
      df_avg_sd$sd_BF_G <- abs(df_avg$BF_G)*sqrt((df_avg_sd$sd_bscat_G_90/df_avg$bscat_G_90)^2+
                                                             (df_avg_sd$sd_bscat_G_0_muller/df_avg$bscat_G_0_muller)^2)
      df_avg_sd$sd_BF_R <- abs(df_avg$BF_R)*sqrt((df_avg_sd$sd_bscat_R_90/df_avg$bscat_R_90)^2+
                                                             (df_avg_sd$sd_bscat_R_0_muller/df_avg$bscat_R_0_muller)^2)
      # Asymmetry parameter
      df_avg_sd$sd_g_B <- sqrt(((sqrt(df_avg_sd$sd_bscat_B_90^2/df_avg$bscat_B_90^2+
                                             df_avg_sd$sd_bscat_B_0_muller^2/df_avg$bscat_B_0_muller))^3)^2+
                                      ((sqrt(df_avg_sd$sd_bscat_B_90^2/df_avg$bscat_B_90^2+
                                               df_avg_sd$sd_bscat_B_0_muller^2/df_avg$bscat_B_0_muller^2))^2)^2+
                                      (sqrt(df_avg_sd$sd_bscat_B_90^2/df_avg$bscat_B_90^2+
                                              df_avg_sd$sd_bscat_B_0_muller^2/df_avg$bscat_B_0_muller^2)^2))
      
      df_avg_sd$sd_g_G <- sqrt(((sqrt(df_avg_sd$sd_bscat_G_90^2/df_avg$bscat_G_90^2+
                                             df_avg_sd$sd_bscat_G_0_muller^2/df_avg$bscat_G_0_muller))^3)^2+
                                      ((sqrt(df_avg_sd$sd_bscat_G_90^2/df_avg$bscat_G_90^2+
                                               df_avg_sd$sd_bscat_G_0_muller^2/df_avg$bscat_G_0_muller^2))^2)^2+
                                      (sqrt(df_avg_sd$sd_bscat_G_90^2/df_avg$bscat_G_90^2+
                                              df_avg_sd$sd_bscat_G_0_muller^2/df_avg$bscat_G_0_muller^2)^2))
      
      df_avg_sd$sd_g_R <- sqrt(((sqrt(df_avg_sd$sd_bscat_R_90^2/df_avg$bscat_R_90^2+
                                             df_avg_sd$sd_bscat_R_0_muller^2/df_avg$bscat_R_0_muller))^3)^2+
                                      ((sqrt(df_avg_sd$sd_bscat_R_90^2/df_avg$bscat_R_90^2+
                                               df_avg_sd$sd_bscat_R_0_muller^2/df_avg$bscat_R_0_muller^2))^2)^2+
                                      (sqrt(df_avg_sd$sd_bscat_R_90^2/df_avg$bscat_R_90^2+
                                              df_avg_sd$sd_bscat_R_0_muller^2/df_avg$bscat_R_0_muller^2)^2))
      
      # SAE
      df_avg_sd$sd_SAE <- apply(df_avg[,c("bscat_B_0_muller", "bscat_G_0_muller","bscat_R_0_muller")],
                                     1,function(x) ajuste_log_SAE_deming_sd(x,x.std = 0,y.std = sigma_nephe,lambda = lambda_nephe))
      
      
    }
    
  }
  
  return(df_avg_sd)
  

}





