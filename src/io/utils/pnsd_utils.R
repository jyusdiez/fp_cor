## This code aims to provide useful functions for the pnsd analysis: 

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

{# Momentum functions of the psd----
  ## Define 0th, 1st, 2nd, 3rd Moment of the size distribution functions
  M_0 <- function(x){
    sum(x,na.rm = T)
  }
  M_1 <- function(x,y){
    sum(x*y,na.rm = T)
  }
  M_2 <- function(x,y){
    sum(x*(y^2),na.rm = T)
  }
  M_3 <- function(x,y){
    sum(x*(y^3),na.rm = T)
  }
  
  # Identical functions but for SMPS + APS 
  # with distinction of whether the conversion for the APS is made for dust-like or "typical" ambient particles
  
  M_3_v2 <- function(x,y){
    x_v2 <- as.double(x[c(1:(length(x)-1))])
    y_v2 <- array(unlist(ifelse(x[length(x)]!="dust",y[,1],y[,2])))
    # print(x_v2*y_v2^3)
    sum(x_v2*(y_v2^3),na.rm = T)
  }
  M_2_v2 <- function(x,y){
    x_v2 <- as.double(x[c(1:(length(x)-1))])
    y_v2 <- array(unlist(ifelse(x[length(x)]!="dust",y[,1],y[,2])))
    sum(x_v2*(y_v2^2),na.rm = T)
  }
  
  # d_geo <- function(n_bin_tot,bin_size){
  #   
  #   N_tot=n_bin_tot[length(n_bin_tot)]
  #   n_bin=n_bin_tot[1:(length(n_bin_tot)-1)]
  #   
  #   (bin_size^n_bin)^(1/N_tot) # depreciated because creates Inf value error
  # }
  
  d_geo <- function(n_bin_tot,bin_size){
    
    N_tot=as.numeric(n_bin_tot[length(n_bin_tot)])
    n_bin=n_bin_tot[1:(length(n_bin_tot)-1)]
    
    exp(sum(log(bin_size)*n_bin)/N_tot)
  }
  
}


smps_merge <- function(smps_file_path_N,smps_file_path_V){
  # Merge files 
  
  {## By Number
    # Use the n64 since it covers the whole campaign
    file_list_smps_N <- list.files(path = smps_file_path_N,
                                   pattern = "*.txt",
                                   recursive = T,full.names = T)
    
    #Get the header from the first file
    
    df_header <- scan(file_list_smps_N[1],what="",sep = "\t",skip = 52,n=286)
    
    
    for (file in file_list_smps_N){
      # if the merged df doesn't exist, create it
      if (!exists("df_smps_N")){
        df_smps_N <- read.table(file, header=F, sep = "\t" , skip = 53, dec=".")
      } else {
        df_temp <- read.table(file, header=F, sep = "\t" , skip = 53, dec=".")
        df_smps_N <- rbind(df_smps_N, df_temp)
        rm(df_temp)
      }
    }
    
    colnames(df_smps_N) <- df_header
    colnames(df_smps_N)[2] <- "date"
    
    cols_conc <- which(!is.na(as.numeric(colnames(df_smps_N))))
    # bins_smps <- as.numeric(colnames(df_smps_N)[cols_conc])
    colnames(df_smps_N)[cols_conc] <- paste0("dN_",colnames(df_smps_N)[cols_conc])
    
    df_smps_N <- df_smps_N[1:cols_conc[length(cols_conc)]]
    
    df_smps_N <- df_smps_N %>% 
                  dplyr::rename(Dp_smps_n=`Geo. Mean (nm)`)
    
    
    df_smps_N$date <- as.POSIXct(strptime(df_smps_N$date,format = "%d/%m/%Y %H:%M:%S"),tz = "UTC")
    
    write.csv(df_smps_N,paste0(out,"smps_dN_lev0",site,".csv"),row.names = F)
    
  }
  
  {## By Volume
    # Use the v128 since it covers the whole campaign
    file_list_smps_V <- list.files(path = smps_file_path_V,
                                   pattern = "*.txt",
                                   recursive = T,full.names = T)
    
    for (file in file_list_smps_V){
      # if the merged df doesn't exist, create it
      if (!exists("df_smps_V")){
        df_smps_V <- read.table(file_list_smps_V[1], header=T, sep = "\t" , skip = 52, dec=".")
      } else {
        df_temp <- read.table(file, header=T, sep = "\t" , skip = 52, dec=".")
        df_smps_V <- rbind(df_smps_V, df_temp)
        rm(df_temp)
      }
    }
    
    # colnames(df_smps_V) <- df_header
    colnames(df_smps_V)[2] <- "date"
    colnames(df_smps_V) <- gsub("X","",colnames(df_smps_V))
    cols_conc <- which(!is.na(as.numeric(colnames(df_smps_V))))
    # bins_smps <- as.numeric(colnames(df_smps_V)[cols_conc])
    colnames(df_smps_V)[cols_conc] <- paste0("dV_",colnames(df_smps_V)[cols_conc])
    
    df_smps_V <- df_smps_V[1:cols_conc[length(cols_conc)]]
    
    df_smps_V <- df_smps_V %>% 
                  dplyr::rename(Dp_smps_v=Geo..Mean..nm.)
    
    
    df_smps_V$date <- as.POSIXct(strptime(df_smps_V$date,format = "%d/%m/%Y %H:%M:%S"),tz = "UTC")
    
    write.csv(df_smps_V,paste0(out,"smps_dV_lev0",site,".csv"),row.names = F)
  }
  
  df_smps <- merge(df_smps_N,df_smps_V,by="date")
  
  return(df_smps)
  
}


smps_preproc <- function(df){
  # Homogenize data frame to process it
  
  if (any(colnames(df)=="Date_Time")) {
    p <- which(colnames(df)=="Date_Time")
    colnames(df)[p] <- "date"
  } else colnames(df)[1] <- "date"
  
  colnames(df) <- gsub("X","",colnames(df))
  cols_conc <- which(!is.na(as.numeric(colnames(df))))
  # bins_smps <- as.numeric(colnames(df)[cols_conc])
  colnames(df)[cols_conc] <- paste0("dN_",colnames(df)[cols_conc])
  
  # df$date <- as.POSIXct(strptime(df$date,format = "%d/%m/%Y %H:%M"),tz = "UTC")
  df$date <- as.POSIXct(strptime(df$date,format = "%Y-%m-%d %H:%M:%S"),tz = "UTC")
  
  return(df)
  
}

moments_smps <- function(df){
    
  rho_p_b <- 1.4 # Aerosol density for urban background
  # Obtain the total number concentration and effective radius 
  cols_dn <- grep("^dN_",colnames(df))
  cols_dv <- grep("^dV_",colnames(df))
  # col_dni <- cols_dn[1]
  # col_dne <- cols_dn[length(cols_dn)]
  bin_size_smps <- as.numeric(gsub("dN_","",colnames(df[cols_dn])))
  
  # Reconvert from the dlogdp for the total N and the PM
  df[,cols_dn] <- df[,cols_dn]/length(cols_dn)
  df[,cols_dv] <- df[,cols_dv]/length(cols_dv)
  
  df$N_smps <- apply(df[,cols_dn],1,function(x) M_0(x))
  
  cols_dn_2=c(cols_dn,length(df))
  df$V_smps <- apply(df[,cols_dv],1,function(x) M_0(x))
  
  cols_dv_2=c(cols_dv,length(df))
  
  df$D_eff <- apply(df[,cols_dn],1,function(x) M_3(x,bin_size_smps)/M_2(x,bin_size_smps))
  df$D_geo <- apply(df[,cols_dn_2],1,function(x) d_geo(x,bin_size_smps))
  df$D_geo_v <- if(!is_empty(cols_dv)){
                  apply(df[,cols_dv_2],1,function(x) d_geo(x,bin_size_smps))
                  }else {NA}
    
  df$PM1_smps <- 1e-9*apply(df[cols_dn],1,
                           function(x) (rho_p_b)*pi/6*M_3(x,bin_size_smps))
  
  if (!is.null(df$Dp_smps_v)) {
    df_moments <- df[,c("date","D_eff","D_geo","D_geo_v","N_smps","Dp_smps_v","Dp_smps_n","PM1_smps")]
  }else { df_moments <- df[,c("date","D_eff","D_geo","N_smps","PM1_smps")]}

  return(df_moments)
}



opc_preproc <- function(df_n,df_m){
  # Homogenize data frame to process it

  {## Merge number and mass files
    if (is.null(df_n$date) & !is.null(df_n$start_date)) {
      df_n <- df_n %>% dplyr::rename(date=start_date)
    }
    n <- which(colnames(df_n)=="date")
    if (n!=1) {
      df_n <- df_n[,c(n,1:(n-1),(n+1):length(df_n))]
    }
    
    df_n$date <- as.POSIXct(strptime(df_n$date,format = "%d/%m/%Y %H:%M"),tz = "UTC")
    
    if (is.null(df_m$date) & !is.null(df_m$start_date)) {
      df_m <- df_m %>% dplyr::rename(date=start_date)
    }
    n <- which(colnames(df_m)=="date")
    if (n!=1) {
      df_m <- df_m[,c(n,1:(n-1),(n+1):length(df_m))]
    }
    
    df_m$date <- as.POSIXct(strptime(df_m$date,format = "%d/%m/%Y %H:%M"),tz = "UTC")
    
    df <- merge(df_n,df_m[,c("date","PM1","PM2.5","PM10")],by="date")
  }
  
  colnames(df) <- gsub("X","",colnames(df))
  cols_conc <- which(!is.na(as.numeric(colnames(df))))
  bins_opc <- round(1e3*as.numeric(colnames(df[,cols_conc])),2) # convert bin names to nm
  # bins_smps <- as.numeric(colnames(df)[cols_conc])
  colnames(df)[cols_conc] <- paste0("dN_",bins_opc)
  
  
  return(df)
  
}

aps_preproc <- function(df){
  # Homogenize data frame to process it
  if (!is.null(df$Date)) {
    df <- df %>% dplyr::rename(date=Date)
  }
  
  df$date <- as.POSIXct(strptime(paste(df$date,df$Start.Time,sep = " "),format ="%d-%m-%y %H:%M:%S",tz = "UTC"))
  
  if (!is.null(df$Status.Flags)) {
    df <- df %>% filter(Status.Flags=="0000 0000 0000 0000")
  }
  
  df <- df %>% dplyr::rename(Dp_aps = Geo..Mean.µm.) 
  
  colnames(df) <- gsub("X","",colnames(df))
  cols_conc <- which(!is.na(as.numeric(colnames(df))))
  bins_aps <- round(1e3*as.numeric(colnames(df[,cols_conc])),2) # convert bin names to nm
  colnames(df)[cols_conc] <- paste0("dN_",bins_aps)
  
  return(df)
  
}

# moments_smps_opc <- function(df){
#   
#   
#   
#   
#   return(df)
# }

moments_smps_aps <- function(df_smps,df_aps){
  
  # Merge both instruments dataset
  df_m <- merge(df_smps,df_aps,by = "date",all.x = T)
  cols_dn_smps_aps <- grep("^dN_",colnames(df_m))
  
  # Get columns where the dN/dlogDp are located
  cols_dn_smps <- grep("^dN_",colnames(df_smps))
  cols_dn_aps <- grep("^dN_",colnames(df_aps))
  
  df_smps[,cols_dn_smps] <- df_smps[,cols_dn_smps]/length(cols_dn_smps)
  df_aps[,cols_dn_aps] <- df_aps[,cols_dn_aps]/length(cols_dn_aps)
  
  #Obtain bin sizes for both instruments
  bin_size_smps <- as.numeric(gsub("dN_","",colnames(df_smps[cols_dn_smps])))
  bin_size_aps <- as.numeric(gsub("dN_","",colnames(df_aps[cols_dn_aps])))
  
  # Correction from aerodynamic to mobility diameter -> to merge it with 
  rho_0 <- 1 # Air density
  rho_p_b <- 1.4 # Aerosol density for urban background
  bin_size_aps_c <- bin_size_aps*sqrt(rho_0/rho_p_b) 
  
  # Merge corrected bins for the smps and the aps
  bin_size_smps_aps <- c(bin_size_smps,bin_size_aps_c)
  
  # col_sa_dni <- which(names(df_m)=="N_10.9")
  # col_sa_dne <- which(names(df_m)=="N_19.81")
  
  bin_size_aps_v2 <- ifelse(bin_size_aps_c>(bin_size_smps[length(bin_size_smps)]), bin_size_aps_c,NA)
  bin_size_smps_aps_v2_b <- c(bin_size_smps,bin_size_aps_v2)
  cols_dn_smps_aps_v2 <- cols_dn_smps_aps[!is.na(bin_size_smps_aps_v2_b)]
  bin_size_smps_aps_v2_b_f <- bin_size_smps_aps_v2_b[!is.na(bin_size_smps_aps_v2_b)]
  
  col_nucleation <- if (round(bin_size_smps_aps_v2_b[1])>25) {NA}else{which(bin_size_smps_aps_v2_b<=25) }
  col_aitken <- which(bin_size_smps_aps_v2_b>25&bin_size_smps_aps_v2_b<=1e2)
  col_accumulation<- which(bin_size_smps_aps_v2_b>1e2&bin_size_smps_aps_v2_b<=1e3)
  
  cols_pm1    <-  which(1e-3*bin_size_smps_aps_v2_b<1*(1/sqrt(rho_0/rho_p_b)))
  cols_pm2.5  <-  which(1e-3*bin_size_smps_aps_v2_b<2.5*(1/sqrt(rho_0/rho_p_b)))
  cols_pm10   <-  which(1e-3*bin_size_smps_aps_v2_b<10*(1/sqrt(rho_0/rho_p_b)))
  
  
  df_m$N_total <- apply(df_m[cols_dn_smps_aps_v2],1,function(x) M_0(x))
  df_m$N_nucleation <- apply(df_m[cols_dn_smps_aps_v2[col_nucleation]],1,function(x) M_0(x))
  df_m$N_aitken <- apply(df_m[cols_dn_smps_aps_v2[col_aitken]],1,function(x) M_0(x))
  df_m$N_accumulation <- apply(df_m[cols_dn_smps_aps[col_accumulation]],1,function(x) M_0(x))
  
  df_m$D_eff <- apply(df_m[cols_dn_smps_aps_v2],
                             1,function(x) M_3(x,bin_size_smps_aps_v2_b_f)/M_2(x,bin_size_smps_aps_v2_b_f))
  
  df_m$R_eff <- df_m$D_eff/2
  
  df_m$PM_1_int   <- 1e-9*apply(df_m[cols_dn_smps_aps[cols_pm1]],1,
                                  function(x) (rho_p_b)*pi/6*M_3(x,bin_size_smps_aps_v2_b_f[cols_pm1]))
  df_m$PM_2.5_int <- 1e-9*apply(df_m[cols_dn_smps_aps[cols_pm2.5]],1,
                                  function(x) (rho_p_b)*pi/6*M_3(x,bin_size_smps_aps_v2_b_f[cols_pm2.5]))
  df_m$PM_10_int  <- 1e-9*apply(df_m[cols_dn_smps_aps[cols_pm10]],1,
                                  function(x) (rho_p_b)*pi/6*M_3(x,bin_size_smps_aps_v2_b_f[cols_pm10]))
  
  # print(summary(df_m$D_eff))
  # Deff_mean <- mean(hyyt_smps_aps$D_eff,na.rm = T)
  
  # df_m[cols_dn_smps_aps_v2] %>% 
  #  summarise_all(mean,na.rm=T) %>%
  #  melt() %>% 
  #  mutate(variable=1e-3*bin_size_smps_aps_v2_b_f) %>% 
  #  ggplot()+
  #  geom_point(aes(x=variable,y=value),size=1)+
  #  geom_vline(xintercept = Deff_mean,col="red",linetype=2 )+
  #  annotate("text",x = 0.4,y=1e2,label = "D_eff")+
  #  # ggtitle(paste(sample,i,sep="; measurement #: "))+
  #  labs(x="D_p (um)",y="dN/dlogDp")+
  #  scale_x_log10()+
  #  scale_y_log10()+
  #  annotation_logticks(sides = "bl")+
  #  coord_cartesian(xlim = c(1e-3,2e1))+
  #  theme_bw(base_size = 8)+
  #  theme()+
  #  NULL
  
  return(df)
}






pnsd_avg <- function(df,avg_time){
  
  
  
  start_pnsd <- floor_date(as.POSIXct(df$date[1],tz="UTC"),unit = "hour")
  
  df_avg <- timeAverage(df,avg.time = avg_time,
                        start.date = start_pnsd)
  
  
  return(df_avg)
  
}

pnsd_sd <- function(df,avg_time){
  
  start_pnsd <- floor_date(as.POSIXct(df$date[1],tz="UTC"),unit = "hour")
  
  df_avg_sd <- timeAverage(df,
                        statistic = "sd",avg.time = avg_time,
                        start.date = start_pnsd)
  
  colnames(df_avg_sd)[2:length(df_avg_sd)] <- paste0('sd_',colnames(df_avg_sd)[2:length(df_avg_sd)])
  
  
  return(df_avg_sd)
  
}

