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

{# AE33 ----
  
  # sigma (m2/g)
  MAC <-c(18.47,14.54,13.14, 11.58, 10.35, 7.77, 7.19)
  
  BC_function<-function(dATN,atn1,dt,flow,k,sigma_air) {# calculates BC in ng/m3 
      xi<-0.01 # leakage is 1% for M8060 tape
      C_filt<-1.39 # multiple scattering parameter for M8060 tape
      S<-0.785e-4 # spot area (0.785 cm2)
    
    # dt [min]
      # atn1 - attenuation on Spot1 (used for compensation)
      # BC [ng/m3]
      # k - loading compensation parameter for each channel
      # sigma_air - for each channel
      #flow is reported in mlpm (1e+3 lpm)
    {
      (S*dATN/100)/((flow*1e-6/60)*(1-xi)*sigma_air*C_filt*(1-k*atn1)*dt)*1e9
    }
  }
  
  ae33_merge <- function(ae33_file_path){
    ## Get files
    #Obtain the file list
    file_list_ae33 <- list.files(path = ae33_file_path,
                                 pattern = "AE33_AE43",
                                 recursive = T,full.names = T)
    
    #Get the header from the first file
    df_ae33_header <- as.character(read.csv(file_list_ae33[1],
                                       header = F,skip = 4,nrows = 1,sep = ";")) %>% 
      trimws()
    
    
    df_ae33 <- NULL
    
    for (file in file_list_ae33){
      # if the merged df_ae33 doesn't exist, create it
      if (!exists("df_ae33")){
        df_ae33 <- read.csv(file, header=F, sep = "" , skip = 8, dec=".")
      } else {
        df_ae33_temp <- read.csv(file, header=F, sep = "" , skip = 8, dec=".")
        df_ae33 <- rbind(df_ae33, df_ae33_temp)
        rm(df_ae33_temp)
      }
    }
    
    colnames(df_ae33) <- df_ae33_header[c(1:67)]
    
    df_ae33$date <- as.POSIXct(strptime(paste(df_ae33$`Date(yyyy/MM/dd)`,df_ae33$`Time(hh:mm:ss)`),
                                   format = "%Y/%m/%d %H:%M:%S"),tz = "UTC")
    
    df_ae33 <- df_ae33 %>% 
      relocate(date) %>% 
      select(-`Date(yyyy/MM/dd)`,-`Time(hh:mm:ss)`)
    
    head(df_ae33)
    
    
    write.csv(df_ae33,paste0(out,"AE33_raw_all_20241218_20250225.csv"),row.names = F)
    
    return(df_ae33)
  }
  
  ae33_cams_renaming <- function(df){
    # Rename the data frame output from the CAMS logger into the style required for this code to work.
    
    df_rn <- df %>% 
              filter(numflag==0) %>% 
              transmute(date=DateTime_UTC,Timebase=60,
                        RefCh1=ref_1,Sen1Ch1=sens1_1,Sen2Ch1=sens2_1,RefCh2=ref_2,Sen1Ch2=sens1_2,Sen2Ch2=sens2_2,
                        RefCh3=ref_3,Sen1Ch3=sens1_3,Sen2Ch3=sens2_3,RefCh4=ref_4,Sen1Ch4=sens1_4,Sen2Ch4=sens2_4,
                        RefCh5=ref_5,Sen1Ch5=sens1_5,Sen2Ch5=sens2_5,RefCh6=ref_6,Sen1Ch6=sens1_6,Sen2Ch6=sens2_6,
                        RefCh7=ref_7,Sen1Ch7=sens1_7,Sen2Ch7=sens2_7,Flow1=flow1,Flow2=flow2,FlowC=flowC,
                        `Pressure(Pa)`=refpress,`Temperature(°C)`=reftemp,`BB(%)`=BB,
                        ContTemp=Tcntrl,SupplyTemp=Tsupply,Status=STinst,ContStatus=STcnt,DetectStatus=STdet,
                        LedStatus=STled,ValveStatus=STvalv,LedTemp=T_LED,
                        BC11=EBC1_1*1e3,BC12=EBC2_1*1e3,BC1=EBC_1*1e3,BC21=EBC1_2*1e3,BC22=EBC2_2*1e3,BC2=EBC_2*1e3,BC31=EBC1_3*1e3,BC32=EBC2_3*1e3,BC3=EBC_3*1e3,
                        BC41=EBC1_4*1e3,BC42=EBC2_4*1e3,BC4=EBC_4*1e3,BC51=EBC1_5*1e3,BC52=EBC2_5*1e3,BC5=EBC_5*1e3,BC61=EBC1_6*1e3,BC62=EBC2_6*1e3,BC6=EBC_6*1e3,
                        BC71=EBC1_7*1e3,BC72=EBC2_7*1e3,BC7=EBC_7*1e3,K1=k_1,K2=k_2,K3=k_3,K4=k_4,K5=k_5,K6=k_6,K7=k_7,
                        TapeAdvCount=tpcnt)
    
    df_rn$date <- as.POSIXct(df_rn$date,tz = "UTC")
    
    
    return(df_rn)
    
  }
  
  {# AE33 filtering and recalculation of BC ----
    
    ae33_filtering <- function(df) {
      ## Zero filtering
      df$dtape <- c(0,diff(df$TapeAdvCount))
      
      df$Status <- ifelse(df$dtape==1,2,df$Status)
      zero_cond <- (((df$Status %% 8192)%/%1024) == 0 & df$Status %% 4 == 0)
      
      #List of bc columns 
      bc_cols <- paste0("BC",channels)
      bc1_cols <- paste0("BC",channels,1)
      atn_cols <- paste0("ATN",channels,".1")
      
      df[bc_cols] <- lapply(df[bc_cols], function(x) ifelse(zero_cond,x,NA))
      df[bc1_cols] <- lapply(df[bc1_cols], function(x) ifelse(zero_cond,x,NA))
      
      
      # ATN - sensor 1
      # Compute and assign values using Map
      df[atn_cols] <- Map(function(sen, ref){
        -100 * log(df[[sen]] / df[[ref]])
      },
      sen = paste0("Sen1Ch", channels),
      ref = paste0("RefCh", channels))
      
      
      # Create ATN0 columns using status == 2, then apply na.locf
      atn0_cols <- paste0("ATN0.",channels,".1")
      df[atn0_cols] <- lapply(atn_cols,
                              function(col_name) {
                                vals <- ifelse(df$Status == 2 | df$dtape==1, df[[col_name]], NA)
                                na.locf(vals, na.rm = FALSE) 
                              })
      
      # Subtract ATN0 from ATN for each channel
      df[atn_cols] <- Map(function(atn, atn0) { df[[atn]] - df[[atn0]]},
                          atn = atn_cols, atn0 = atn0_cols)
      # ATN recalculated filtering
      df[atn_cols] <- lapply(df[atn_cols], function(x) ifelse(zero_cond,x,NA))
      
      
      df <- df %>% select(-dtape)
      return(df)
    }
    
    ae33_bc_recalc <- function(df){
      ## BC recalculation
      # calculating new dATN for each channel
      atn_cols <- paste0("ATN",channels,".1")
      datn_cols <- paste0("dATN",channels,".1")
      # Compute the diffs and pad with NA at the end
      df[datn_cols] <- lapply(atn_cols, function(x) {c(NA,ifelse(diff(df$date)==1,diff(df[[x]]),NA))})
      
      bc_r_cols <- paste0("BC",channels,".r")
      k_cols <- paste0("K",channels)
      
      df[bc_r_cols] <- Map(function(dATN_col, ATN_col, k_val, sigma_val) {
        BC_function(dATN = df[[dATN_col]],
                    atn1 = df[[ATN_col]],
                    dt = df$Timebase, flow = df$Flow1,
                    k = df[[k_val]],
                    sigma_air = sigma_val)
      },
      dATN_col = datn_cols,
      ATN_col = atn_cols,
      k_val = k_cols,
      sigma_val = MAC)
      
      return(df)
    }
    
    plot_fle <- function(df_k, channel, atn_limit, wavelength) {
      
      atn_col <- paste0("ATN", channel, ".1")
      bc_col <- paste0("BC", channel, ".r")
      bc_raw_col <- paste0("BC", channel)
      
      # Fit linear model
      fit <- lm(df_k[[bc_col]] / 1000 ~ df_k[[atn_col]], subset = df_k[[atn_col]] > 0 & df_k[[atn_col]] < atn_limit)
      cof <- coefficients(fit)
      
      # Bin data
      results <- binData(df_k, bin = atn_col, uncer = bc_col, interval = 1)
      ylim_up=max(results$mean*1e-3,na.rm = T)
      
      # Return the fle plot
      p <- ggplot(results) +
        geom_pointrange(aes(.data[[atn_col]], mean*1e-3, ymin = min*1e-3, ymax = max*1e-3, col = bc_col), size = 0.4) +
        geom_point(aes(.data[[atn_col]],.data[[bc_raw_col]]*1e-3, col = bc_raw_col), alpha = 0.4, size = 2) +
        geom_abline(intercept = cof[1], slope = cof[2]) +
        scale_x_continuous(breaks = seq(-10, 140, 20)) +
        ggtitle(site) +
        ylim(0, 1.25*ylim_up) +
        xlim(-10, 140) +
        scale_color_manual(values = c("red", "black")) +
        ylab(bquote(BC[.(wavelength)] ~ (mu * m^{-3}))) +
        xlab("ATN") +
        geom_vline(xintercept = atn_limit, color = "blue", size = 0.5) +
        annotate("text", x = atn_limit - 5, y = 12, label = "ATNmax", color = "blue") +
        theme(legend.position = c(0.2, 0.8),
              legend.background = element_blank(),
              legend.title = element_blank())
      

        # Return both plot and coefficients
        list(
          plot = p,
          coefficients = cof,
          channel = channel,
          wavelength = wavelength,
          atn_limit = atn_limit
        )
      
      
    }
    
    plot_fle_cor <- function(df_k, channel, atn_limit, wavelength) {
      
      atn_col <- paste0("ATN", channel, ".1")
      bc_col <- paste0("BC", channel, ".r")
      bc_raw_col <- paste0("BC", channel)
      
      # Bin data
      results <- binData(df_k, bin = atn_col, uncer = bc_col, interval = 1)
      ylim_up=max(results$mean*1e-3,na.rm = T)
      
      # Return the fle plot
      p <- ggplot(results) +
        geom_pointrange(aes(.data[[atn_col]], mean*1e-3, ymin = min*1e-3, ymax = max*1e-3, col = paste0(bc_col,"_cor")), size = 0.4) +
        geom_point(aes(.data[[atn_col]],.data[[bc_raw_col]]*1e-3, col = bc_raw_col), alpha = 0.4, size = 2) +
        scale_x_continuous(breaks = seq(-10, 140, 20)) +
        ggtitle(site) +
        ylim(0, 1.25*ylim_up) +
        xlim(-10, 140) +
        scale_color_manual(values = c("red", "black")) +
        ylab(bquote(BC[.(wavelength)] ~ (mu * m^{-3}))) +
        xlab("ATN") +
        geom_vline(xintercept = atn_limit, color = "blue", size = 0.5) +
        annotate("text", x = atn_limit - 5, y = 12, label = "ATNmax", color = "blue") +
        theme(legend.position = c(0.2, 0.8),
              legend.background = element_blank(),
              legend.title = element_blank())
      
      
        return(p)
      
      
    }
    
    
    ae33_fle_check <- function(df){
      ## FLE effect analysis
      # Function to generate a ggplot object (but not save it)
      
      # Settings of the wavelengths to go trough
      atn_limits   <- c(120, 90, 80, 70, 60, 45, 40)
      
      # Combine into a list of settings using Map (like mapply for lists)
      settings <- Map(function(channel, atn_limit, wavelength) {
        list(channel = channel, atn_limit = atn_limit, wavelength = wavelength)
      },
      channel=channels, atn_limit=atn_limits, wavelength=lambda_ae33)    
      
      # Create plot list and fits
      
      plot_results <- lapply(settings, function(s) {
        plot_fle(df_k = df, s$channel, s$atn_limit, s$wavelength)
      })
      
      # Access the plots
      plot_list <- lapply(plot_results, `[[`, "plot")
      
      fle_fig <- paste0(fig,"ae33_fle/")
      if (!dir.exists(fle_fig)) {dir.create(fle_fig)}
      
      pdf(file = paste0(fle_fig,"bc_vs_atn_ae33.pdf"),
          width = 16, height = 8)
      
      print(plot_grid(plotlist = plot_list,
                      ncol = 4,
                      # labels = bc_cols,
                      label_x = 0.75))
      dev.off()
      
      # Access the linear model coefficients
      coef_list <- lapply(plot_results, `[[`, "coefficients")
      coef_df <-  do.call(rbind, lapply(plot_results, function(res) {
        data.frame(
          channel = res$channel,
          wavelength = res$wavelength,
          intercept = res$coefficients[1],
          slope = res$coefficients[2]
        )
      }))
      
      return(list(
        df_ae33=df,
        coef_df=coef_df
      ))
      
    }
    
    ae33_fle_cor <- function(df,k_fit){
      
      atn_cols <- paste0("ATN",channels,".1")
      bc_r_cols <- paste0("BC",channels,".r")
      
      # bc_r_cols_v2 <- paste0("BC",channels,".r_v2") # In case we want to generate an additional variable instead of overwritting
      
      df[bc_r_cols] <- Map(function(BC_col,ATN_col,slope,int){
        df[[BC_col]]*1/(1+slope*df[[ATN_col]]/int)
      },
      BC_col=bc_r_cols,
      ATN_col=atn_cols,
      slope=coef_df$slope,
      int=coef_df$int)
      
      plot_list <- lapply(settings, function(s) {
        plot_fle_cor(df, s$channel, s$atn_limit, s$wavelength)
      })
      
      fle_fig <- paste0(fig,"ae33_fle/")
      if (!dir.exists(fle_fig)) {dir.create(fle_fig)}
      
      pdf(file = paste0(fle_fig,"bc_vs_atn_ae33_cor.pdf"),
          width = 16, height = 8)
      
      print(plot_grid(plotlist = plot_list,
                      ncol = 4,
                      # labels = bc_cols,
                      label_x = 0.75))
      dev.off()
      
      
      
      return(df)
    }
    
  }
  
  ae33_stp <- function(df,T0,p0){
      # Assuming Pressure is reported in Pa and Temperature in Celsius
      df_stp <- df
      for (i in c(38:58,88:108)) { # I convert BC, BC.jy and all the batn 
        df_stp[,i] <- df[,i]*p0/(df$Pressure*1e-2)*(df$`Temperature`+T0)/T0
      }
      
      return(df_stp)
  }
  
  ae33_batn <- function(df,C0){
    # batn calc
    
    MAC <-c(18.47,14.54,13.14, 11.58, 10.35, 7.77, 7.19)
    
    #Calculated by the AE33
    df$batn_370 <- df$BC1/1000*MAC[1]*C0
    df$batn_470 <- df$BC2/1000*MAC[2]*C0
    df$batn_520 <- df$BC3/1000*MAC[3]*C0
    df$batn_590 <- df$BC4/1000*MAC[4]*C0
    df$batn_660 <- df$BC5/1000*MAC[5]*C0
    df$batn_880 <- df$BC6/1000*MAC[6]*C0
    df$batn_950 <- df$BC7/1000*MAC[7]*C0
    
    # Recalculated BC
    df$batn_370.r <- df$BC1.r/1000*MAC[1]*C0
    df$batn_470.r <- df$BC2.r/1000*MAC[2]*C0
    df$batn_520.r <- df$BC3.r/1000*MAC[3]*C0
    df$batn_590.r <- df$BC4.r/1000*MAC[4]*C0
    df$batn_660.r <- df$BC5.r/1000*MAC[5]*C0
    df$batn_880.r <- df$BC6.r/1000*MAC[6]*C0
    df$batn_950.r <- df$BC7.r/1000*MAC[7]*C0
    
    return(df)
    
  }
  
  fp_babs_cor <- function(df,C_ref,ref){
    #Calculated by the AE33
    
    col_atn <- grep("^batn",colnames(df))
    col_abs <- paste0(gsub("batn","babs",colnames(df[,col_atn])),"_",ref)
    
    df[,col_abs] <- df[,col_atn]/C_ref
    
    return(df[,col_abs])
  }
  
  ae33_avg_flags <- function(df,avg_time){

    start_ae33 <- floor_date(as.POSIXct(df$date[1],tz="UTC"),unit = "hour")
    
    df_avg <- timeAverage(df[,c(1,40,43,46,49,52,55,58,88:length(df))],avg.time = avg_time,data.thresh = 60,
                          start.date = start_ae33)
    df_avg_median <- timeAverage(df[,c(1,40,43,46,49,52,55,58,88:length(df))],avg.time = avg_time,data.thresh = 60,
                                 statistic = "median",start.date = start_ae33)
    
    {## filtering/flags
      
      df_avg$flag_ae33 <- ifelse((df_avg$batn_370.r-df_avg_median$batn_370.r)/df_avg$batn_370.r>0.2,4,1)
      df_avg$flag_ae33 <- ifelse((df_avg$batn_950.r-df_avg_median$batn_950.r)/df_avg$batn_950.r>0.2,4,df_avg$flag_ae33)
      
    }
    
    return(df_avg)
    
  }
  
  ae33_aae <- function(df,wvs){
    
    df$AAE <- apply(df[,c("batn_370","batn_470","batn_520","batn_590","batn_660","batn_880","batn_950")], 
                    1, function(x) ae_log(x, wvs))
    df$AAE.r2 <- apply(df[,c("batn_370","batn_470","batn_520","batn_590","batn_660","batn_880","batn_950")],
                       1, function(x) ae_log_r2(x, wvs))
    
    df$AAE.r <- apply(df[,c("batn_370.r","batn_470.r","batn_520.r","batn_590.r","batn_660.r","batn_880.r","batn_950.r")],
                      1, function(x) ae_log(x, wvs))
    df$AAE.r.r2 <- apply(df[,c("batn_370.r","batn_470.r","batn_520.r","batn_590.r","batn_660.r","batn_880.r","batn_950.r")],
                         1, function(x) ae_log_r2(x, wvs))
    
    df$AAE_5l.r <-apply(df[,c("batn_370.r","batn_470.r","batn_520.r", "batn_590.r","batn_660.r")],
                        1, function(x) ae_log(x, wvs[1:5]))
    df$AAE_5l.r.r2 <- apply(df[,c("batn_370.r","batn_470.r","batn_520.r","batn_590.r","batn_660.r")],
                            1, function(x) ae_log_r2(x, wvs[1:5]))
    
    return(df)
  }
  
  ae33_sd <- function(df,df_avg,avg_time){
    # Error propagation
    
    sigma_ae33 <- 0.30
    start_ae33 <- floor_date(as.POSIXct(df$date[1],tz="UTC"),unit = "hour")
    
    df_avg_sd <- timeAverage(df[,c(1,40,43,46,49,52,55,58,88:length(df))],
                                      statistic = "sd",avg.time = avg_time,data.thresh = 60,
                                      start.date = start_ae33)
    
    colnames(df_avg_sd)[-1] <- paste0("sd_",  colnames(df_avg_sd)[-1])
    
    
    df_avg_sd$flag_ae33 <- df_avg$flag_ae33
    
    # sd + measurement error propagation
    df_avg_sd[2:28] <- sqrt(df_avg_sd[2:28]^2+(sigma_ae33*df_avg[2:28])^2)
    
    
    
    # AAE
    df_avg_sd$sd_AAE_ae33<- apply(df_avg[,c("batn_370.r","batn_470.r","batn_520.r","batn_590.r","batn_660.r","batn_880.r","batn_950.r")],
                                              1,function(x) ae_log_r2_sd(x,x.std = 0,y.std = sigma_ae33,wvs = lambda_ae33))
    
    return(df_avg_sd)
    
  }
  
}


{# MAAP ----
  
  maap_prep <- function(df){
    df$date <- as.POSIXct(df$date,tz = "UTC")
    
    mac_maap <- 6.6
    
    df$babs_637 <- if(maap_wv_fix){
                      df$eBC_637*mac_maap}
                    else df$eBC_637*mac_maap*1.05
    
    return(df)
  } 
  
  maap_avg_flags <- function(df,avg_time){
    
    start_mp <- floor_date(as.POSIXct(df$date[1],tz="UTC"),unit = "hour")
    
    df_avg <- timeAverage(df,avg.time = avg_time,data.thresh = 60,
                          start.date = start_mp)
    df_avg_median <- timeAverage(df,avg.time = avg_time,data.thresh = 60,
                                 statistic = "median",start.date = start_mp)
    
    
    df_avg$flag_maap <- ifelse((df_avg$babs_637-df_avg_median$babs_637)/df_avg$babs_637>0.2,4,1)

    
    return(df_avg)
  }
  
  maap_sd <- function(df,df_avg,avg_time){
    # Error propagation
    
    sigma_maap <- 0.12
    start_mp <- floor_date(as.POSIXct(df$date[1],tz="UTC"),unit = "hour")
    
    col_bc <- grep("BC",colnames(df))
    col_abs <- grep("abs",colnames(df))
    
    df_avg_sd <- timeAverage(df[,c(1,col_bc,col_abs)],statistic = "sd",avg.time = avg_time,data.thresh = 60,
                             start.date = start_mp)
    
    colnames(df_avg_sd)[-1] <- paste0("sd_",  colnames(df_avg_sd)[-1])
    
    
    df_avg_sd$flag_maap <- df_avg$flag_maap
    
    # sd + measurement error propagation
    df_avg_sd$sd_eBC_637 <- sqrt(df_avg_sd$sd_eBC_637^2+(sigma_maap*df_avg$eBC_637)^2)
    df_avg_sd$sd_babs_637 <- sqrt(df_avg_sd$sd_babs_637^2+(sigma_maap*df_avg$babs_637)^2)
    
    
    return(df_avg_sd)
    
  }
  
  
}

c_ref<-function(x,a,b){
  I(a+a*b*(x/(1-x)))
}

ms_correction <- function(atn,scat,ms){
  
  atn-ms*scat
  
}

abs_ms_correction <- function(atn,scat,c_f,ms){
  m=ms/c_f
  atn/c_f-m*scat
  
}

