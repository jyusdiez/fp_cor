## This code is made to perform: 
## - AE33 data filtering and correction
## - Analysis on the AE33 x-ssa if possible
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
  lapply(cran_pkgs, library, character.only = TRUE) %>% 
    invisible()
  
}

{# Extrapolation/interpolation
  extrapolate <- function(abs1,abs2,l1,l2,l3){
    
    ae <- -log(abs1/abs2)/log(l1/l2)
    abs3 <- abs2*(l3/l2)^(-ae)
    return(abs3)
  }
  
  
  linear_interpolate <- function(abs1,abs2,l1,l2,l3){
    m=(abs1-abs2)/(l1-l2)
    abs3 <- m*(l3-l1)+abs1
    return(abs3)
  }
}

scientific_10 <- function(x) {
  z <- parse(text=gsub("e", "%.%10^", scales::scientific_format()(x)))
  parse(text= gsub("[+]","",z))
}

{ # Angstrom exponents ----
  
  ae_log<-function(x,wvs){
    s_t<-data.frame(log(wvs),x)
    l <- length(wvs)
    n<-0
    for (h in 1:l) {
      ifelse((x[h]<=0.0)||(is.na(x[h])),n<-n+1,n<-n)
    }
    #print(n)
    if (n==0) {
      ajuste<-lm(unlist(log(x))~log(wvs),datos_ice = s_t)
      -ajuste$coefficients[[2]]
    }else{
      NA
    }
  }
  
  ae_log_r2<-function(x,wvs){
    s_t<-data.frame(log(wvs),x)
    l <- length(wvs)
    n<-0
    for (h in 1:l) {
      ifelse((x[h]<=0.0)||(is.na(x[h])),n<-n+1,n<-n)
    }
    if (n==0) {
      ajuste<-lm(unlist(log(x))~log(wvs),datos_ice = s_t)
      summary(ajuste)$r.squared
    }else{
      NA
    }
  }
  
  ae_log_r2_sd<-function(x,x.std,y.std,wvs){

    s_t<-data.frame(log(wvs),x)
    n<-0
    l <- length(wvs)
    # apply(b_atn[1:dim_AE33,])
    for (h in 1:l) {
      ifelse((x[h]<=0.0)||(is.na(x[h])),n<-n+1,n<-n)
    }
    # print(n)
    if (n==0) {
      ajuste<-deming::deming(unlist(log(x))~log(wvs),data = s_t,conf = 0.95,stdpat =c(1,x.std,1,y.std))
      ajuste
      abs(ajuste$ci[2]-ajuste$coefficient[2])/2
    }else{
      NA
    }
  }
  
}


{# Means/medians etc ----
  
  f_mean     <- function(x){mean(x,na.rm=T)}  # mean with na.rm incorporated
  f_var      <- function(x){var(x,na.rm = T)} # var with na.rm incorporated
  f_sd      <- function(x){sd(x,na.rm = T)} # var with na.rm incorporated
  f_cov      <- function(x,y){cov(x,y,use = "complete.obs")} # var with na.rm incorporated
  
  f_var_div  <- function(x,y){
    A <- 2*mapply(f_cov,x,y)/sapply(x,f_mean)/sapply(y,f_mean)
    (sapply(x,f_mean)/sapply(y,f_mean))*2*((sapply(x,f_sd)/sapply(x,f_mean))^2+(sapply(y,f_sd)/sapply(y,f_mean))^2-A)
  } # var with na.rm incorporated
  
  f_sd_div_0  <- function(x,sd.x,y,sd.y){
    A <- 2*f_cov(x,y)/x/y
    abs(x/y)*sqrt((sd.x/x)^2+(sd.y/y)^2-A)
  } # var with na.rm incorporated
  
  f_sd_div_0.2  <- function(x,sd.x,y,sd.y){
    A <- 2*f_cov(x,y)/x/y
    abs(x/y)*sqrt((sd.x/x)^2+(sd.y/y)^2)
  } # var with na.rm incorporated
  
  
  
  f_sd_div  <- function(x,y){
    A <- 2*mapply(f_cov,x,y)/sapply(x,f_mean)/sapply(y,f_mean)
    abs(sapply(x,f_mean)/sapply(y,f_mean))*sqrt((sapply(x,f_sd)/sapply(x,f_mean))^2+(sapply(y,f_sd)/sapply(y,f_mean))^2-A)
  } # var with na.rm incorporated
  
  f_sd_div_2  <- function(x,y){
    abs(sapply(x,f_mean)/sapply(y,f_mean))*sqrt((sapply(x,f_sd)/sapply(x,f_mean))^2+(sapply(y,f_sd)/sapply(y,f_mean))^2)
  } # var with na.rm incorporated
  
}

mac_integrated <- function(t,babs,weight,flow)  {
  
  # t=df_k$date
  # babs = df_k$babs_450
  df_kk <- tibble(t=as.numeric(t)-as.numeric(t)[1],
                  y=babs) %>% 
    na.omit()
  # 
  # df_kk <- tibble(t=as.numeric(df_k$date)-as.numeric(df_k$date)[1],y=df_k$babs_450) %>%
  #           na.omit()
  
  dt <- df_kk$t[length(df_kk$t)]-df_kk$t[1]
  
  
  fit_abs <-tidy(nls(y~SSasymp(t,yf,y0,log_alpha),data=df_kk))
  
  tt <- seq(min(df_kk$t),max(df_kk$t),1)
  abs_sim <- fit_abs$estimate[1]+(fit_abs$estimate[2]-fit_abs$estimate[1])*exp(-exp(fit_abs$estimate[3])*tt)
  
  babs_integ <- AUC(tt,abs_sim)/dt #To obtain the total absorption we integrate over the absorption temporal evolution
  
  qplot(tt,abs_sim)
  
  flow2 <- flow*1e-3/60
  mass_conc <- weight/(flow2*dt)
  
  mac <- babs_integ/mass_conc
  
  return(mac)
  
}
