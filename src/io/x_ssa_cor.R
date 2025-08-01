## This code aims provides function to correct and analyze the x-ssa of FPs: 

## Author:          Jesus Yus Diez
# Organization:     UNG-CRA / Haze Instruments doo
# Date of creation: 2025.07.03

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
  
  source("./utils/funs.R")
  source("../config.R")
  
}

# set system time to UTC
Sys.setenv(TZ ="GMT")


{# Define instrument specific wavelengths and its instrumental MACs ----
  
  lambda_ae33 <- c(370,470,520,590,660,880,950)
  MAC_ae33    <- c(18.47,14.54,13.14, 11.58, 10.35, 7.77, 7.19)
  channels    <- 1:length(lambda_ae33)
  
  
  if(fp_model=="ae33"){
    l_fp <- lambda_ae33
  }else if(fp_model=="clap"){
    l_fp <- c(450,525,635)
  }else if (fp_model=="maap") l_fp <- 637
  
  if(pti_model=="ptaam-2l"){
    l_pti <- c(450,808)
  }else if(pti_model=="ptaam-3l"){
    l_pti <- c(450,520,785)
  }
  
  if(nephe_model=="tsi"){
    l_nph<- c(450,550,700)
  } else{     
    l_nph <- c(450,525,635)
    }
}

c_ref<-function(x,a,b){
  I(a+a*b*(x/(1-x)))
}

atn_ms_correction <- function(atn,scat,ms){
  
  atn-ms*scat
  
}

abs_m_correction <- function(abs,scat,C,ms){
  # C_old <- 1.57
  # C_new <- 1.39
  
  m=ms/C
  abs-m*scat
  
}

x_ssa_eval_cor_pti_2 <- function(df_ae33,df_neph,df_pti2){
  
}


scat_refl <- function(df,lambda){
  
  # Check whether there is already a scattering measurement at the abs. ref wv
  if(any(l_nph==lambda)){ # If there is, get it
      if(lambda==l_nph[1]){df$bscat_B_0_muller}
      else if(lambda==l_nph[2]){df$bscat_G_0_muller}
      else{df$bscat_R_0_muller}
  }else{ # If there is not,extrapolate from the adjacent ones
      l0 <- last(which(l_nph<lambda))
      l0 <- ifelse(is.logical(l0),1,l0)
      l0 <- ifelse(is.na(l0),1,l0) # If wv to be extrapolated is lower than the first wavelength provided by the instrument
      
      if(l0==1|all(l_nph>lambda)){
        extrapolate(df$bscat_B_0_muller,
                    df$bscat_G_0_muller,
                    l1 = l_nph[1],l2 = l_nph[2],
                    l3 = lambda)
      }else{
        extrapolate(df$bscat_G_0_muller,
                    df$bscat_R_0_muller,
                    l1 = l_nph[2],l2 = l_nph[3],
                    l3 = lambda)
      }
  }
}

sd_scat_refl <- function(df,lambda){
  
  # Check whether there is already a scattering measurement at the abs. ref wv
  if(any(l_nph==lambda)){ # If there is, get it
    if(lambda==l_nph[1]){df$sd_bscat_B_0_muller}
    else if(lambda==l_nph[2]){df$sd_bscat_G_0_muller}
    else{df$sd_bscat_R_0_muller}
  }else{ # If there is not,extrapolate from the adjacent ones
    l0 <- last(which(l_nph<lambda))
    l0 <- ifelse(is.logical(l0),1,l0)
    l0 <- ifelse(is.na(l0),1,l0) # If wv to be extrapolated is lower than the first wavelength provided by the instrument
    
    if(l0==1|all(l_nph>lambda)){
      sqrt((df$sd_bscat_G_0_muller/df$sd_bscat_G_0_muller)^2+
             (log(l_nph[1]/l_nph[2])*df$sd_SAE)^2)
    }else{
      sqrt((df$sd_bscat_R_0_muller/df$bscat_R_0_muller)^2+
             (log(l_nph[2]/l_nph[3])*df$sd_SAE)^2)
    }
  }
}


atn_fp_refl <- function(df,lambda){
  atn_ref <- paste0("batn_",lambda,".r")
  
  # Check whether batn_lambda exists
  if(any(colnames(df)==atn_ref)){ # If exists
    df[,atn_ref]
    
  }else{ # If not,extrapolate from the adjacent ones
    l0 <- last(which(l_fp<lambda))
    l0 <- ifelse(is.logical(l0),1,l0)
    l0 <- ifelse(is.na(l0),1,l0) # If wv to be extrapolated is lower than the first wavelength provided by the instrument
    
    if(l0<length(l_fp)){
      extrapolate(df[,paste0("batn_",l_fp[l0],".r")],df[,paste0("batn_",l_fp[l0+1],".r")],
                  l_fp[l0],l_fp[l0+1],lambda)
    }else{# In case we need to extrapolate beyond the FP infrared wavelength (as for the CLAP)
      extrapolate(df[,paste0("batn_",l_fp[l0-1],".r")],df[,paste0("batn_",l_fp[l0],".r")],
                  l_fp[l0-1],l_fp[l0],lambda)
  
    }
  }
}

sd_atn_fp_refl <- function(df,lambda){
  atn_ref <- paste0("sd_batn_",lambda,".r")
  
  # Check whether batn_lambda exists
  if(any(colnames(df)==atn_ref)){ # If exists
    df[,atn_ref]
    
  }else{ # If not,extrapolate from the adjacent ones
    l0 <- last(which(l_fp<lambda))
    l0 <- ifelse(is.logical(l0),1,l0)
    l0 <- ifelse(is.na(l0),1,l0) # If wv to be extrapolated is lower than the first wavelength provided by the instrument
    
    if(l0<length(l_fp)){
      sqrt((df[,paste0("sd_batn_",l_fp[l0+1],".r")]/df[,paste0("batn_",l_fp[l0+1],".r")])^2+
             (log(l_fp[l0]/l_fp[l0+1])*df$sd_AAE.r)^2)
    }else{# In case we need to extrapolate beyond the FP infrared wavelength (as for the CLAP)
      sqrt((df[,paste0("sd_batn_",l_fp[l0],".r")]/df[,paste0("batn_",l_fp[l0],".r")])^2+
             (log(l_fp[l0-1]/l_fp[l0])*df$sd_AAE.r)^2)
      
    }
  }
}

abs_fp_refl <- function(df,lambda){
  abs_fp <- paste0("babs_",lambda,"_",fp_model)
  
  # Check whether babs_lambda exists
  if(any(colnames(df)==abs_fp)){ # If exists
    df[,abs_fp]
  }else{ # If not,extrapolate from the adjacent ones
    l0 <- last(which(l_fp<lambda))
    l0 <- ifelse(is.logical(l0),1,l0)
    l0 <- ifelse(is.na(l0),1,l0) # If wv to be extrapolated is lower than the first wavelength provided by the instrument
    
    
    if(l0<length(l_fp)){
      extrapolate(df[,paste0("babs_",l_fp[l0],"_",fp_model)],df[,paste0("babs_",l_fp[l0+1],"_",fp_model)],
                  l_fp[l0],l_fp[l0+1],lambda)
    }else{# In case we need to extrapolate beyond the FP infrared wavelength (as for the CLAP)
      extrapolate(df[,paste0("babs_",l_fp[l0-1],"_",fp_model)],df[,paste0("babs_",l_fp[l0],"_",fp_model)],
                  l_fp[l0-1],l_fp[l0],lambda)
      
    }
  }
}

sd_abs_fp_refl <- function(df,lambda){
  abs_fp <- paste0("sd_babs_",lambda,"_",fp_model)
  
  # Check whether babs_lambda exists
  if(any(colnames(df)==abs_fp)){ # If exists
    df[,abs_fp]
    
  }else{ # If not,extrapolate from the adjacent ones
    l0 <- last(which(l_fp<lambda))
    l0 <- ifelse(is.logical(l0),1,l0)
    l0 <- ifelse(is.na(l0),1,l0) # If wv to be extrapolated is lower than the first wavelength provided by the instrument
    
    if(l0<length(l_fp)){
      sqrt((df[,paste0("sd_babs_",l_fp[l0+1],"_",fp_model)]/df[,paste0("babs_",l_fp[l0+1],"_",fp_model)])^2+
             (log(l_fp[l0]/l_fp[l0+1])*df$sd_AAE.r)^2)
    }else{# In case we need to extrapolate beyond the FP infrared wavelength (as for the CLAP)
      sqrt((df[,paste0("sd_babs_",l_fp[l0],"_",fp_model)]/df[,paste0("babs_",l_fp[l0],"_",fp_model)])^2+
             (log(l_fp[l0-1]/l_fp[l0])*df$sd_AAE.r)^2)
      
    }
  }
}


abs_pti_refl <- function(df,lambda){
  abs_ref <- paste0("babs_",lambda)
  
  # Check whether babslambda exists
  if(any(colnames(df)==abs_ref)){ # If exists
    df[,abs_ref]
  }else{ # If not,extrapolate from the adjacent ones
    l0 <- last(which(l_pti<lambda))
    l0 <- ifelse(is.logical(l0),1,l0)
    l0 <- ifelse(is.na(l0),1,l0) # If wv to be extrapolated is lower than the first wavelength provided by the instrument
    
    if(l0<length(l_pti)){
      extrapolate(df[,paste0("babs_",l_pti[l0])],df[,paste0("babs_",l_pti[l0+1])],
                  l_pti[l0],l_pti[l0+1],lambda)
    }else{# In case we need to extrapolate beyond the FP infrared wavelength
      extrapolate(df[,paste0("babs_",l_pti[l0-1])],df[,paste0("babs_",l_pti[l0])],
                  l_pti[l0-1],l_pti[l0],lambda)
      
    }
  }
}

sd_abs_pti_refl <- function(df,lambda){
  abs_ref <- paste0("sd_babs_",lambda)
  
  # Check whether babslambda exists
  if(any(colnames(df)==abs_ref)){ # If exists
    df[,abs_ref]
  }else{ # If not,extrapolate from the adjacent ones
    l0 <- last(which(l_pti<lambda))
    l0 <- ifelse(is.logical(l0),1,l0)
    l0 <- ifelse(is.na(l0),1,l0) # If wv to be extrapolated is lower than the first wavelength provided by the instrument
    
    if(l0<length(l_pti)){
      sqrt((df[,paste0("sd_babs_",l_pti[l0+1])]/df[,paste0("babs_",l_pti[l0+1])])^2+
             (log(l_pti[l0]/l_pti[l0+1])*df$sd_AAE_pti)^2)
    }else{# In case we need to extrapolate beyond the FP infrared wavelength
      sqrt((df[,paste0("sd_babs_",l_pti[l0])]/df[,paste0("babs_",l_pti[l0])])^2+
             (log(l_pti[l0-1]/l_pti[l0])*df$sd_AAE_pti)^2)
      
    }
  }
}


atn_xscat_cor <- function(df,lambda,m_s_ref){
  
  # df <- merge(df_ae33,df_nephe,by = "date")
  
  scat_ref <- paste0("bscat_",lambda)
  df[,scat_ref] <- scat_refl(df,lambda)
  df[,sd_scat_ref] <- sd_scat_refl(df,lambda)
  
  atn_ref <- paste0("batn_",lambda,"_ae33")
  df[,atn_ref] <- atn_fp_refl(df,lambda)
  df[,sd_atn_ref] <- sd_atn_fp_refl(df,lambda)
  
  atn_ref_cor <- paste0(atn_ref,"_cor")
  df[,atn_ref_cor] <- atn_ms_correction(atn = df[,atn_ref],
                                            scat = df[,scat_ref],
                                            ms =m_s_ref)

  sd_atn_ref_cor <- paste0("sd_",atn_ref_cor)
  df[,sd_atn_ref_cor] <- sqrt(df[,sd_atn_ref]^2+m_s_ref^2*df[,sd_scat_ref]^2)
  
  return(df[,c("date",atn_ref,scat_ref,atn_ref_cor)])
}

abs_xscat_cor <- function(df_ae33,df_neph,lambda,m_s,C_ref){
  
  df_all <- merge(df_ae33,df_nephe,by = "date")
  
  scat_ref <- paste0("bscat_",lambda)
  df_all[,scat_ref] <- scat_refl(df_all,lambda)
  
  abs_ref <- paste0("babs_",lambda,"_ae33")
  df_all[,abs_ref] <- abs_fp_refl(df_all,lambda)
  
  abs_ref_cor <- paste0(abs_ref,"_cor")
  df_all[,abs_ref_cor] <- abs_m_correction(abs = df_all[,abs_ref],
                                            scat = df_all[,scat_ref],
                                            ms =m_s_ref,
                                            C=C_ref)
  
  return(df_all)
  
}


atn_x_ssa_eval_cor <- function(df,lambda){
  
  df <- df %>% rename(flag_ref=ifelse(ref_ins=="maap","flag_maap","flag_ptaam"),
                      flag_fp=ifelse(fp_model=="maap","flag_maap",
                                     ifelse(fp_model=="ae33","flag_ae33","flag_clap")))
  
  df_all <- df %>%
            filter(flag_ref==1) %>%
            filter(flag_fp==1) %>%
            filter(flag_neph==1)
  
    
  # print(df_all)
  # 
  # df_all <- merge(df_ae33,df_scat,by = "date")
  # df_all <- merge(df_all,df_pti,by = "date")
  
  n_f <- ceiling(log(nrow(df_all)))
  n_f <- ifelse(n_f<15,15, ifelse(n_f>50,50,n_f))
  
  {# Variable selection/creation ----
    
    
    atn_ref <- paste0("batn_",lambda,"_ae33")
    sd_atn_ref <- paste0("sd_",atn_ref)
    df_all[,atn_ref] <- atn_fp_refl(df_all,lambda)
    df_all[,sd_atn_ref] <- sd_atn_fp_refl(df_all,lambda)
    
    scat_ref <- paste0("bscat_",lambda)
    sd_scat_ref <- paste0("sd_",scat_ref)
    df_all[,scat_ref] <- scat_refl(df_all,lambda)
    df_all[,sd_scat_ref] <- sd_scat_refl(df_all,lambda)
    
    abs_ref <- paste0("babs_",lambda)
    sd_abs_ref <- paste0("sd_",abs_ref)
    df_all[,abs_ref] <- abs_pti_refl(df_all,lambda)
    df_all[,sd_abs_ref] <- sd_abs_pti_refl(df_all,lambda)
    
    ssa_ref <- paste0("ssa_",lambda)
    sd_ssa_ref <- paste0("sd_ssa_",lambda)
    df_all[,ssa_ref] <- df_all[,scat_ref]/(df_all[,scat_ref]+df_all[,abs_ref])
    df_all[,sd_ssa_ref] <- df_all[,ssa_ref]*sqrt((df_all[,sd_scat_ref]/df_all[,scat_ref])^2 +
                                                   abs(df_all[,sd_scat_ref]^2+df_all[,sd_abs_ref]^2)/((df_all[,scat_ref]+df_all[,abs_ref])^2))
    
  }
  
  
  {## x-ssa fit ----
    #Create scat for the given wv if it does not exist

    
    #Create binned data frame
    bwd_ssa<-2*IQR(df_all[,ssa_ref],na.rm = T)/length(df_all[,ssa_ref])^(1/3)
    bwd_ssa <- ifelse(bwd_ssa>2e-2|bwd_ssa<5e-3,7.5e-3,bwd_ssa)

    df_ssa_bin <- df_all %>% 
      # filter(flag_ptaam==1) %>%
      # filter(flag_ae33==1) %>%
      # filter(flag_neph==1) %>% 
      transmute(atn=!!sym(atn_ref),
                abs=!!sym(abs_ref),
                atn_abs_ref=atn/abs,
                scat=!!sym(scat_ref),
                ssa=!!sym(ssa_ref)) %>% 
      filter(atn_abs_ref<50 & atn_abs_ref>-2) %>% 
      filter(ssa<1) %>% 
      # filter(abs>=0.3) %>%
      # filter(atn>=5) %>%
      # filter(scat>=0.2) %>% 
      transmute(atn,abs,ssa,atn_abs_ref,
                bin_ssa=cut_width(ssa,width = bwd_ssa,boundary = 0)) %>% 
      group_by(bin_ssa) %>%
      # dplyr::summarise(across(atn:atn_abs_ref,mean,na.rm=T),n=n()) %>% 
      dplyr::summarise(avg=across(ssa:atn_abs_ref,mean,na.rm=T),
                       sd=across(atn_abs_ref,sd,na.rm=T)/sqrt(n()),
                       n=n()) %>% 
      ungroup() %>% 
      unnest() %>% rename(sd_atn_abs_ref=atn_abs_ref1) %>% 
      ungroup() %>%
      filter(n>=n_f) 
    
    #Fit the data
    df_fit <- df_ssa_bin %>%
      transmute(x=ssa,y=atn_abs_ref,sigma_y=sd_atn_abs_ref) %>%
      na.omit()
    
    df_fit<-na.omit(df_fit)
    fit_ssa<-nls(y ~ c_ref(x,C_f,m_s),
                 data =  df_fit, 
                 start = list(C_f=2.7, m_s=0.05),
                 weights = 1/(sigma_y^2),
                 trace=TRUE )
    summary(fit_ssa)
    C_ref=summary(fit_ssa)$coefficients[1]
    m_s_ref=summary(fit_ssa)$coefficients[2]*C_ref
    
    # Correct the attenuation
    atn_ref_cor <- paste0(atn_ref,"_cor")
    df_all[,atn_ref_cor] <- atn_ms_correction(atn = df_all[,atn_ref],
                                             scat = df_all[,scat_ref],
                                             ms =m_s_ref)
    
    sd_atn_ref_cor <- paste0("sd_",atn_ref_cor)
    df_all[,sd_atn_ref_cor] <- sqrt(df_all[,sd_atn_ref]^2+m_s_ref^2*df_all[,sd_scat_ref]^2)
    ## C=atn_cor/abs: Regression fit
    
    
    df_fit_reg <-   df_all %>% 
      # filter(flag_ptaam==1) %>%
      # filter(flag_ae33==1) %>%
      # filter(flag_neph==1) %>% 
      transmute(atn_cor=!!sym(atn_ref_cor),
                abs=!!sym(abs_ref),
                sd_atn_cor=!!sym(sd_atn_ref_cor),
                sd_abs=!!sym(sd_abs_ref),
                atn_abs_ref_cor=atn_cor/abs,
                ssa=!!sym(ssa_ref),) %>% 
      filter(atn_abs_ref_cor<0.5e2 & atn_abs_ref_cor>-2) %>% 
      # filter(ssa<1) %>% 
      # filter(abs>=0.5) %>% 
      # filter(atn_cor>=0.5) %>% 
      transmute(abs,atn_cor,
                sd_abs,sd_atn_cor)
    
    # Deming regression
    C_reg_fit <-deming::deming(formula = atn_cor ~ abs+0,data = df_fit_reg,
                               conf = 0.95 )
                              # ystd = sd_atn_cor,xstd = sd_abs,conf = 0.95 )
    C_reg_fit <- C_reg_fit$coefficients[2]
    
    
    # # Linear fit
    # C_reg_fit <-lm(df_all[,atn_ref_cor]~df_all[,abs_ref]+0)
    # 
    # 
    # C_reg_fit <- C_reg_fit$coefficients[1]
   
    # r-square
    dfit_r2 <-  cor(df_fit_reg[,1],df_fit_reg[,2])^2
    
  }
  
  {## Plots ----
    df_ssa_bin_cor <- df_all %>% 
                  # filter(flag_ptaam==1) %>%
                  # filter(flag_ae33==1) %>%
                  # filter(flag_neph==1) %>% 
                  transmute(atn=!!sym(atn_ref),atn_cor=!!sym(atn_ref_cor),
                            abs=!!sym(abs_ref),
                            atn_abs_ref_cor=atn_cor/abs,
                            scat=!!sym(scat_ref),
                            ssa=!!sym(ssa_ref),) %>% 
                  filter(atn_abs_ref_cor<50 & atn_abs_ref_cor>-2) %>% 
                  # filter(ssa<1) %>% 
                  # filter(abs>=0.3) %>%
                  # filter(atn>=5) %>%
                  # filter(scat>=0.2) %>% 
                  transmute(ssa,atn_abs_ref_cor,
                            bin_ssa=cut_width(ssa,width = bwd_ssa,boundary = 0)) %>% 
                  group_by(bin_ssa) %>%
                  # dplyr::summarise(atn_abs_ref_cor=mean(atn_abs_ref_cor,na.rm=T),n=n()) %>% 
                  # dplyr::summarise(across(ssa:atn_abs_ref_cor,mean,na.rm=T),n=n()) %>% 
                  dplyr::summarise(avg=across(ssa:atn_abs_ref_cor,mean,na.rm=T),
                                   sd=across(atn_abs_ref_cor,sd,na.rm=T)/sqrt(n()),
                                   n=n()) %>% 
                  ungroup() %>% 
                  unnest() %>% rename(sd_atn_abs_ref_cor=atn_abs_ref_cor1) %>% 
                  filter(n>=n_f)
    
      
    
    # y_lim=c(1e-1,2*max(df_ssa_bin$atn_abs_ref))
    y_lim=c(1e-1,15)
    
    # transmute(ssa,atn_abs_ratio=atn_abs_ref,sd_atn_abs_ratio=sd_atn_abs_ref,type="original") %>% 
    #   bind_rows(.,df_ssa_bin_cor[,c("ssa","atn_abs_ref_cor","sd_atn_abs_ref_cor")] %>% 
    #               transmute(ssa,atn_abs_ratio=atn_abs_ref_cor,sd_atn_abs_ratio=sd_atn_abs_ref_cor,type="corrected")) %>% 
      
    pt_xssa <-df_ssa_bin %>%
      filter(n>=n_f) %>%
      transmute(ssa=round(ssa,3),atn_abs_ratio=atn_abs_ref,sd_atn_abs_ratio=sd_atn_abs_ref,type="original") %>% 
      bind_rows(.,df_ssa_bin_cor[,c("ssa","atn_abs_ref_cor","sd_atn_abs_ref_cor")] %>% 
                  transmute(ssa=round(ssa,3),atn_abs_ratio=atn_abs_ref_cor,sd_atn_abs_ratio=sd_atn_abs_ref_cor,type="corrected")) %>% 
      # transmute(bin_ssa,ssa,atn_abs_ref) %>% 
      # merge(.,df_ssa_bin_cor[,c("ssa","atn_abs_ref_cor")],by = "ssa") %>% 
      # transmute(ssa=round(ssa,3),atn_abs_ref,atn_abs_ref_cor) %>% 
      # melt(id.vars="ssa",value.name = "atn_abs_ratio") %>% 
      ggplot(aes(y=atn_abs_ratio,x=ssa,col=type)) +
      geom_point(aes(col=type),alpha=0.8,size=1)+
      geom_errorbar(aes(ymax=atn_abs_ratio+1.96*sd_atn_abs_ratio,
                        ymin=atn_abs_ratio-1.96*sd_atn_abs_ratio,
                        color=type),alpha=0.5)+
      geom_hline(yintercept = 1,linetype=2)+
      stat_smooth(data = df_fit,aes(x,y),
                  method = "nls",
                  method.args=list(formula = y ~ c_ref(x,C_f,m_s),
                                   start = list(C_f=1, m_s=0.05),trace=T),
                  se = F,col="orange",size=0.75,linetype=2)+
      annotation_custom(grid::textGrob(paste0(expression(C)," = ",round(C_ref,3)), #Fit result for the binned data of the avg
                                       0.1, 0.65,hjust=0))+
      annotation_custom(grid::textGrob(paste0(expression(m)," = ",round(m_s_ref*100,2)," %"),
                                       0.1, 0.6,hjust=0))+
      ggtitle(gsub("_"," ",site))+
      scale_color_manual(values = c("black","darkgrey"),labels=c("Original","X-ssa corrected"))+
      # scale_y_log10()+
      # annotation_logticks(sides = "l")+
      theme_classic(base_size = 10)+
      labs(x=bquote(SSA [.(paste0(toupper(ref_ins),"/nephe"))]),
           y=bquote(b [.(paste0("atn - ",lambda,"; ",toupper(fp_model)))]/b [.(paste0("abs - ",lambda,"; ",toupper(ref_ins)))]),
           col=expression(paste(lambda, " (nm)")))+
      theme(plot.title=element_text(hjust = 0),
            legend.position = c(0.175,0.85),
            legend.key.height = unit(10, "pt"),
            text = element_text(colour = "black"),
            axis.ticks.length=unit(-0.25, "cm"),
            axis.text.x = element_text(margin=unit(c(0.35,0.35,0.35,0.35), "cm"),colour = "black"),
            axis.text.y = element_text(margin=unit(c(0.35,0.35,0.35,0.35), "cm"),colour = "black"),
            axis.title.x = element_text(vjust = 5),
            axis.title.y = element_text(vjust = -4))+
      coord_cartesian(ylim=y_lim, xlim = c(0.2,1))+
      NULL
    print(pt_xssa)
    
    # Regression fit plot
    y_max <- 7*max(df_all[,abs_ref],na.rm = T)
    ax_lim <- c(-5,y_max)
    
    pt_reg_fp_ref <- df_all %>% 
      # filter(flag_ptaam==1) %>%
      # filter(flag_ae33==1) %>%
      # filter(flag_neph==1) %>% 
      transmute(atn=!!sym(atn_ref),atn_cor=!!sym(atn_ref_cor),
                abs=!!sym(abs_ref),
                atn_abs_ref_cor=atn_cor/abs,
                scat=!!sym(atn_ref),
                ssa=!!sym(ssa_ref),) %>% 
      filter(ssa<1) %>% 
      # filter(scat>=0.5) %>% 
      filter(atn_abs_ref_cor<0.5e2 & atn_abs_ref_cor>-2)%>%
      select(-atn_abs_ref_cor,-ssa,-scat) %>% 
      melt(id.vars="abs") %>% 
      ggplot() +
      ggtitle("")+
      geom_point(mapping = aes(y=value,x=abs,col=variable),alpha=0.25,size=1.2)+
      geom_abline(intercept = 0,slope = 1,linetype=2)+
      geom_abline(intercept = 0,
                  slope = round(C_reg_fit,2),
                  col="red",linetype=2,alpha=0.4,size=1)+
      annotation_custom(grid::textGrob(paste0(" C = ",round(C_reg_fit,2)),
                                       0.2,0.9))+
      annotation_custom(grid::textGrob(bquote(paste(R^2," = ",.(round(dfit_r2,2)))), #Fit result for the binned data of the avg
                                       0.2,0.85))+
      theme_classic(base_size = 10)+
      # scale_x_log10()+
      # scale_y_log10()+
      scale_color_manual(values = c("orange","black"),label=c("Original","X-ssa corrected"))+
      labs(x=bquote(paste(b[.(paste("abs - ",lambda,"; ",toupper(ref_ins),sep=""))]," (Mm"^-1,")",sep = "")),
           y=bquote(paste(b[.(paste("atn - ",lambda,"; ",toupper(fp_model),sep=""))]," (Mm"^-1,")",sep = "")),col="")+
      theme(plot.title=element_text(hjust = 0),
            legend.position = c(0.8,0.85),
            legend.key.height = unit(10, "pt"),
            text = element_text(colour = "black"),
            axis.ticks.length=unit(-0.25, "cm"),
            axis.text.x = element_text(margin=unit(c(0.35,0.35,0.35,0.35), "cm"),colour = "black"),
            axis.text.y = element_text(margin =unit(c(0.35,0.35,0.35,0.35), "cm"),colour = "black"),
            axis.title.x = element_text(vjust = 5),
            axis.title.y = element_text(vjust = -4))+
      coord_cartesian(ylim=ax_lim, xlim = ax_lim)+
      NULL
    print(pt_reg_fp_ref)
    
    ptlist <- list(pt_xssa,pt_reg_fp_ref)
    
    pdf(file = paste0(fig,site,"_",fp_model,"_",ref_ins,"_xssa_",lambda,"_deming.pdf"),
        width = 10, height = 4.5)
    
    print(plot_grid(plotlist = ptlist, ncol = 2,
                    labels = c("a)","b)"),
                    hjust = -1,vjust = 1,
                    label_fontfamily = "Times",label_size = 14))
    
    dev.off()
    
    
    
  }
  
  df_cs <- tibble(wv=lambda,
                  C_ref=C_reg_fit,
                  m_s=m_s_ref,
                  # site=site,
                  inst=toupper(fp_model))
  
  
  return(list(vars=df_all[,c("date",atn_ref,abs_ref,scat_ref,ssa_ref,atn_ref_cor)],
              c_reg=df_cs))
}

abs_x_ssa_eval_cor <- function(df,lambda){
  
  df <- df %>% rename(flag_ref=ifelse(ref_ins=="maap","flag_maap","flag_ptaam"),
                      flag_fp=ifelse(fp_model=="maap","flag_maap",
                                     ifelse(fp_model=="ae33","flag_ae33","flag_clap")))
  
  df_all <- df %>%
    filter(flag_ref==1) %>%
    filter(flag_fp==1) %>%
    filter(flag_neph==1)
  
  
  n_f <- ceiling(log(nrow(df_all)))
  n_f <- ifelse(n_f<5,5, ifelse(n_f>50,50,n_f))
  
  {# Variable selection/creation ----
    
    
    abs_fp <- paste0("babs_",lambda,"_",fp_model)
    # abs_fp <- paste0("babs_",lambda,"_",fp_model)
    sd_abs_fp <- paste0("sd_",abs_fp)
    df_all[,abs_fp] <- abs_fp_refl(df_all,lambda)
    df_all[,sd_abs_fp] <- sd_abs_fp_refl(df_all,lambda)
    
    scat_ref <- paste0("bscat_",lambda)
    sd_scat_ref <- paste0("sd_",scat_ref)
    df_all[,scat_ref] <- scat_refl(df_all,lambda)
    df_all[,sd_scat_ref] <- sd_scat_refl(df_all,lambda)
    
    abs_ref <- paste0("babs_",lambda)
    sd_abs_ref <- paste0("sd_",abs_ref)
    df_all[,abs_ref] <- abs_pti_refl(df_all,lambda)
    df_all[,sd_abs_ref] <- sd_abs_pti_refl(df_all,lambda)
    
    ssa_ref <- paste0("ssa_",lambda)
    sd_ssa_ref <- paste0("sd_ssa_",lambda)
    df_all[,ssa_ref] <- df_all[,scat_ref]/(df_all[,scat_ref]+df_all[,abs_ref])
    df_all[,sd_ssa_ref] <- df_all[,ssa_ref]*sqrt((df_all[,sd_scat_ref]/df_all[,scat_ref])^2 +
                                                   abs(df_all[,sd_scat_ref]^2+df_all[,sd_abs_ref]^2)/((df_all[,scat_ref]+df_all[,abs_ref])^2))
    
  }
  
  
  {## x-ssa fit ----
    #Create scat for the given wv if it does not exist
    
    
    #Create binned data frame
    bwd_ssa<-2*IQR(df_all[,ssa_ref],na.rm = T)/length(df_all[,ssa_ref])^(1/3)
    bwd_ssa <- ifelse(bwd_ssa>2e-2|bwd_ssa<5e-3,1e-2,bwd_ssa)
    
    df_ssa_bin <- df_all %>% 
      # filter(flag_ptaam==1) %>%
      # filter(flag_ae33==1) %>%
      # filter(flag_neph==1) %>% 
      transmute(abs_fp=!!sym(abs_fp),
                abs=!!sym(abs_ref),
                abs_fp_abs_ref=abs_fp/abs,
                scat=!!sym(scat_ref),
                ssa=!!sym(ssa_ref)) %>% 
      filter(abs_fp_abs_ref<50 & abs_fp_abs_ref>-2) %>% 
      filter(ssa<1) %>% 
      # filter(abs>=0.3) %>%
      # filter(abs_fp>=5) %>%
      # filter(scat>=0.2) %>% 
      transmute(abs_fp,abs,ssa,abs_fp_abs_ref,
                bin_ssa=cut_width(ssa,width = bwd_ssa,boundary = 0)) %>% 
      group_by(bin_ssa) %>%
      # dplyr::summarise(across(abs_fp:abs_fp_abs_ref,mean,na.rm=T),n=n()) %>% 
      # ungroup() %>%
      dplyr::summarise(avg=across(abs_fp:abs_fp_abs_ref,mean,na.rm=T),
                       sd=across(abs_fp_abs_ref,sd,na.rm=T)/sqrt(n()),
                       n=n()) %>% 
      ungroup() %>%
      unnest() %>% rename(sd_abs_fp_abs_ref=abs_fp_abs_ref1) %>% 
      filter(n>=n_f) 
    
    df_fit <- df_ssa_bin %>%
      transmute(x=ssa,y=abs_fp_abs_ref,sigma_y=sd_abs_fp_abs_ref) %>%
      na.omit()
    
    df_fit<-na.omit(df_fit)
    fit_ssa<-nls(y ~ c_ref(x,C_f,m_s),
                 data =  df_fit, 
                 start = list(C_f=2.7, m_s=0.05),
                 weights = 1/(sigma_y^2),
                 trace=TRUE )
    summary(fit_ssa)
    C_ref=summary(fit_ssa)$coefficients[1]
    m_s_ref=summary(fit_ssa)$coefficients[2]*C_ref
    
    # Correct the attenuation
    abs_fp_cor <- paste0(abs_fp,"_cor")
    df_all[,abs_fp_cor] <- abs_m_correction(abs = df_all[,abs_fp],
                                              scat = df_all[,scat_ref],
                                              C = C_ref,
                                              ms =m_s_ref)
    
    sd_abs_fp_cor <- paste0("sd_",abs_fp_cor)
    df_all[,sd_abs_fp_cor] <- sqrt(df_all[,sd_abs_fp]^2+m_s_ref^2*df_all[,sd_scat_ref]^2)
    ## C=atn_cor/abs: Regression fit
    
    
    df_fit_reg <-   df_all %>% 
      # filter(flag_ptaam==1) %>%
      # filter(flag_ae33==1) %>%
      # filter(flag_neph==1) %>% 
      transmute(abs_cor=!!sym(abs_fp_cor),
                abs=!!sym(abs_ref),
                sd_abs_cor=!!sym(sd_abs_fp_cor),
                sd_abs=!!sym(sd_abs_ref),
                abs_fp_abs_ref_cor=abs_cor/abs,
                ssa=!!sym(ssa_ref),) %>% 
      filter(abs_fp_abs_ref_cor<0.5e2 & abs_fp_abs_ref_cor>-2) %>% 
      filter(ssa<1) %>% 
      # filter(abs>=0.5) %>% 
      # filter(abs_cor>=0.5) %>% 
      transmute(abs,abs_cor,
                sd_abs,sd_abs_cor)
    
    # Deming regression
    C_reg_fit <-deming::deming(formula = abs_cor ~ abs+0,data = df_fit_reg,
                               conf = 0.95 )
                              # ystd = sd_abs_cor,xstd = sd_abs,conf = 0.95 )
    
    C_reg_fit <- C_reg_fit$coefficients[2]
    
    
    # # Linear fit
    # C_reg_fit <-lm(df_all[,atn_ref_cor]~df_all[,abs_ref]+0)
    # 
    # 
    # C_reg_fit <- C_reg_fit$coefficients[1]
    
    # r-square
    dfit_r2 <-  cor(df_fit_reg[,1],df_fit_reg[,2])^2
    
  }
  
  {## Plots ----
    df_ssa_bin_cor <- df_all %>% 
      # filter(flag_ptaam==1) %>%
      # filter(flag_ae33==1) %>%
      # filter(flag_neph==1) %>% 
      transmute(abs_fp=!!sym(abs_fp),abs_cor=!!sym(abs_fp_cor),
                abs=!!sym(abs_ref),
                abs_fp_abs_ref_cor=abs_cor/abs,
                scat=!!sym(scat_ref),
                ssa=!!sym(ssa_ref),) %>% 
      filter(abs_fp_abs_ref_cor<50 & abs_fp_abs_ref_cor>-2) %>% 
      filter(ssa<1) %>% 
      # filter(abs>=0.3) %>%
      # filter(atn>=5) %>%
      # filter(scat>=0.2) %>% 
      transmute(ssa,abs_fp_abs_ref_cor,
                bin_ssa=cut_width(ssa,width = bwd_ssa,boundary = 0)) %>% 
      group_by(bin_ssa) %>%
      # dplyr::summarise(abs_fp_abs_ref_cor=mean(abs_fp_abs_ref_cor,na.rm=T),n=n()) %>% 
      dplyr::summarise(avg=across(ssa:abs_fp_abs_ref_cor,mean,na.rm=T),
                       sd=across(abs_fp_abs_ref_cor,sd,na.rm=T)/sqrt(n()),
                      n=n()) %>% 
      ungroup() %>%
      unnest() %>% rename(sd_abs_fp_abs_ref_cor=abs_fp_abs_ref_cor1) %>% 
      filter(n>=n_f)
    
    # y_lim=c(1e-1,2*max(df_ssa_bin$atn_abs_ref))
    y_lim=c(1e-1,5)
    
    pt_xssa <-df_ssa_bin %>%
      filter(n>=n_f) %>%
      transmute(ssa,abs_abs_ratio=abs_fp_abs_ref,sd_abs_abs_ratio=sd_abs_fp_abs_ref,type="original") %>% 
      bind_rows(.,df_ssa_bin_cor[,c("ssa","abs_fp_abs_ref_cor","sd_abs_fp_abs_ref_cor")] %>% 
                  transmute(ssa,abs_abs_ratio=abs_fp_abs_ref_cor,sd_abs_abs_ratio=sd_abs_fp_abs_ref_cor,type="corrected")) %>% 
      # transmute(ssa=round(ssa,3),abs_fp_abs_ref,sd_abs_fp_abs_ref,abs_fp_abs_ref_cor,sd_abs_fp_abs_ref_cor) %>% 
      # melt(id.vars="ssa",value.name = "abs_abs_ratio") %>% 
      ggplot(aes(y=abs_abs_ratio,x=ssa,col=type)) +
      geom_point(aes(col=type),alpha=0.8,size=1)+
      geom_errorbar(aes(ymax=abs_abs_ratio+1.96*sd_abs_abs_ratio,
                        ymin=abs_abs_ratio-1.96*sd_abs_abs_ratio,
                        color=type),alpha=0.5)+
      geom_hline(yintercept = 1,linetype=2)+
      stat_smooth(data = df_fit,aes(x,y),
                  method = "nls",
                  method.args=list(formula = y ~ c_ref(x,C_f,m_s),
                                   start = list(C_f=1, m_s=0.05),
                                   trace=T),
                  se = F,col="orange",size=0.75,linetype=2)+
      annotation_custom(grid::textGrob(paste0(expression(C)," = ",round(C_ref,3)), #Fit result for the binned data of the avg
                                       0.1, 0.65,hjust=0))+
      annotation_custom(grid::textGrob(paste0(expression(m)," = ",round(m_s_ref*100,2)," %"),
                                       0.1, 0.6,hjust=0))+
      ggtitle(gsub("_"," ",site))+
      scale_color_manual(values = c("black","darkgrey"),labels=c("X-ssa corrected","original"))+
      # scale_y_log10()+
      # annotation_logticks(sides = "l")+
      theme_classic(base_size = 10)+
      labs(x=bquote(SSA [.(paste0(toupper(ref_ins),"/nephe"))]),
           y=bquote(b [.(paste0("abs - ",lambda,"; ",toupper(fp_model)))]/b [.(paste0("abs - ",lambda,"; ",toupper(ref_ins)))]),
           col=expression(paste(lambda, " (nm)")))+
      theme(plot.title=element_text(hjust = 0),
            legend.position = c(0.175,0.85),
            legend.key.height = unit(10, "pt"),
            text = element_text(colour = "black"),
            axis.ticks.length=unit(-0.25, "cm"),
            axis.text.x = element_text(margin=unit(c(0.35,0.35,0.35,0.35), "cm"),colour = "black"),
            axis.text.y = element_text(margin=unit(c(0.35,0.35,0.35,0.35), "cm"),colour = "black"),
            axis.title.x = element_text(vjust = 5),
            axis.title.y = element_text(vjust = -4))+
      coord_cartesian(ylim=y_lim, xlim = c(0.2,1))+
      NULL
    print(pt_xssa)
    
    # Regression fit plot
    
    ax_lim <- c(-5,1.1*max(df_all[,abs_fp],na.rm = T))
    
    pt_reg_fp_ref <- df_all %>% 
      # filter(flag_ptaam==1) %>%
      # filter(flag_ae33==1) %>%
      # filter(flag_neph==1) %>% 
      transmute(abs_fp=!!sym(abs_fp),abs_cor=!!sym(abs_fp_cor),
                abs=!!sym(abs_ref),
                abs_fp_abs_ref_cor=abs_cor/abs,
                scat=!!sym(scat_ref),
                ssa=!!sym(ssa_ref),) %>% 
      filter(ssa<1) %>% 
      # filter(scat>=0.5) %>% 
      filter(abs_fp_abs_ref_cor<0.5e2 & abs_fp_abs_ref_cor>-2)%>%
      select(-abs_fp_abs_ref_cor,-ssa,-scat) %>% 
      melt(id.vars="abs") %>% 
      ggplot() +
      ggtitle("")+
      geom_point(mapping = aes(y=value,x=abs,col=variable),alpha=0.25,size=1.2)+
      geom_abline(intercept = 0,slope = 1,linetype=2)+
      geom_abline(intercept = 0,
                  slope = round(C_reg_fit,2),
                  col="red",linetype=2,alpha=0.4,size=1)+
      annotation_custom(grid::textGrob(paste0(" C = ",round(C_reg_fit,2)),
                                       0.2,0.9))+
      annotation_custom(grid::textGrob(bquote(paste(R^2," = ",.(round(dfit_r2,2)))), #Fit result for the binned data of the avg
                                       0.2,0.85))+
      theme_classic(base_size = 10)+
      # scale_x_log10()+
      # scale_y_log10()+
      scale_color_manual(values = c("orange","black"),label=c("Original","X-ssa corrected"))+
      labs(x=bquote(paste(b[.(paste("abs - ",lambda,"; ",toupper(ref_ins),sep=""))]," (Mm"^-1,")",sep = "")),
           y=bquote(paste(b[.(paste("abs - ",lambda,"; ",toupper(fp_model),sep=""))]," (Mm"^-1,")",sep = "")),col="")+
      theme(plot.title=element_text(hjust = 0),
            legend.position = c(0.8,0.85),
            legend.key.height = unit(10, "pt"),
            text = element_text(colour = "black"),
            axis.ticks.length=unit(-0.25, "cm"),
            axis.text.x = element_text(margin=unit(c(0.35,0.35,0.35,0.35), "cm"),colour = "black"),
            axis.text.y = element_text(margin =unit(c(0.35,0.35,0.35,0.35), "cm"),colour = "black"),
            axis.title.x = element_text(vjust = 5),
            axis.title.y = element_text(vjust = -4))+
      coord_cartesian(ylim=ax_lim, xlim = ax_lim)+
      NULL
    print(pt_reg_fp_ref)
    
    ptlist <- list(pt_xssa,pt_reg_fp_ref)
    
    pdf(file = paste0(fig,site,fp_model,"_",ref_ins,"_","abs_xssa_",lambda,"_deming.pdf"),
        width = 10, height = 4.5)
    
    print(plot_grid(plotlist = ptlist, ncol = 2,
                    labels = c("a)","b)"),
                    hjust = -1,vjust = 1,
                    label_fontfamily = "Times",label_size = 14))
    
    dev.off()
    
    
    
  }
  
  df_cs <- tibble(wv=lambda,
                  C_ref=C_reg_fit,
                  m_s=m_s_ref,
                  # site=site,
                  inst=toupper(fp_model))
  
  
  return(list(vars=df_all[,c("date",abs_fp,abs_ref,scat_ref,ssa_ref,abs_fp_abs_ref,abs_fp_cor)],
              c_reg=df_cs))
}




plot_c_size <- function(df_size,wvs_ref,wvs_fp){
  
  n_f <- 4*ceiling(log(nrow(df_size)))
  bw_dgeo <- 0.02
  
  if (length(wvs_ref)==2) {
    c_brew_ref <- c("darkblue","darkred")
  }else if(length(wvs_ref)==3){
    c_brew_ref <- c("darkblue","darkgreen","darkred")
  } else{ c_brew_ref <- "darkred"}
  
  if(length(wvs_fp)==3){
    c_brew_fp <- c("darkblue","darkgreen","darkred")
  }else if(length(wvs_fp)==7){
    c_brew_fp <- c("purple","blue","green","darkgreen","red","darkred","black")
  }
  
  {# wvs_ref
    atn_ref <- paste0("batn_",wvs_ref,"_ae33_cor")
    abs_ref <- paste0("babs_",wvs_ref)
    atn_abs_ref <- paste0("atn_abs_ref_",wvs_ref)
    df_size[,atn_abs_ref] <- df_size[,atn_ref]/df_size[,abs_ref]
    ssa_ref <- paste0("ssa_",wvs_ref)
    
    # D_p <- ifelse(sum(is.na(df_size$Dp_smps_n))/sum(is.na(df_size$D_eff))>2,
    #               "D_eff","Dp_smps_v")
    
    D_p <- "D_eff"
    
    df_size_g <-  df_size[,c(ssa_ref,atn_abs_ref,D_p)] %>% 
                     mutate(D_p=!!sym(D_p),
                            ssa=!!sym(ssa_ref[1]),
                            atn_abs=!!sym(last(atn_abs_ref))) %>% 
                     filter(ssa<=1) %>%
                     filter(atn_abs>-2&atn_abs<0.4e2) %>% 
                     mutate(D_p=D_p*1e-3,
                            bin_Dp=cut_width(D_p,width = bw_dgeo,boundary = 0)) %>% 
                     group_by(bin_Dp) %>%
                     summarise(across(ssa_ref[1]:D_p,mean,na.rm=T),n=n()) %>% 
                     ungroup() %>%
                     filter(!is.na(bin_Dp))
    
    x_lims <- c(round(0.5*min(df_size_g[,"D_p"]),2),ceiling(3*max(df_size_g[,"D_p"])))
    y_lims <- c(0.75,round(3*max(df_size_g[,atn_abs_ref[1]]),0))
    
    pt_C_vs_D_ref <- df_size_g %>% 
     filter(n>=n_f) %>%
      reshape2::melt(measure.vars=atn_abs_ref,
                     value.name = "atn_abs") %>%
      transmute(D_p,atn_abs,variable) %>%
     ggplot(aes(x=D_p)) +
     geom_point(aes(y=atn_abs,col=variable),alpha=0.5,size=2)+
      scale_color_manual(values = c_brew_ref,
                          label=as.character(wvs_ref))+
      theme_classic(base_size = 18)+
     labs(x=expression(paste(D ["p"], " (",mu,"m)")),
          y=expression(b ["atn; AE33"]/b ["abs; PTI"]),
          col="Wavelength (nm)")+
     theme(plot.title=element_text(hjust = 0),
           legend.position = c(0.4,0.8),
           axis.ticks.length=unit(-0.25, "cm"),
           axis.text.x = element_text(margin=unit(c(0.5,0.5,0.5,0.5), "cm"),colour = "black"),
           axis.text.y = element_text(margin=unit(c(0.5,0.5,0.5,0.5), "cm"),colour = "black"),
           axis.title.x = element_text(vjust = 5),
           axis.title.y = element_text(vjust = -4))+
     coord_cartesian(ylim=y_lims, xlim = x_lims)+
     scale_x_log10()+
     # scale_y_log10()+
     annotation_logticks(sides = "b")+
     NULL
    
    print(pt_C_vs_D_ref)
  }
  
  {# wvs_fp
    atn_fp <- paste0("batn_",wvs_fp,"_ae33_cor")
    abs_fp <- paste0("babs_",wvs_fp)
    atn_abs_fp <- paste0("atn_abs_fp_",wvs_fp)
    df_size[,atn_abs_fp] <- df_size[,atn_fp]/df_size[,abs_fp]
    ssa_fp <- paste0("ssa_",wvs_fp)
    
    df_size_g <-   df_size[,c(ssa_fp,atn_abs_fp,D_p)] %>% 
      mutate(D_p=!!sym(D_p),
             ssa=!!sym(ssa_fp[1]),
             atn_abs=!!sym(last(atn_abs_fp))) %>% 
      filter(ssa<=1) %>%
      filter(atn_abs>-2&atn_abs<0.4e2) %>% 
      mutate(D_p=D_p*1e-3,
             bin_Dp=cut_width(D_p,width = bw_dgeo,boundary = 0)) %>% 
      group_by(bin_Dp) %>%
      summarise(across(ssa_fp[1]:D_p,mean,na.rm=T),n=n()) %>% 
      ungroup() %>%
      filter(!is.na(bin_Dp))
    
    # x_lims <- c(round(0.5*min(df_size_g[,D_p]),2),round(3*max(df_size_g[,D_p]),0))
    # y_lims <- c(0.75,round(3*max(df_size_g[,atn_abs_fp[1]]),0))
    
    pt_C_vs_D_fp <- df_size_g %>% 
      filter(n>=n_f) %>%
      reshape2::melt(measure.vars=atn_abs_fp,
                     value.name = "atn_abs") %>%
      ggplot(aes(x=D_p)) +
      geom_point(aes(y=atn_abs,col=variable),alpha=0.5,size=2)+
      scale_color_manual(values = c_brew_fp,
                         label=as.character(wvs_fp))+
      guides(col=guide_legend(ncol=3))+
      theme_classic(base_size = 18)+
      labs(x=expression(paste(D ["p"], " (",mu,"m)")),
           y=expression(b ["atn; AE33"]/b ["abs; PTI"]),
           col="Wavelength (nm)")+
      theme(plot.title=element_text(hjust = 0),
            legend.position = c(0.4,0.8),
            axis.ticks.length=unit(-0.25, "cm"),
            axis.text.x = element_text(margin=unit(c(0.5,0.5,0.5,0.5), "cm"),colour = "black"),
            axis.text.y = element_text(margin=unit(c(0.5,0.5,0.5,0.5), "cm"),colour = "black"),
            axis.title.x = element_text(vjust = 5),
            axis.title.y = element_text(vjust = -4))+
      coord_cartesian(ylim=y_lims, xlim = x_lims)+
      scale_x_log10()+
      # scale_y_log10()+
      annotation_logticks(sides = "b")+
      NULL
    
    print(pt_C_vs_D_fp)
  }
  
  
  ptlist <- list(pt_C_vs_D_ref,pt_C_vs_D_fp)
  
  pdf(file = paste0(fig,"batn_",fp_model,"_babs_",pti_model,"_vs_",D_p,".pdf"),
      width = 10, height = 4.5)
  
  print(plot_grid(plotlist = ptlist, ncol = 2,
                  labels = c("(a)","(b)"),
                  hjust = -1,vjust = 1,
                  label_fontfamily = "Times",label_size = 14))
  
  dev.off()
  
  
    
}







