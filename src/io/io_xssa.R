## This code is made to support the main code with inputs/outpus according to the config.R file: 
## - Use of AE33/MAAP/CLAP as fp input
## - Analysis on the AE33 x-ssa if possible
## - Use of PTI/MAAP as reference abs instrument:
## - Define wvs according to the different selected instruments

## Author:          Jesus Yus Diez
# Organization:     UNG-CRA / Haze Instruments doo
# Date of creation: 2025.07.31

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
  library("tidyverse")
  lapply(cran_pkgs, library, character.only = TRUE) %>% 
    invisible()
  
}


{#Import user defined codes/functions ----
  source("../config.R")
  
  source("./utils/funs.R")
  source("./x_ssa_cor.R")
  
}

# set system time to UTC
Sys.setenv(TZ ="GMT")


{# Import data -----
  
  read_fp <- function(fp_model){
    
    if (fp_model=="ae33"|fp_model=="ae43"|fp_model=="ae36"|fp_model=="ae36s") {
      df <- read_ae33(ae33_file_path)
    }else if (fp_model=="maap") {
      df <- read_maap(maap_file_path)
    } else if (fp_model=="clap") {
      df <- read_clap(clap_file_path) # yet to be developed
    }
    
    return(df)
  }
  
  read_abs_ref <- function(ref_ins){
    
    if (ref_ins=="pti") {
      df <- read_ptaam(pti_file_path)
    } else if (ref_ins=="maap") {
      df <- read_maap(maap_file_path)
    }
    
    return(df)
  }
  
}

{# Processing chunk ----
  
  fp_proc <- function(df,fp_model){
    
    if (fp_model=="ae33"|fp_model=="ae43"|fp_model=="ae36") {
      df <- main_ae33_process(df)
      # df <- ae33_process_cor(df) # In case there is a clear FLE effect not corrected by the AE33
      
    }else if (fp_model=="maap") {
      df <- main_maap_process(df)
      df <- df %>% rename(babs_637_maap=babs_637,
                          sd_babs_637_maap=sd_babs_637)
    } else if (fp_model=="clap") {
      df <- main_clap_process(df) # yet to be developed
    }
    return(df)
  }
  
  abs_ref_proc <- function(df,ref_ins){
    
    if (ref_ins=="pti") {
      df <- main_ptaam_process(df)
    } else if (ref_ins=="maap") {
      df <- main_maap_process(df)
    }
    
    return(df)
  }
  
}

{# Merge datasets ----
  
  merge_data <- function(df_fp,df_scat,df_abs_ref){
    
    df_all <- merge(df_fp,df_scat,by = "date")
    if (!is.null(df_abs_ref)) df_all <- merge(df_all,df_abs_ref,by = "date")
    
    return(df_all)
  }
  
  wvs_all <- function(ref_ins){
    if (ref_ins=="pti") {
      wvs=sort(c(l_fp,l_pti))
      
    } else if(ref_ins=="maap"){
      wvs <- wv_mp
    }
    
    return(wvs)
    
  }
  
}


x_ssa_cor <- function(df,wvs){
  # Obtain and correct the FP attenuation with the co-located reference instrument
  
  df_all_out <- NULL
  c_reg <- NULL
  
  for (i in wvs) {
    result <- if(fp_model=="maap") abs_x_ssa_eval_cor(df=df,lambda = i)
              else atn_x_ssa_eval_cor(df=df,lambda = i)
    df_all_temp <- result$vars      
    c_temp <- result$c_reg
    
    if(is.null(df_all_out)){
      c_reg <- c_temp
      df_all_out <- df_all_temp
    }else{
      df_all_out <- merge(df_all_out,result$vars)
      c_reg <- bind_rows(c_reg,c_temp)
    }
    remove(df_all_temp)
  }
  
  # Write file with generated C and ms values
  write.csv(c_reg,paste0(out,"c_reg_",site,"_",toupper(fp_model),"_",pti_model,".csv"))
  
  df_all <- merge(df,df_all_out,by="date")
  
  df_all <- df_all %>% 
              select(-ends_with(".y")) %>%
              rename_with(.fn = ~ sub("\\.x$", "", .), .cols = ends_with(".x"))
  

  
  return(list(df_all=df_all,
              c_reg=c_reg))
}

x_ssa_cor_m <- function(df,ms){
  
  wvs=l_fp
  
  df_xssa_out <- NULL
  
  for (i in wvs) {
    df_xssa_temp <- atn_xscat_cor(df=df,lambda = i,m_s_ref=m_s_wvs[which(wvs==i)])
    
    if(is.null(df_xssa_out)){
      df_xssa_out <- df_xssa_temp
    }else{
      df_xssa_out <- merge(df_xssa_out,df_xssa_temp)
    }
    remove(df_xssa_temp)
  }
  
  df_all <- merge(df,df_xssa_out,by="date")
  
  df_all <- df_all %>% 
              select(-ends_with(".y")) %>%
              rename_with(.fn = ~ sub("\\.x$", "", .), .cols = ends_with(".x"))
  
  
  return(df_all)
  
}








