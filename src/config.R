{# Data paths
  
  {# Globals ----
    
    # Measurement site 
    site <- "LJ-w-24"
    ref_ins <- "maap"
    avg_t <- "15 min" # Define the time interval all the instruments will be averaged to 
    ## avg_ t has to be > than original isntrument resolution
    
    # Base folder where the data is located
    # base <- "/Users/jesusyus/Documents/Postdoc_UNG/Campaigns/Ljubljana_MAC_Sp2_2025/"
    base <- "/Users/jesusyus/Documents/Postdoc_UNG/Campaigns/Granada_summer_2023/"
    # base <- "/Users/jesusyus/Documents/Postdoc_UNG/Campaigns/Demokritos_stanBC_2023/"
    
    #Output files
    out <- paste0(base,"Data/out/")
    
    if (!dir.exists(out)) {dir.create(out)}
    
    # Output figure directory
    fig <- paste0(base,"Output/Figures/")
    
    if (!dir.exists(fig)) {dir.create(fig)}
    
    # docs <- paste0(base,"Output/Files/")
    # if (!dir.exists(docs)) {dir.create(docs)}
    
    
  }
  
  
  {## AE33 ----
  
    ae33_model <- "AE33" # Other options: AE33_AE43, etc.
    # fd_ae33 <- "Data/Campaign/AE33/AE43-P00-00001/"
    fd_ae33 <- "Data/all/"
    fs_ae33 <- "merged" # ooptions: path, merged, none
    ae33_cams <- FALSE # either FALSE or TRUE
    fn_ae33 <- "ae33_1min.csv"
    
    if (fs_ae33=="path") {
      ae33_file_path <- paste0(base,fd_ae33)
    } else if (fs_ae33=="merged") {
      ae33_file_path <- paste0(base,fd_ae33,fn_ae33)
    }
    
  }
  
  {## Nephelometer ----
    
    nephe_model <- "aurora_4000" # "aurora_4000", "aurora_3000", or "tsi"
    logger_type <- "haze" # 
    # fd_scat <- "Data/Campaign/Neph"
    fd_scat <- "Data/all/"
    # scat_f_style <- "merged" # options: path, merged, none 
    fs_scat <- "merged" # options: path, merged, none
    scat_cams <- FALSE # either FALSE or TRUE
    fn_scat <- "neph_tsi_ugr_1min.csv" #options: empty or none also valid
    
    if (fs_scat=="path") {
      scat_file_path <- paste0(base,fd_scat)
    } else if (fs_scat=="merged") {
      scat_file_path <- paste0(base,fd_scat,fn_scat)
    }
    
  }  
  {## PNSD ----
    { ### SMPS
      smps_model <- "tsi_3938" # 
      # smps_f_style <- "merged" # merged, path, or none
      fs_smps <- "merged" # merged, path, or none
      
      if (fs_smps=="path") {
        fd_smps_dN <- "Data/Campaign/SMPS/SMPS_n64/" # In case it is the path to raw smps files
        fd_smps_dV <-"Data/Campaign/SMPS/SMPS_v128/"
        
        smps_file_path_N <- paste0(base,fd_smps_dN)
        smps_file_path_V <- paste0(base,fd_smps_dV)
        smps_file_path <- c(smps_file_path_N,smps_file_path_V)
        
      }else if (fs_smps=="merged") {
        # In case it is a unique merged file
        fd_smps <- "Data/all/"
        fn_smps <- "SMPS_UGR_summer23.csv"
        smps_file_path <- paste0(base,fd_smps,fn_smps)
        
      }
      
      # smps_file_path <- "/Users/jesusyus/Documents/Postdoc_UNG/Campaigns/Ljubljana_MAC_Sp2_2025/Data/Data/Campaign/SMPS/SMPS_n64/"
      # smps_file_path <- "/Users/jesusyus/Documents/Postdoc_UNG/Campaigns/Demokritos_stanBC_2023/"
      
    }
    
    {### OPC
      opc_model <- "grimm_107" # 
      
      fd_opc <- "Data/OPC/"
      fs_opc <- "none" # options: path, merged, none
      
      if (fs_opc=="path") {
        opc_file_path <- paste0(base,fd_opc)
      } else if (fs_opc=="merged") {
        fn_opc_m <- "OPC_1hr_2023_Mass.csv"
        fn_opc_n <- "OPC_1h_2023_Number size distributions.csv"
        opc_file_path <- paste0(base,fd_opc)
      }
      
      
    }
    
    {### APS
      aps_model <- "grimm_107" # 
      
      fd_aps <- "Data/APS/"
      fs_aps <- "none" # options: path, merged, none
      
      fn_aps <- "APS_XXXXXX.csv"
      
      if (fs_aps=="path") {
        aps_file_path <- paste0(base,fd_aps)
      } else if (fs_aps=="merged") {
        aps_file_path <- paste0(base,fd_aps,fn_aps)
      }
      

    }
    
  }  
  
  {#MAAP ----
    
    fs_maap <- "none" # options: merged, none
    
    # fd_maap <- "Data/Campaign/"
    fd_maap <- "Data/all/"
    fn_maap <- "maap_1min.csv" # empty if fs_maap="path"
    
    maap_post_cal <- TRUE # if post correction calibration needed
    
    
    
    maap_file_path <- paste0(base,fd_maap,fn_maap)
    
    wv_mp <- 637 # either 637 or 670 nm
    maap_wv_fix <- FALSE # Either TRUE or FALSE
  }
  
  {#PTAAM ----
    
    fs_pti <- "merged" # options: path, merged, none

    # fd_pti <- "Data/Campaign/PTAAM/"
    fd_pti <- "Data/ptaam/"
    fn_pti <- "PTAAM data - recal 2024_01_16.txt" # empty if fs_pti="path"
    
    pti_post_cal <- FALSE # if post correction calibration needed
    
    
    
    if (fs_pti=="path") {
      pti_file_path <- paste0(base,fd_pti)
    } else if (fs_pti=="merged") {
      pti_file_path <- paste0(base,fd_pti,fn_pti)
    }
    
    pti_model <- "ptaam-2l" # options: ptaam-2l, ptaam-3l
    
    if (pti_model=="ptaam-2l") {
      pti_wvs <- c(450,808)
    }else if (pti_model=="ptaam-3l") {
      pti_wvs <- c(450,520,785)
    }
    
  }
  
  
}
