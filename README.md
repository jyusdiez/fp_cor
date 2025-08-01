This repository aims to perform multiple scattering correction (x-ssa in the code) for the cases where:
    - Reference absorption IS NOT available -> use literature multiple scattering (C) and scattering artefact (m_s) values
    - Reference absorption IS available -> determine the multiple scattering (C) and scattering artefact (m_s) values for the given measurements

Furthermore, it provides functions to READ and PROCESS data from:
    - Filter photometers: AE33, MAAP and CLAP. # CLAP is still under development
    - Photo-thermal interferometers developed by Haze Instruments
    - Scattering measurements provided by Integrating Nephelometers (Aurora 3000, Aurora 400 and TSI)
    - Particle Size Distribution measurements provided by: SMPS, APS and OPC's (GRIMM's)

Structure:
    - Config file with 
        + Globals
        + Filepaths: data, fig & data output location
        + Instrument measurement info
    - io/Utils where instrument and general functions are created to treat data
    - io/Instrument_process where specific commands to process instrument data are defined using util functions
    - io_xssa.R and x_ssa_cor.R provide the i/o functions to perform the x-ssa corrections
    - main_x_ssa_cor.R and main_x_ssa.R perform the corrections

Working structure:
    - Preprocess the files to a matching header if required
        + More on the header needs in the instrument README.md file
    - Fill config.R file following the template/draft. 
        + IMPORTANT: match the filepaths to your own file configuration
    - Run main_x_ssa_cor.R if reference absorption IS NOT available
        + It can be as source('main_x_ssa_cor.R') from terminal or another R code
        + It also provides the option to perform specific time period filtering from longer measurement periods if wished -> modify the corresponding section to the requirements
    - Run main_x_ssa.R if reference absorption IS available
        + Idem to main_x_ssa_cor.R



Copyright statement: Any scientific output produced using the code herein published should be correctly cited, using the github repository url and aknowledge the authors.

The authors can be contacted by email: jesus.yus@ung.si, grisa.mocnik@ung.si.