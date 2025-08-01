To process data, files should follow the following structure:

**Aethalometer (AE33,AE36,AE43)**
- Raw instrument file: either merged or as stored by the instrument
- CAMS-NRT sw output files

**MAAP**
- As provided by the instrumet
- It should be noted whether eBC/abs at 637 or 670 nm is used
- Variables names: "eBC_637" & "babs_637"
- It also can be used as a (pseudo) reference absorption value

**Scattering**
- As provided by the instrument
- Variable names options:
    + "bscat_B_0", "bscat_G_0", "bscat_R_0", and "bscat_B_90", "bscat_G_90", "bscat_R_90" (or whatever angle is provided by the settings of Aurora 4000)
    + "b_scat_*", *: wavelength (in nm)

**PSD**
- SMPS TSI: raw instrument file: both _n and _v files, bin mid points as N_
- APS: bin mid points as just the dimension in um
- OPC: PM1, PM2.5 and PM10 are the most important variables to be provided with that name

**PTAAM**
- As provided by the instrument software: either merged or as stored by the instrument

Ultimately, the user is responsible for adapting its file structure to the code variable name selection.
